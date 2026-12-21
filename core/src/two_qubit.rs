//! Optimal two-qubit synthesis (KAK / Cartan decomposition).
//!
//! Every two-qubit unitary is `e^{iγ} (A1 ⊗ A0) · exp(i(a XX + b YY + c ZZ)) ·
//! (B1 ⊗ B0)` with a point `(a, b, c)` of the Weyl chamber `π/4 ≥ a ≥ b ≥ |c|`.
//! The point fixes the minimal number of native two-qubit gates: 0–3 for
//! CX-like gates, one per non-zero coordinate for Ising rotations. A template
//! circuit with the same point is dressed with single-qubit gates from the two
//! KAK decompositions. Matches `qevedo/compiler/synthesis/two_qubit.py`.

use crate::gates::{cx, matrix_2q, pauli, rotation, rx, ry, rz, sx};
use crate::hashing::FastMap;
use crate::ir::{Inline, Name};
use crate::linalg::{C, I, M2, M4, ONE, ZERO, equal_up_to_phase4, kron, symmetric_eigenvectors};
use crate::numeric;
use crate::one_qubit::{euler_zyz, remainder};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI, TAU};
use std::sync::LazyLock;

pub const TOL: f64 = 1e-9;

/// Below this average gate infidelity, a two-qubit unitary is synthesized with
/// fewer CX-like gates than it exactly needs, as Qiskit's default does: an
/// error far below any hardware's (QFTs, for instance, drop their tiniest
/// controlled phases).
pub const APPROXIMATION: f64 = 1e-9;

/// What a synthesis minimises.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Objective {
    /// All its gates: the unitary stands alone.
    #[default]
    Alone,
    /// The single-qubit gates between its first and last two-qubit gate
    /// first, then the others: in a circuit, the outer ones merge with their
    /// neighbours', where saving a gate rarely saves one after the merge.
    InCircuit,
}

/// How many of the outer single-qubit gates a symmetric point allows (see
/// `symmetric_variants`) are tried, the cheapest first.
const VARIANTS: usize = 4;

/// How much more a single-qubit gate between two two-qubit gates weighs under
/// [`Objective::InCircuit`]: more than all the outer ones together.
const INNER_WEIGHT: usize = 64;
/// At most how many times the rotations and Paulis next to a gate are moved
/// across it ([`TwoQubitSynth::dress`]).
const MOVE_ROUNDS: usize = 4;

/// `numpy.allclose` for one value: |a − b| ≤ atol + 1e-5 |b|.
fn close(a: f64, b: f64, atol: f64) -> bool {
    (a - b).abs() <= atol + 1e-5 * b.abs()
}

fn close3(a: [f64; 3], b: [f64; 3], atol: f64) -> bool {
    (0..3).all(|i| close(a[i], b[i], atol))
}

static MAGIC: LazyLock<M4> = LazyLock::new(|| {
    let r = C::new(FRAC_1_SQRT_2, 0.0);
    let (o, i) = (ONE * r, I * r);
    M4([
        [o, ZERO, ZERO, i],
        [ZERO, i, o, ZERO],
        [ZERO, i, -o, ZERO],
        [o, ZERO, ZERO, -i],
    ])
});
static MAGIC_DAG: LazyLock<M4> = LazyLock::new(|| MAGIC.adjoint());
/// The diagonals of XX, YY and ZZ in the magic basis (each ±1).
static DIAG: LazyLock<[[f64; 4]; 3]> = LazyLock::new(|| {
    let mut out = [[0.0; 4]; 3];
    for (axis, row) in out.iter_mut().enumerate() {
        let p = pauli(axis);
        let d = *MAGIC_DAG * kron(&p, &p) * *MAGIC;
        for (k, value) in row.iter_mut().enumerate() {
            *value = d.0[k][k].re;
        }
    }
    out
});

/// The magic basis and its adjoint.
pub fn magic() -> (M4, M4) {
    (*MAGIC, *MAGIC_DAG)
}

/// exp(i(a XX + b YY + c ZZ)).
pub fn canonical(point: [f64; 3]) -> M4 {
    let mut d = M4([[ZERO; 4]; 4]);
    for k in 0..4 {
        let angle: f64 = (0..3).map(|axis| DIAG[axis][k] * point[axis]).sum();
        d.0[k][k] = C::from_polar(1.0, angle);
    }
    *MAGIC * d * *MAGIC_DAG
}

/// `U = e^{i phase} (a1 ⊗ a0) canonical(point) (b1 ⊗ b0)`; `a1` and `b1` act on
/// the first (most significant) qubit.
#[derive(Clone, Debug)]
pub struct Kak {
    pub phase: f64,
    pub point: [f64; 3],
    pub a1: M2,
    pub a0: M2,
    pub b1: M2,
    pub b0: M2,
}

impl Kak {
    pub fn matrix(&self) -> M4 {
        (kron(&self.a1, &self.a0) * canonical(self.point) * kron(&self.b1, &self.b0))
            .scale(C::from_polar(1.0, self.phase))
    }
}

fn su2(m: M2) -> M2 {
    m.scale(m.det().sqrt().inv())
}

/// Split `k = phase · (p ⊗ q)` with `p` and `q` in SU(2).
fn factor(k: &M4) -> (M2, M2, C) {
    // m[(a, a'), (c, c')] = k[(a, c), (a', c')] is the rank-one vec(p) vec(q)ᵀ.
    let entry = |r: usize, c: usize| k.0[2 * (r / 2) + c / 2][2 * (r % 2) + c % 2];
    let (mut r0, mut c0) = (0, 0);
    for r in 0..4 {
        for c in 0..4 {
            if entry(r, c).norm() > entry(r0, c0).norm() {
                (r0, c0) = (r, c);
            }
        }
    }
    let p = su2(M2([
        [entry(0, c0), entry(1, c0)],
        [entry(2, c0), entry(3, c0)],
    ]));
    let q = su2(M2([
        [entry(r0, 0), entry(r0, 1)],
        [entry(r0, 2), entry(r0, 3)],
    ]));
    let scale = kron(&p, &q).inner(k) / 4.0;
    (p, q, scale)
}

/// A real orthogonal `P` with det 1 that diagonalises the symmetric unitary `m`.
///
/// The real and imaginary parts of `m` commute, so a generic real combination
/// of them has the common eigenvectors.
fn orthogonal_eigenvectors(m: &M4) -> [[f64; 4]; 4] {
    let mut r = 0.5f64;
    for _ in 0..100 {
        let mut combo = [[0.0; 4]; 4];
        for i in 0..4 {
            for j in 0..4 {
                combo[i][j] = r * m.0[i][j].re + (1.0 - r) * m.0[i][j].im;
            }
        }
        let mut p = symmetric_eigenvectors(&combo);
        let pm = M4::from_real(&p);
        let d = pm.transpose() * *m * pm;
        let diagonal = (0..4).all(|i| (0..4).all(|j| i == j || d.0[i][j].norm() <= 1e-10));
        if diagonal {
            if pm.det().re < 0.0 {
                for row in p.iter_mut() {
                    row[0] = -row[0];
                }
            }
            return p;
        }
        // The golden-ratio sequence covers (0, 1) evenly.
        r = (r + 0.618_033_988_749_895) % 1.0;
    }
    panic!("could not diagonalise the KAK matrix");
}

/// The KAK decomposition of a 4×4 unitary, with its point in the Weyl chamber.
pub fn kak(u: &M4) -> Kak {
    let g = u.det().arg() / 4.0;
    let up = *MAGIC_DAG * u.scale(C::from_polar(1.0, -g)) * *MAGIC;
    let m = up.transpose() * up;
    let p = orthogonal_eigenvectors(&m);
    let pm = M4::from_real(&p);
    let dm = pm.transpose() * m * pm;
    let mut d: [C; 4] = std::array::from_fn(|k| dm.0[k][k].sqrt());
    let mut conj_d = M4([[ZERO; 4]; 4]);
    for k in 0..4 {
        conj_d.0[k][k] = d[k].conj();
    }
    let mut k1 = up * pm * conj_d;
    if k1.det().re < 0.0 {
        d[0] = -d[0];
        for row in k1.0.iter_mut() {
            row[0] = -row[0];
        }
    }
    // up = k1 · diag(d) · pᵀ with k1 and pᵀ in SO(4).
    let theta: [f64; 4] = std::array::from_fn(|k| d[k].arg());
    let offset = theta.iter().sum::<f64>() / 4.0;
    let point: [f64; 3] = std::array::from_fn(|axis| {
        (0..4)
            .map(|k| DIAG[axis][k] * (theta[k] - offset))
            .sum::<f64>()
            / 4.0
    });
    let mut k1_real = k1;
    for row in k1_real.0.iter_mut() {
        for value in row.iter_mut() {
            *value = C::new(value.re, 0.0);
        }
    }
    let (left1, left0, s1) = factor(&(*MAGIC * k1_real * *MAGIC_DAG));
    let (right1, right0, s2) = factor(&(*MAGIC * pm.transpose() * *MAGIC_DAG));
    let phase = g + offset + s1.arg() + s2.arg();
    canonicalize(phase, point, [left1, left0], [right1, right0])
}

/// exp(-iπ/4 P) for the Pauli on `axis`.
fn quarter_turn(axis: usize) -> M2 {
    let p = pauli(axis);
    let r = FRAC_1_SQRT_2;
    let mut out = p.scale(C::new(0.0, -r));
    out.0[0][0] += r;
    out.0[1][1] += r;
    out
}

/// Move `v` into the Weyl chamber, keeping `U` unchanged.
fn canonicalize(mut phase: f64, mut v: [f64; 3], mut left: [M2; 2], mut right: [M2; 2]) -> Kak {
    // exp(i(v + step·π/2) PP) = exp(i v PP) · (i PP)^step
    let shift = |v: &mut [f64; 3], right: &mut [M2; 2], phase: &mut f64, k: usize, step: f64| {
        v[k] += step * FRAC_PI_2;
        right[0] = pauli(k) * right[0];
        right[1] = pauli(k) * right[1];
        *phase -= step * FRAC_PI_2;
    };
    // (P ⊗ I) canonical(v) (P ⊗ I) flips the two coordinates P anticommutes with.
    let negate =
        |v: &mut [f64; 3], left: &mut [M2; 2], right: &mut [M2; 2], k1: usize, k2: usize| {
            let p = pauli(3 - k1 - k2);
            v[k1] = -v[k1];
            v[k2] = -v[k2];
            left[0] = left[0] * p;
            right[0] = p * right[0];
        };
    // A quarter turn about the third axis on both qubits exchanges the other two.
    let swap = |v: &mut [f64; 3], left: &mut [M2; 2], right: &mut [M2; 2], k1: usize, k2: usize| {
        let r = quarter_turn(3 - k1 - k2);
        v.swap(k1, k2);
        left[0] = left[0] * r.adjoint();
        left[1] = left[1] * r.adjoint();
        right[0] = r * right[0];
        right[1] = r * right[1];
    };
    for k in 0..3 {
        while v[k] > FRAC_PI_4 + TOL {
            shift(&mut v, &mut right, &mut phase, k, -1.0);
        }
        while v[k] <= -FRAC_PI_4 + TOL {
            shift(&mut v, &mut right, &mut phase, k, 1.0);
        }
    }
    for _ in 0..3 {
        for k in 0..2 {
            if v[k].abs() < v[k + 1].abs() - TOL {
                swap(&mut v, &mut left, &mut right, k, k + 1);
            }
        }
    }
    if v[0] < -TOL {
        negate(&mut v, &mut left, &mut right, 0, 2);
    }
    if v[1] < -TOL {
        negate(&mut v, &mut left, &mut right, 1, 2);
    }
    if (v[0] - FRAC_PI_4).abs() < TOL && v[2] < -TOL {
        shift(&mut v, &mut right, &mut phase, 0, -1.0);
        negate(&mut v, &mut left, &mut right, 0, 2);
    }
    Kak {
        phase,
        point: v,
        a1: left[0],
        a0: left[1],
        b1: right[0],
        b0: right[1],
    }
}

// -- synthesis ---------------------------------------------------------------------

/// A step of a two-qubit sequence, in time order. Qubit 0 is the first operand
/// of the decomposed gate.
#[derive(Clone, Debug)]
pub enum Step {
    /// A single-qubit unitary still to be synthesized.
    U(usize, M2),
    /// A native two-qubit gate on `[first, second]`.
    Gate(String, Vec<f64>, [usize; 2]),
}

/// A native two-qubit gate and how the templates use it.
#[derive(Clone, Debug)]
pub struct TwoQubitBasis {
    pub name: String,
    pub kind: BasisKind,
}

#[derive(Clone, Debug)]
pub enum BasisKind {
    /// Equal to CX up to single-qubit gates: `CX ∝ (after1 ⊗ after0) · G · (before1 ⊗ before0)`,
    /// stored as `[after1, after0, before1, before0]`.
    CxLike(Box<[M2; 4]>),
    /// exp(-iθ/2 P⊗Q) with the Paulis `(first, second)`.
    Ising(usize, usize),
    /// A controlled phase with a free angle, cp(λ): an Ising ZZ rotation up to
    /// Z rotations, rzz(θ) = cp(−2θ) · (Rz(θ) ⊗ Rz(θ)) up to a global phase.
    ControlledPhase,
    /// Any other entangling gate (iSWAP, √iSWAP, √SWAP, …), with templates
    /// found numerically (see `numeric`).
    Numeric(Box<M4>),
}

/// How to use native gate `name`, or None when no template uses it yet.
pub fn two_qubit_basis(name: &str) -> Option<TwoQubitBasis> {
    let ising = match name {
        "rxx" => Some((0, 0)),
        "ryy" => Some((1, 1)),
        "rzz" => Some((2, 2)),
        "rzx" => Some((2, 0)),
        _ => None,
    };
    if let Some((p, q)) = ising {
        return Some(TwoQubitBasis {
            name: name.to_string(),
            kind: BasisKind::Ising(p, q),
        });
    }
    if matches!(name, "cp" | "cphase" | "cu1") {
        return Some(TwoQubitBasis {
            name: name.to_string(),
            kind: BasisKind::ControlledPhase,
        });
    }
    let g = matrix_2q(name, &[])?;
    let kg = kak(&g);
    if !close3(kg.point, [FRAC_PI_4, 0.0, 0.0], TOL) {
        return numeric::is_universal(kg.point).then(|| TwoQubitBasis {
            name: name.to_string(),
            kind: BasisKind::Numeric(Box::new(g)),
        });
    }
    let kc = kak(&cx());
    // CX ∝ (Ac Ag†) G (Bg† Bc) on each qubit.
    let locals = [
        kc.a1 * kg.a1.adjoint(),
        kc.a0 * kg.a0.adjoint(),
        kg.b1.adjoint() * kc.b1,
        kg.b0.adjoint() * kc.b0,
    ];
    Some(TwoQubitBasis {
        name: name.to_string(),
        kind: BasisKind::CxLike(Box::new(locals)),
    })
}

/// The native two-qubit gates some template can use, by name.
pub fn bases_2q<'a>(native: impl IntoIterator<Item = &'a String>) -> Vec<TwoQubitBasis> {
    let mut names: Vec<&String> = native.into_iter().collect();
    names.sort();
    names
        .into_iter()
        .filter_map(|n| two_qubit_basis(n))
        .collect()
}

fn cx_step(control: usize, target: usize) -> Step {
    Step::Gate("cx".to_string(), vec![], [control, target])
}

/// Circuits with the fewest CXs whose Weyl point is `point`, in variants that
/// differ by rotations commuting with a neighbouring CX; when `aligned`,
/// three-CX circuits whose CXs all run the same way come first (see
/// [`TwoQubitSynth::aligned`]).
fn cx_templates(point: [f64; 3], aligned: bool) -> Vec<Vec<Step>> {
    let [a, b, c] = point;
    if close3(point, [0.0; 3], TOL) {
        return vec![vec![]];
    }
    if close3(point, [FRAC_PI_4, 0.0, 0.0], TOL) {
        return vec![vec![cx_step(0, 1)]];
    }
    if c.abs() < TOL {
        // CX (Rx(θ) ⊗ Rz(φ)) CX = exp(-iθ/2 XX - iφ/2 ZZ); either coordinate can
        // take either role, and Rx(θ) on the control may be dressed with Z
        // rotations into SX Rz(π - θ) SX.
        let mut out = Vec::new();
        for (on_control, on_target) in [(a, b), (b, a)] {
            for control in [
                rx(-2.0 * on_control),
                sx() * rz(PI - 2.0 * on_control) * sx(),
            ] {
                out.push(vec![
                    cx_step(0, 1),
                    Step::U(0, control),
                    Step::U(1, rz(-2.0 * on_target)),
                    cx_step(0, 1),
                ]);
            }
        }
        return out;
    }
    let half = FRAC_PI_2;
    let mut variants = Vec::new();
    if aligned {
        // CX, then Rz(2b) on the target and SX on the control, CX, then
        // Rz(-2c) on the target and Rz(π/2 - 2a) then SX on the control,
        // CX: its Weyl point is (a, b, c), each coordinate set by one inner
        // rotation (found from Qiskit's syntheses, checked by
        // `aligned_templates_reach_their_points`). Five single-qubit gates
        // inside in {rz, sx}, as many as the template below, with every CX
        // on the same control, as in Qiskit's `TwoQubitBasisDecomposer`,
        // whose basis gate keeps its qubits' order.
        for (control, target) in [(1, 0), (0, 1)] {
            variants.push(vec![
                cx_step(control, target),
                Step::U(target, rz(2.0 * b)),
                Step::U(control, sx()),
                cx_step(control, target),
                Step::U(control, sx() * rz(half - 2.0 * a)),
                Step::U(target, rz(-2.0 * c)),
                cx_step(control, target),
            ]);
        }
    }
    variants.push(vec![
        cx_step(1, 0),
        Step::U(0, rz(2.0 * c + half)),
        Step::U(1, ry(2.0 * a + half)),
        cx_step(0, 1),
        Step::U(1, ry(2.0 * b + half)),
        cx_step(1, 0),
    ]);
    // Ry(θ) = Rx(-sπ/2) Rz(sθ) Rx(sπ/2); the X rotations around the middle CX's
    // target cancel through it.
    for sign in [1.0, -1.0] {
        variants.push(vec![
            cx_step(1, 0),
            Step::U(0, rz(2.0 * c + half)),
            Step::U(1, rz(sign * (2.0 * a + half)) * rx(sign * half)),
            cx_step(0, 1),
            Step::U(1, rx(-sign * half) * rz(sign * (2.0 * b + half))),
            cx_step(1, 0),
        ]);
    }
    variants
}

/// The average gate infidelity between two canonical gates (same local parts),
/// at Weyl points `p` and `q`: `4 (1 − |t|²) / 5` with `t = Tr(U†V) / 4`.
pub fn infidelity(p: [f64; 3], q: [f64; 3]) -> f64 {
    let d = [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
    let re = d[0].cos() * d[1].cos() * d[2].cos();
    let im = d[0].sin() * d[1].sin() * d[2].sin();
    0.8 * (1.0 - (re * re + im * im))
}

/// `target` moved to the closest point reachable with 0, 1 or 2 CX-like gates
/// (the origin, CX's point, or the face c = 0), the first within
/// [`APPROXIMATION`]; unchanged if none is.
fn approximate_cx(target: Kak) -> Kak {
    let [a, b, _] = target.point;
    for point in [[0.0; 3], [FRAC_PI_4, 0.0, 0.0], [a, b, 0.0]] {
        if infidelity(target.point, point) <= APPROXIMATION {
            return Kak { point, ..target };
        }
    }
    target
}

/// `target` and the same unitary with other outer single-qubit gates, where
/// the point is symmetric. canonical(a, b, c) commutes with S = S1 ⊗ S0 when
/// a = b (S = Rz(θ) ⊗ Rz(θ)), b = ±c (Rx(θ) ⊗ Rx(±θ)) or a = b = ±c (V ⊗ V,
/// or V ⊗ Z V Z, for any V), so (A1 ⊗ A0) C (B1 ⊗ B0) = (A1 S1 ⊗ A0 S0) C (S1† B1 ⊗ S0† B0).
/// The KAK decomposition picks one such S arbitrarily; these are the ones
/// that make an outer gate the identity or give it a special angle. On a
/// Heisenberg chain (XX + YY + ZZ blocks) the arbitrary choice cost a fifth
/// more single-qubit gates than Qiskit.
fn symmetric_variants(target: &Kak) -> Vec<Kak> {
    let [a, b, c] = target.point;
    let shifted = |s1: M2, s0: M2| Kak {
        a1: target.a1 * s1,
        a0: target.a0 * s0,
        b1: s1.adjoint() * target.b1,
        b0: s0.adjoint() * target.b0,
        ..target.clone()
    };
    let mut out = vec![target.clone()];
    if a.abs() < TOL {
        return out; // the identity: no outer gates to choose
    }
    if close(a, b, TOL) && close(b, c.abs(), TOL) {
        // V ⊗ V, or V ⊗ Z V Z when c < 0 (see symmetric_blocks.rs).
        let z = pauli(2);
        let on0 = |v: M2| if c < 0.0 { z * v * z } else { v };
        for (v1, v0) in [
            (target.a1.adjoint(), on0(target.a1.adjoint())),
            (on0(target.a0.adjoint()), target.a0.adjoint()),
            (target.b1, on0(target.b1)),
            (on0(target.b0), target.b0),
        ] {
            out.push(shifted(v1, v0));
        }
    }
    // One-parameter families: the axis, and the sign of the angle on qubit 0.
    let mut families = Vec::new();
    if close(a, b, TOL) {
        families.push((2, 1.0));
    }
    if close(b, c.abs(), TOL) && b.abs() > TOL {
        families.push((0, c.signum()));
    }
    for (axis, sign) in families {
        let mut angles = candidate_angles(axis, &target.b1, &target.a1);
        angles.extend(
            candidate_angles(axis, &target.b0, &target.a0)
                .into_iter()
                .map(|t| sign * t),
        );
        for theta in angles {
            out.push(shifted(rotation(axis, theta), rotation(axis, sign * theta)));
        }
    }
    out
}

/// How many CX-like gates `u` needs (0–3), within [`APPROXIMATION`].
pub fn cx_count(u: &M4) -> usize {
    let [a, b, c] = approximate_cx(kak(u)).point;
    if close3([a, b, c], [0.0; 3], TOL) {
        0
    } else if close3([a, b, c], [FRAC_PI_4, 0.0, 0.0], TOL) {
        1
    } else if c.abs() < TOL {
        2
    } else {
        3
    }
}

/// A single-qubit Clifford V with V P_src V† = P_dst (axes 0, 1, 2 = X, Y, Z).
fn clifford_map(src: usize, dst: usize) -> M2 {
    use crate::gates::{h, s};
    let (h, s) = (h(), s());
    let candidates = [
        M2::IDENTITY,
        h,
        s,
        s.adjoint(),
        s * h,
        h * s,
        h * s.adjoint(),
        s.adjoint() * h,
    ];
    for v in candidates {
        if (v * pauli(src) * v.adjoint()).close(&pauli(dst), 1e-12) {
            return v;
        }
    }
    unreachable!("no Clifford maps {src} to {dst}")
}

/// The Ising template with each rzz(θ) written as cp(−2θ) and Z rotations.
fn controlled_phase_template(point: [f64; 3], name: &str) -> Vec<Step> {
    let mut steps = Vec::new();
    for step in ising_template(point, "rzz", 2, 2) {
        match step {
            Step::Gate(_, params, q) => {
                let theta = params[0];
                steps.extend([
                    Step::U(0, rz(theta)),
                    Step::U(1, rz(theta)),
                    Step::Gate(name.to_string(), vec![-2.0 * theta], q),
                ]);
            }
            other => steps.push(other),
        }
    }
    steps
}

/// exp(i(a XX + b YY + c ZZ)) as one native rotation per non-zero coordinate.
fn ising_template(point: [f64; 3], name: &str, first: usize, second: usize) -> Vec<Step> {
    let mut steps = Vec::new();
    for (axis, coordinate) in point.iter().enumerate() {
        if coordinate.abs() < TOL {
            continue;
        }
        // R_PP(θ) = (V ⊗ W) native(θ) (V ⊗ W)† with V P_first V† = P = W P_second W†.
        let v = clifford_map(first, axis);
        let w = clifford_map(second, axis);
        steps.extend([
            Step::U(0, v.adjoint()),
            Step::U(1, w.adjoint()),
            Step::Gate(name.to_string(), vec![-2.0 * coordinate], [0, 1]),
            Step::U(0, v),
            Step::U(1, w),
        ]);
    }
    steps
}

fn oriented(name: &str, params: &[f64], operands: [usize; 2]) -> M4 {
    let g = matrix_2q(name, params).unwrap_or_else(|| panic!("no matrix for {name}"));
    if operands == [1, 0] { g.swapped() } else { g }
}

/// The unitary of a sequence of steps.
pub fn steps_matrix(steps: &[Step]) -> M4 {
    let mut out = M4::IDENTITY;
    for step in steps {
        let m = match step {
            Step::U(0, m) => kron(m, &M2::IDENTITY),
            Step::U(_, m) => kron(&M2::IDENTITY, m),
            Step::Gate(name, params, q) => oriented(name, params, *q),
        };
        out = m * out;
    }
    out
}

/// Multiply runs of single-qubit unitaries on the same qubit together.
fn merge_locals(steps: Vec<Step>) -> Vec<Step> {
    let mut out = Vec::with_capacity(steps.len());
    let mut pending: [Option<M2>; 2] = [None, None];
    for step in steps {
        match step {
            Step::U(q, m) => pending[q] = Some(m * pending[q].unwrap_or(M2::IDENTITY)),
            Step::Gate(name, params, qubits) => {
                for q in qubits {
                    if let Some(m) = pending[q].take() {
                        out.push(Step::U(q, m));
                    }
                }
                out.push(Step::Gate(name, params, qubits));
            }
        }
    }
    for (q, m) in pending.into_iter().enumerate() {
        if let Some(m) = m {
            out.push(Step::U(q, m));
        }
    }
    out
}

/// Key of a gate for the caches: name, parameter bits and orientation.
type GateKey = (Name, Inline<u64, 3>, [usize; 2]);

/// Pauli products `[P, Q]` (0..4 = I, X, Y, Z) a gate maps to Pauli products, with their images.
type PauliImages = Vec<([usize; 2], [usize; 2])>;

/// Two-qubit synthesis with caches of per-gate commutation data.
#[derive(Default)]
pub struct TwoQubitSynth {
    commuting: FastMap<GateKey, [Vec<usize>; 2]>,
    images: FastMap<GateKey, PauliImages>,
    paired: FastMap<GateKey, Vec<usize>>,
    /// Whether three-CX syntheses prefer their CXs all the same way round
    /// ([`TwoQubitSynth::aligned`]).
    aligned: bool,
    /// Whether dressing also moves π rotations about any axis
    /// ([`move_flips`]) and moves again after a move
    /// ([`TwoQubitSynth::with_flips`]).
    flips: bool,
}

fn key(name: &str, params: &[f64], operands: [usize; 2]) -> GateKey {
    (
        Name::from(name),
        params.iter().map(|p| p.to_bits()).collect(),
        operands,
    )
}

/// I, X, Y, Z by index 0..4.
fn pauli4(k: usize) -> M2 {
    if k == 0 { M2::IDENTITY } else { pauli(k - 1) }
}

impl TwoQubitSynth {
    pub fn new() -> TwoQubitSynth {
        TwoQubitSynth::default()
    }

    /// A synthesis whose three-CX circuits run their CXs all the same way
    /// round when that costs no more, as Qiskit's do.
    ///
    /// The default circuit (Vatan and Williams' form) turns the middle CX
    /// around, and on its own needs no more gates. In a circuit it matters:
    /// Z rotations pass through every CX on the same control and X
    /// rotations through every CX on the same target, so with aligned CXs
    /// the later passes (moving single-qubit gates through CX-like gates,
    /// Pauli and rotation pairs) find more, and a SWAP routed next to the
    /// block can cancel against it. Inside Qiskit on the heavy-hex chip with
    /// CX, 16-qubit Quantum Volume went from 3164 gates to 3002, the
    /// 16-qubit Heisenberg chain from 613 to 537; but QFT-16 from 516 to
    /// 572. Neither form wins everywhere, so the aligned one is a second
    /// compilation, kept when it is no costlier ([`SynthesisCache::aligned`]
    /// in `lower.rs`).
    pub fn aligned() -> TwoQubitSynth {
        TwoQubitSynth {
            aligned: true,
            ..TwoQubitSynth::default()
        }
    }

    /// A synthesis with no cached data and the same preferences as this one.
    pub fn like(&self) -> TwoQubitSynth {
        TwoQubitSynth {
            aligned: self.aligned,
            flips: self.flips,
            ..TwoQubitSynth::default()
        }
    }

    /// This synthesis, dressing its circuits further when `flips`: after a
    /// Pauli moves across a gate, the rotations next to it are moved again
    /// (up to [`MOVE_ROUNDS`] times), and π rotations about any axis move
    /// too ([`move_flips`]).
    ///
    /// For single-qubit bases of phased X rotations (`Basis1q::Zr` and
    /// `Basis1q::Rr`), which price a unitary by its axis rather than its
    /// angles, the single pass left a lone CX on `{r, cz}` with six gates
    /// where three do (`r`, CZ, `r` on the target alone), and the Python
    /// reference's lowerings of the standard gates 10% shorter in all. For
    /// the other bases it changed 10 of the 300 benchmark compilations of
    /// `paired.py`, some for the worse (a held-out Clifford+T circuit on the
    /// chip with CX from 824 gates to 940), and cost 3-10% more time, so it
    /// is only turned on for phased X rotations (`Lowering::new`).
    pub fn with_flips(mut self, flips: bool) -> TwoQubitSynth {
        self.flips = flips;
        self
    }

    pub fn flips(&self) -> bool {
        self.flips
    }

    /// `u` as native `basis` gates and single-qubit unitaries, in time order.
    /// With `cost_1q` (the gate count of a single-qubit unitary), the cheapest
    /// template variant under `objective` is chosen and rotations are moved
    /// across the gates.
    pub fn synthesize(
        &mut self,
        u: &M4,
        basis: &TwoQubitBasis,
        cost_1q: Option<&dyn Fn(&M2) -> usize>,
        objective: Objective,
    ) -> Result<Vec<Step>, String> {
        let target = match basis.kind {
            BasisKind::CxLike(_) => approximate_cx(kak(u)),
            _ => kak(u),
        };
        let mut candidates: Vec<Vec<Step>> = match &basis.kind {
            BasisKind::Numeric(g) => {
                match numeric::numeric_decomposition(u, &target, &basis.name, g) {
                    Some(steps) => vec![merge_locals(steps)],
                    None => {
                        return Err(format!(
                            "no decomposition with at most {} {} gates was found",
                            numeric::MAX_USES,
                            basis.name
                        ));
                    }
                }
            }
            kind => {
                let templates = match kind {
                    BasisKind::Ising(p, q) => {
                        vec![ising_template(target.point, &basis.name, *p, *q)]
                    }
                    BasisKind::CxLike(_) => cx_templates(target.point, self.aligned),
                    BasisKind::ControlledPhase => {
                        vec![controlled_phase_template(target.point, &basis.name)]
                    }
                    BasisKind::Numeric(_) => unreachable!(),
                };
                // With a cost to compare them by, also the other outer
                // single-qubit gates the point's symmetries allow.
                // Only the few whose outer gates are cheapest are worth
                // instantiating: there can be a hundred.
                let targets = match cost_1q {
                    Some(cost) => {
                        let mut variants = symmetric_variants(&target);
                        variants.sort_by_cached_key(|k| {
                            cost(&k.a1) + cost(&k.a0) + cost(&k.b1) + cost(&k.b0)
                        });
                        variants.truncate(VARIANTS);
                        variants
                    }
                    None => vec![target.clone()],
                };
                // The template's own KAK, once for all the targets.
                let templates: Vec<(Vec<Step>, Kak)> = templates
                    .into_iter()
                    .map(|t| {
                        let reference = kak(&steps_matrix(&t));
                        (t, reference)
                    })
                    .collect();
                targets
                    .iter()
                    .flat_map(|t| templates.iter().map(move |template| (t, template)))
                    .filter_map(|(t, (template, reference))| {
                        instantiate(t, template.clone(), reference, basis)
                    })
                    .collect()
            }
        };
        if candidates.is_empty() {
            return Err(format!(
                "no template reaches the Weyl point {:?}",
                target.point
            ));
        }
        let Some(cost) = cost_1q else {
            return Ok(candidates.swap_remove(0));
        };
        let total = |steps: &[Step]| -> usize {
            (0..steps.len())
                .map(|j| match &steps[j] {
                    Step::U(_, m) => step_cost(steps, j, m, cost, objective),
                    Step::Gate(..) => 1,
                })
                .sum()
        };
        // Moving rotations is the expensive part: do it for the two variants
        // that start cheapest. The sort is stable, like Python's.
        candidates.sort_by_key(|s| total(s));
        let mut best: Option<(usize, Vec<Step>)> = None;
        for steps in candidates.into_iter().take(2) {
            let dressed = self.dress(steps, cost, objective);
            let t = total(&dressed);
            if best.as_ref().is_none_or(|(b, _)| t < *b) {
                best = Some((t, dressed));
            }
        }
        Ok(best.unwrap().1)
    }

    fn commuting_axes(
        &mut self,
        name: &str,
        params: &[f64],
        operands: [usize; 2],
    ) -> [Vec<usize>; 2] {
        self.commuting
            .entry(key(name, params, operands))
            .or_insert_with(|| {
                let g = oriented(name, params, operands);
                std::array::from_fn(|q| {
                    (0..3)
                        .filter(|&axis| {
                            let m = if q == 0 {
                                kron(&pauli(axis), &M2::IDENTITY)
                            } else {
                                kron(&M2::IDENTITY, &pauli(axis))
                            };
                            (g * m).close(&(m * g), 1e-12)
                        })
                        .collect()
                })
            })
            .clone()
    }

    /// Axes P for which the gate commutes with the same rotation on both
    /// qubits, exp(-iα/2 P) ⊗ exp(-iα/2 P), but not with it on one qubit:
    /// every axis for √SWAP, Z for iSWAP.
    fn paired_axes(&mut self, name: &str, params: &[f64], operands: [usize; 2]) -> Vec<usize> {
        let single = self.commuting_axes(name, params, operands);
        self.paired
            .entry(key(name, params, operands))
            .or_insert_with(|| {
                let g = oriented(name, params, operands);
                (0..3)
                    .filter(|axis| !single[0].contains(axis) || !single[1].contains(axis))
                    .filter(|&axis| {
                        let p = pauli(axis);
                        let mut m = kron(&p, &M2::IDENTITY);
                        let other = kron(&M2::IDENTITY, &p);
                        for i in 0..4 {
                            for j in 0..4 {
                                m.0[i][j] += other.0[i][j];
                            }
                        }
                        (g * m).close(&(m * g), 1e-12)
                    })
                    .collect()
            })
            .clone()
    }

    /// Move the same rotation on both qubits across gate `i` (see `paired_axes`).
    fn move_paired(
        &mut self,
        work: &mut Vec<Step>,
        mut i: usize,
        cost: &dyn Fn(&M2) -> usize,
        objective: Objective,
    ) -> usize {
        let Step::Gate(name, params, operands) = &work[i] else {
            return i;
        };
        let axes = self.paired_axes(&name.clone(), &params.clone(), *operands);
        if axes.is_empty() {
            return i;
        }
        i = ensure_neighbours(work, i);
        let slots = neighbour_slots(work, i);
        for axis in axes {
            let [b0, b1, a0, a1] = slots.map(|j| local(&work[j]));
            let mut best_cost = slots_cost(work, slots, [b0, b1, a0, a1], cost, objective);
            let mut best = None;
            let mut angles = candidate_angles(axis, &b0, &a0);
            angles.extend(candidate_angles(axis, &b1, &a1));
            for angle in angles {
                let r = rotation(axis, angle);
                let moved = [r.adjoint() * b0, r.adjoint() * b1, a0 * r, a1 * r];
                let c = slots_cost(work, slots, moved, cost, objective);
                if c < best_cost {
                    (best_cost, best) = (c, Some(moved));
                }
            }
            if let Some(moved) = best {
                for (j, m) in slots.into_iter().zip(moved) {
                    set_local(&mut work[j], m);
                }
            }
        }
        i
    }

    fn pauli_images(
        &mut self,
        name: &str,
        params: &[f64],
        operands: [usize; 2],
    ) -> Vec<([usize; 2], [usize; 2])> {
        self.images
            .entry(key(name, params, operands))
            .or_insert_with(|| {
                let g = oriented(name, params, operands);
                let mut out = Vec::new();
                for p in 0..4 {
                    for q in 0..4 {
                        if (p, q) == (0, 0) {
                            continue;
                        }
                        let image = g * kron(&pauli4(p), &pauli4(q)) * g.adjoint();
                        'search: for p2 in 0..4 {
                            for q2 in 0..4 {
                                if (kron(&pauli4(p2), &pauli4(q2)).inner(&image).norm() / 4.0 - 1.0)
                                    .abs()
                                    < 1e-9
                                {
                                    out.push(([p, q], [p2, q2]));
                                    break 'search;
                                }
                            }
                        }
                    }
                }
                out
            })
            .clone()
    }

    /// Shift rotations that commute with a two-qubit gate across it, and Pauli
    /// products across Clifford gates, when that cheapens the neighbours.
    fn dress(
        &mut self,
        steps: Vec<Step>,
        cost: &dyn Fn(&M2) -> usize,
        objective: Objective,
    ) -> Vec<Step> {
        let mut work = steps;
        // One pass over the gates: on the benchmarks a second never removed a
        // gate, and these passes are most of the time spent on generic
        // two-qubit blocks.
        let mut i = 0;
        while i < work.len() {
            let (name, params, operands) = match &work[i] {
                Step::U(..) => {
                    i += 1;
                    continue;
                }
                Step::Gate(name, params, operands) => (name.clone(), params.clone(), *operands),
            };
            // A Pauli moved across the gate changes the rotations next to
            // it, which may then move across it too, and so on: every move
            // lowers the cost, so this ends.
            for _ in 0..if self.flips { MOVE_ROUNDS } else { 1 } {
                i = self.move_commuting(&mut work, i, &name, &params, operands, cost, objective);
                i = self.move_paired(&mut work, i, cost, objective);
                let (paulis, mut flips);
                (i, paulis) = self.move_paulis(&mut work, i, cost, objective);
                flips = false;
                if self.flips {
                    (i, flips) = move_flips(&mut work, i, cost, objective);
                }
                if !paulis && !flips {
                    break;
                }
            }
            i += 1;
        }
        work.retain(|s| !matches!(s, Step::U(_, m) if m.close(&M2::IDENTITY, 1e-8)));
        work
    }

    /// Move rotations that commute with gate `i` (named `name`) across it
    /// when that cheapens its neighbours; returns the gate's (possibly
    /// shifted) index.
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn move_commuting(
        &mut self,
        work: &mut Vec<Step>,
        mut i: usize,
        name: &str,
        params: &[f64],
        operands: [usize; 2],
        cost: &dyn Fn(&M2) -> usize,
        objective: Objective,
    ) -> usize {
        let axes = self.commuting_axes(name, params, operands);
        for q in operands {
            for &axis in &axes[q] {
                let before = match neighbour(work, i, q, -1) {
                    Some(b) => b,
                    None => {
                        work.insert(i, Step::U(q, M2::IDENTITY));
                        i += 1;
                        i - 1
                    }
                };
                let after = match neighbour(work, i, q, 1) {
                    Some(a) => a,
                    None => {
                        work.insert(i + 1, Step::U(q, M2::IDENTITY));
                        i + 1
                    }
                };
                let (b, a) = (local(&work[before]), local(&work[after]));
                let pair_cost = |b: &M2, a: &M2| {
                    step_cost(work, before, b, cost, objective)
                        + step_cost(work, after, a, cost, objective)
                };
                let mut best_cost = pair_cost(&b, &a);
                let mut best_angle = None;
                for angle in candidate_angles(axis, &b, &a) {
                    let r = rotation(axis, angle);
                    let c = pair_cost(&(r.adjoint() * b), &(a * r));
                    if c < best_cost {
                        (best_cost, best_angle) = (c, Some(angle));
                    }
                }
                if let Some(angle) = best_angle {
                    let r = rotation(axis, angle);
                    set_local(&mut work[before], r.adjoint() * b);
                    set_local(&mut work[after], a * r);
                }
            }
        }
        i
    }

    /// Move a Pauli product P⊗Q across Clifford gate `i` if that cheapens its
    /// neighbours: G (P⊗Q) = (P'⊗Q') G. Returns the (possibly shifted) index
    /// of the gate, and whether a product moved.
    fn move_paulis(
        &mut self,
        work: &mut Vec<Step>,
        mut i: usize,
        cost: &dyn Fn(&M2) -> usize,
        objective: Objective,
    ) -> (usize, bool) {
        let Step::Gate(name, params, operands) = &work[i] else {
            return (i, false);
        };
        let images = self.pauli_images(&name.clone(), &params.clone(), *operands);
        if images.is_empty() {
            return (i, false);
        }
        i = ensure_neighbours(work, i);
        let slots = neighbour_slots(work, i);
        let [b0, b1, a0, a1] = slots.map(|j| local(&work[j]));
        let mut best_cost = slots_cost(work, slots, [b0, b1, a0, a1], cost, objective);
        let mut best = None;
        for ([p, q], [p2, q2]) in images {
            let moved = [
                pauli4(p) * b0,
                pauli4(q) * b1,
                a0 * pauli4(p2),
                a1 * pauli4(q2),
            ];
            let c = slots_cost(work, slots, moved, cost, objective);
            if c < best_cost {
                (best_cost, best) = (c, Some(moved));
            }
        }
        let moved = best.is_some();
        if let Some(best) = best {
            for (j, m) in slots.into_iter().zip(best) {
                set_local(&mut work[j], m);
            }
        }
        (i, moved)
    }
}

/// Move a π rotation about any axis across gate `i` when its image there is
/// a product, if that cheapens the neighbours.
///
/// A π rotation `P` (a traceless unitary, up to phase) on one qubit of a
/// gate `G` may come out as `G P G† = M ⊗ Q` with `Q` a Pauli on the other
/// qubit: through CZ, any π rotation about an axis in the XY plane comes out
/// as itself times Z on the other qubit, and through a CX's control as itself
/// times X on the target. [`TwoQubitSynth::move_paulis`] tries the Paulis
/// only, and moving a Z rotation then a Pauli then the Z rotation back, which
/// reaches the others, is three moves that need not each be cheaper. The
/// rotation tried is the one that cancels the single-qubit step before the
/// gate (`P = b†`, when `b` is a π rotation), or the one whose image cancels
/// the step after it (`M = a`). Without a Z gate (IQM's `{r, cz}`), a π
/// rotation on a CZ's control is one gate and the Z rotation it would leave
/// behind two, so this is what removes the control's gates from a lone CX:
/// `r(π, ψ)` on the control on both sides of a CZ is `Z` on its target.
/// Returns the (possibly shifted) index of the gate, and whether a rotation
/// moved.
fn move_flips(
    work: &mut Vec<Step>,
    mut i: usize,
    cost: &dyn Fn(&M2) -> usize,
    objective: Objective,
) -> (usize, bool) {
    let Step::Gate(name, params, operands) = &work[i] else {
        return (i, false);
    };
    let g = oriented(name, params, *operands);
    i = ensure_neighbours(work, i);
    let slots = neighbour_slots(work, i);
    let locals = slots.map(|j| local(&work[j]));
    let mut best_cost = slots_cost(work, slots, locals, cost, objective);
    let mut best = None;
    let paulis = [M2::IDENTITY, pauli(0), pauli(1), pauli(2)];
    for side in 0..2 {
        let other = 1 - side;
        let (b, a) = (locals[side], locals[2 + side]);
        // (P before the gate on `side`, M after it, Q after it on `other`).
        let mut flips: Vec<(M2, M2, M2)> = Vec::new();
        if is_flip(&b) {
            let p = b.adjoint();
            let e = g * on_side(&p, &M2::IDENTITY, side) * g.adjoint();
            for q in &paulis {
                if let Some(m) = product_factor(&e, q, side) {
                    flips.push((p, m, *q));
                    break;
                }
            }
        }
        if is_flip(&a) {
            for q in &paulis {
                let e = g.adjoint() * on_side(&a, q, side) * g;
                if let Some(p) = product_factor(&e, &M2::IDENTITY, side) {
                    flips.push((p, a, *q));
                    break;
                }
            }
        }
        // a G b = (a M† ⊗ Q†) G (P b ⊗ 1), since G (P ⊗ 1) = (M ⊗ Q) G.
        for (p, m, q) in flips {
            let mut moved = locals;
            moved[side] = p * locals[side];
            moved[2 + side] = locals[2 + side] * m.adjoint();
            moved[2 + other] = locals[2 + other] * q.adjoint();
            let c = slots_cost(work, slots, moved, cost, objective);
            if c < best_cost {
                (best_cost, best) = (c, Some(moved));
            }
        }
    }
    let moved = best.is_some();
    if let Some(best) = best {
        for (j, m) in slots.into_iter().zip(best) {
            set_local(&mut work[j], m);
        }
    }
    (i, moved)
}

/// Whether `u` is a π rotation (traceless), up to phase.
fn is_flip(u: &M2) -> bool {
    (u.0[0][0] + u.0[1][1]).norm() < 1e-9
}

/// `m` on qubit `side` and `q` on the other.
fn on_side(m: &M2, q: &M2, side: usize) -> M4 {
    if side == 0 { kron(m, q) } else { kron(q, m) }
}

/// `M` with `e = on_side(M, q, side)`, if `e` is such a product.
fn product_factor(e: &M4, q: &M2, side: usize) -> Option<M2> {
    // Tr over the other qubit against q: Σ |q_kl|² = 2 for a Pauli or 1.
    let mut m = M2::IDENTITY.scale(ZERO);
    for i in 0..2 {
        for j in 0..2 {
            let mut sum = ZERO;
            for k in 0..2 {
                for l in 0..2 {
                    let entry = if side == 0 {
                        e.0[2 * i + k][2 * j + l]
                    } else {
                        e.0[2 * k + i][2 * l + j]
                    };
                    sum += entry * q.0[k][l].conj();
                }
            }
            m.0[i][j] = sum.scale(0.5);
        }
    }
    on_side(&m, q, side).close(e, 1e-9).then_some(m)
}

/// Give both qubits of gate `i` a single-qubit step on each side; returns the
/// gate's (possibly shifted) index.
fn ensure_neighbours(work: &mut Vec<Step>, mut i: usize) -> usize {
    for q in 0..2 {
        if neighbour(work, i, q, -1).is_none() {
            work.insert(i, Step::U(q, M2::IDENTITY));
            i += 1;
        }
        if neighbour(work, i, q, 1).is_none() {
            work.insert(i + 1, Step::U(q, M2::IDENTITY));
        }
    }
    i
}

/// The single-qubit steps around gate `i`: before on 0 and 1, after on 0 and 1.
fn neighbour_slots(work: &[Step], i: usize) -> [usize; 4] {
    [
        neighbour(work, i, 0, -1).unwrap(),
        neighbour(work, i, 1, -1).unwrap(),
        neighbour(work, i, 0, 1).unwrap(),
        neighbour(work, i, 1, 1).unwrap(),
    ]
}

/// What single-qubit step `j`, set to `m`, costs under `objective`.
fn step_cost(
    steps: &[Step],
    j: usize,
    m: &M2,
    cost: &dyn Fn(&M2) -> usize,
    objective: Objective,
) -> usize {
    match objective {
        Objective::InCircuit if is_inner(steps, j) => cost(m) * INNER_WEIGHT,
        _ => cost(m),
    }
}

/// What the steps at `slots`, set to `values`, cost under `objective`.
fn slots_cost(
    steps: &[Step],
    slots: [usize; 4],
    values: [M2; 4],
    cost: &dyn Fn(&M2) -> usize,
    objective: Objective,
) -> usize {
    (0..4)
        .map(|k| step_cost(steps, slots[k], &values[k], cost, objective))
        .sum()
}

/// Whether single-qubit step `j` lies between two gates on its qubit.
fn is_inner(steps: &[Step], j: usize) -> bool {
    let Step::U(q, _) = steps[j] else {
        return false;
    };
    let on_q = |s: &Step| matches!(s, Step::Gate(_, _, operands) if operands.contains(&q));
    steps[..j].iter().any(on_q) && steps[j + 1..].iter().any(on_q)
}

fn local(step: &Step) -> M2 {
    match step {
        Step::U(_, m) => *m,
        Step::Gate(..) => unreachable!(),
    }
}

fn set_local(step: &mut Step, value: M2) {
    if let Step::U(_, m) = step {
        *m = value;
    }
}

/// The index of the single-qubit step on `q` next to step `i`, if no gate on `q` intervenes.
fn neighbour(steps: &[Step], i: usize, q: usize, direction: isize) -> Option<usize> {
    let mut j = i as isize + direction;
    while 0 <= j && (j as usize) < steps.len() {
        match &steps[j as usize] {
            Step::U(on, _) if *on == q => return Some(j as usize),
            Step::Gate(_, _, operands) if operands.contains(&q) => return None,
            _ => {}
        }
        j += direction;
    }
    None
}

/// Angles α where `f(α) = |m(α)_00|²` is 1, 1/2 or 0, i.e. where the Euler
/// angle θ of `m(α)` is 0, π/2 or π, which many bases implement with fewer gates.
pub(crate) fn special_angles(f: impl Fn(f64) -> f64) -> Vec<f64> {
    let (f0, f1, f2) = (f(0.0), f(FRAC_PI_2), f(PI));
    let (a, b, c) = ((f0 + f2) / 2.0, (f0 - f2) / 2.0, f1 - (f0 + f2) / 2.0);
    let r = b.hypot(c);
    if r < 1e-12 {
        return vec![];
    }
    let delta = c.atan2(b);
    let mut out = Vec::new();
    for target in [1.0, 0.5, 0.0] {
        let k = (target - a) / r;
        if k.abs() <= 1.0 + 1e-12 {
            let x = k.clamp(-1.0, 1.0).acos();
            out.push(delta + x);
            out.push(delta - x);
        }
    }
    out
}

/// Angles worth trying for a rotation about `axis` moved from `before` to `after`.
fn candidate_angles(axis: usize, before: &M2, after: &M2) -> Vec<f64> {
    let mut out = vec![0.0];
    out.extend(special_angles(|t| {
        (rotation(axis, t).adjoint() * *before).0[0][0].norm_sqr()
    }));
    out.extend(special_angles(|t| {
        (*after * rotation(axis, t)).0[0][0].norm_sqr()
    }));
    if axis == 2 {
        // Z rotations change only the outer Euler angles: cancel one of them,
        // or both together when θ = 0.
        let (_, phi, lam_b) = euler_zyz(before);
        let (_, phi_a, lam) = euler_zyz(after);
        for base in [phi, -lam, phi + lam_b, -(phi_a + lam)] {
            for extra in [0.0, PI, FRAC_PI_2, -FRAC_PI_2] {
                out.push(base + extra);
            }
        }
    }
    // Dedupe modulo 2π, keeping the first position and the last value, like a
    // Python dict.
    let mut keys: Vec<i64> = Vec::new();
    let mut unique: Vec<f64> = Vec::new();
    for angle in out {
        let k = (remainder(angle, TAU) * 1e9).round() as i64;
        match keys.iter().position(|&x| x == k) {
            Some(pos) => unique[pos] = angle,
            None => {
                keys.push(k);
                unique.push(angle);
            }
        }
    }
    unique
}

/// `target` as `template` between single-qubit gates, or None if the points differ.
fn instantiate(
    target: &Kak,
    template: Vec<Step>,
    reference: &Kak,
    basis: &TwoQubitBasis,
) -> Option<Vec<Step>> {
    if !close3(reference.point, target.point, 1e-7) {
        return None;
    }
    // u ∝ (A C†) T (D† B) on each qubit, where T is the template.
    let mut steps = vec![
        Step::U(0, reference.b1.adjoint() * target.b1),
        Step::U(1, reference.b0.adjoint() * target.b0),
    ];
    for step in template {
        match (&step, &basis.kind) {
            (Step::Gate(name, _, q), BasisKind::CxLike(locals))
                if name == "cx" && basis.name != "cx" =>
            {
                let [after1, after0, before1, before0] = **locals;
                let [control, target_qubit] = *q;
                steps.extend([
                    Step::U(control, before1),
                    Step::U(target_qubit, before0),
                    Step::Gate(basis.name.clone(), vec![], *q),
                    Step::U(control, after1),
                    Step::U(target_qubit, after0),
                ]);
            }
            _ => steps.push(step),
        }
    }
    steps.push(Step::U(0, target.a1 * reference.a1.adjoint()));
    steps.push(Step::U(1, target.a0 * reference.a0.adjoint()));
    Some(merge_locals(steps))
}

/// Whether `steps` implement `u` up to a global phase.
pub fn implements(steps: &[Step], u: &M4) -> bool {
    equal_up_to_phase4(&steps_matrix(steps), u, 1e-8)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gates::{matrix_2q, signature};
    use crate::one_qubit::{bases_for, count_1q};
    use crate::testing::{RandomUnitary, Rng};

    fn standard_2q() -> Vec<M4> {
        let names = [
            "cx", "cy", "cz", "ch", "csx", "swap", "iswap", "dcx", "ecr", "cp", "crx", "cry",
            "crz", "rxx", "ryy", "rzz", "rzx", "cu3", "cu",
        ];
        names
            .iter()
            .map(|n| {
                let count = signature(n).unwrap().1;
                let params: Vec<f64> = (0..count).map(|i| 0.37 + 0.41 * i as f64).collect();
                matrix_2q(n, &params).unwrap()
            })
            .collect()
    }

    #[test]
    fn kak_reconstructs_and_is_canonical() {
        let mut rng = Rng::new(7);
        for _ in 0..2000 {
            let u = rng.unitary4();
            let k = kak(&u);
            let [a, b, c] = k.point;
            assert!(
                FRAC_PI_4 + 1e-9 >= a && a >= b - 1e-9 && b >= c.abs() - 1e-9,
                "{:?}",
                k.point
            );
            assert!(k.matrix().close(&u, 1e-9));
        }
        for u in standard_2q() {
            assert!(kak(&u).matrix().close(&u, 1e-9));
        }
    }

    #[test]
    fn weyl_points() {
        let q = FRAC_PI_4;
        for (name, point) in [
            ("cx", [q, 0.0, 0.0]),
            ("cz", [q, 0.0, 0.0]),
            ("ecr", [q, 0.0, 0.0]),
            ("iswap", [q, q, 0.0]),
            ("swap", [q, q, q]),
        ] {
            let p = kak(&matrix_2q(name, &[]).unwrap()).point;
            assert!(
                (0..3).all(|i| (p[i] - point[i]).abs() < 1e-9),
                "{name} {p:?}"
            );
        }
    }

    #[test]
    fn aligned_templates_reach_their_points() {
        // The aligned three-CX circuits (`cx_templates` with `aligned`) must
        // have the Weyl point they are made for, with every CX on the same
        // control; the usual ones come after them, unchanged.
        let mut rng = Rng::new(31);
        for _ in 0..500 {
            let point = kak(&rng.unitary4()).point;
            let usual = cx_templates(point, false);
            let aligned = cx_templates(point, true);
            assert_eq!(aligned.len(), usual.len() + 2);
            for template in &aligned[..2] {
                let p = kak(&steps_matrix(template)).point;
                assert!(close3(p, point, 1e-9), "{p:?} {point:?}");
                let operands: std::collections::HashSet<[usize; 2]> = template
                    .iter()
                    .filter_map(|s| match s {
                        Step::Gate(_, _, q) => Some(*q),
                        Step::U(..) => None,
                    })
                    .collect();
                assert_eq!(operands.len(), 1);
            }
        }
    }

    #[test]
    fn aligned_syntheses_are_exact_and_no_costlier() {
        // With `TwoQubitSynth::aligned`, every synthesis is still exact and
        // native, needs as many two-qubit gates and no more gates in all
        // than the usual one (the aligned circuits only come first among
        // equals), and for CX, CZ and ECR the three-gate ones run their
        // gates the same way round.
        let bases_1q = bases_for(&["rz", "sx", "x"].iter().map(|s| s.to_string()).collect());
        let cost = |m: &M2| count_1q(m, &bases_1q);
        let total = |steps: &[Step]| -> usize {
            steps
                .iter()
                .map(|s| match s {
                    Step::U(_, m) => cost(m),
                    Step::Gate(..) => 1,
                })
                .sum()
        };
        let mut rng = Rng::new(37);
        let mut samples: Vec<M4> = (0..100).map(|_| rng.unitary4()).collect();
        samples.extend(standard_2q());
        let (mut usual, mut aligned) = (TwoQubitSynth::new(), TwoQubitSynth::aligned());
        for native in ["cx", "cz", "cy", "ch", "ecr"] {
            let basis = two_qubit_basis(native).unwrap();
            let mut same_way = 0;
            for u in &samples {
                for objective in [Objective::Alone, Objective::InCircuit] {
                    let a = aligned
                        .synthesize(u, &basis, Some(&cost), objective)
                        .unwrap();
                    let b = usual.synthesize(u, &basis, Some(&cost), objective).unwrap();
                    assert!(implements(&a, u), "{native}");
                    let gates: Vec<[usize; 2]> = a
                        .iter()
                        .filter_map(|s| match s {
                            Step::Gate(n, _, q) if n == native => Some(*q),
                            Step::Gate(..) => panic!("{native}: a gate not native"),
                            Step::U(..) => None,
                        })
                        .collect();
                    let two = |s: &[Step]| s.iter().filter(|s| matches!(s, Step::Gate(..))).count();
                    assert_eq!(two(&a), two(&b), "{native}");
                    if objective == Objective::Alone {
                        assert!(
                            total(&a) <= total(&b),
                            "{native}: {} > {}",
                            total(&a),
                            total(&b)
                        );
                    }
                    if gates.len() == 3 && gates.iter().all(|g| *g == gates[0]) {
                        same_way += 1;
                    }
                }
            }
            // CY and CH reach the CX templates through local gates that
            // cost more on one side, and then other templates win (0 and
            // 94 here); CX, CZ and ECR align all 200.
            if ["cx", "cz", "ecr"].contains(&native) {
                assert!(same_way >= 200, "{native}: {same_way} syntheses aligned");
            }
        }
    }

    #[test]
    fn synthesis_is_exact_with_and_without_dressing() {
        let bases_1q = bases_for(&["rz", "sx", "x"].iter().map(|s| s.to_string()).collect());
        let cost = |m: &M2| count_1q(m, &bases_1q);
        let mut rng = Rng::new(5);
        let mut samples: Vec<M4> = (0..100).map(|_| rng.unitary4()).collect();
        samples.extend(standard_2q());
        let mut synth = TwoQubitSynth::new();
        for native in [
            "cx",
            "cz",
            "cy",
            "ch",
            "ecr",
            "rzz",
            "rxx",
            "ryy",
            "rzx",
            "cp",
            "iswap",
            "sqrt_iswap",
            "sqrt_swap",
        ] {
            let basis = two_qubit_basis(native).unwrap();
            for u in &samples {
                for steps in [
                    synth.synthesize(u, &basis, None, Objective::Alone).unwrap(),
                    synth
                        .synthesize(u, &basis, Some(&cost), Objective::Alone)
                        .unwrap(),
                ] {
                    assert!(implements(&steps, u), "{native}");
                    assert!(steps.iter().all(|s| matches!(s, Step::U(..))
                        || matches!(s, Step::Gate(n, ..) if n == native)));
                }
            }
        }
    }

    #[test]
    fn dressing_with_flips_is_exact_and_shortens_cx_on_phased_x_bases() {
        // Exact on random unitaries and the standard gates, for {r, cz} and
        // {rz, r, cz}, and never costlier than the single pass on them in
        // total; a lone CX is r, CZ, r on its target, which the single
        // pass misses (it leaves gates on the control).
        let mut rng = Rng::new(23);
        let mut samples: Vec<M4> = (0..60).map(|_| rng.unitary4()).collect();
        samples.extend(standard_2q());
        let total = |steps: &[Step], cost: &dyn Fn(&M2) -> usize| -> usize {
            steps
                .iter()
                .map(|s| match s {
                    Step::U(_, m) => cost(m),
                    Step::Gate(..) => 1,
                })
                .sum()
        };
        let cx = crate::gates::matrix_2q("cx", &[]).unwrap();
        for set in [&["r"][..], &["rz", "r"]] {
            let bases_1q = bases_for(&set.iter().map(|s| s.to_string()).collect());
            let cost = |m: &M2| count_1q(m, &bases_1q);
            let basis = two_qubit_basis("cz").unwrap();
            let (mut plain, mut flips) =
                (TwoQubitSynth::new(), TwoQubitSynth::new().with_flips(true));
            let (mut sum_plain, mut sum_flips) = (0, 0);
            for u in &samples {
                let a = plain
                    .synthesize(u, &basis, Some(&cost), Objective::Alone)
                    .unwrap();
                let b = flips
                    .synthesize(u, &basis, Some(&cost), Objective::Alone)
                    .unwrap();
                assert!(implements(&b, u), "{set:?}");
                sum_plain += total(&a, &cost);
                sum_flips += total(&b, &cost);
            }
            assert!(sum_flips <= sum_plain, "{set:?}: {sum_flips} > {sum_plain}");
            let steps = flips
                .synthesize(&cx, &basis, Some(&cost), Objective::Alone)
                .unwrap();
            assert_eq!(total(&steps, &cost), 3, "{set:?}");
            let lone = plain
                .synthesize(&cx, &basis, Some(&cost), Objective::Alone)
                .unwrap();
            assert!(total(&lone, &cost) > 3, "{set:?}");
        }
    }

    #[test]
    fn negligible_interactions_are_dropped() {
        let cx_basis = two_qubit_basis("cx").unwrap();
        let mut synth = TwoQubitSynth::new();
        let count = |synth: &mut TwoQubitSynth, u: &M4| {
            synth
                .synthesize(u, &cx_basis, None, Objective::Alone)
                .unwrap()
                .iter()
                .filter(|s| matches!(s, Step::Gate(..)))
                .count()
        };
        // cp(θ) needs 2 CX; below about π/2^14.5 its interaction is dropped.
        for (k, expected) in [(10, 2), (14, 2), (15, 0), (20, 0)] {
            let theta = PI / 2f64.powi(k);
            let u = matrix_2q("cp", &[theta]).unwrap();
            assert_eq!(count(&mut synth, &u), expected, "cp(π/2^{k})");
            let steps = synth
                .synthesize(&u, &cx_basis, None, Objective::Alone)
                .unwrap();
            let error = 1.0 - (steps_matrix(&steps).adjoint() * u).trace().norm_sqr() / 16.0;
            assert!(error < 1e-8, "{error}");
        }
        // CX followed by a tiny YY rotation: one CX.
        let u = matrix_2q("ryy", &[2e-5]).unwrap() * cx();
        assert_eq!(count(&mut synth, &u), 1);
        assert!(infidelity([0.1, 0.0, 0.0], [0.1, 0.0, 0.0]) == 0.0);
    }

    #[test]
    fn cx_counts_are_optimal() {
        let basis = two_qubit_basis("cx").unwrap();
        let mut synth = TwoQubitSynth::new();
        for (name, params, count) in [
            ("cz", vec![], 1),
            ("ch", vec![], 1),
            ("crz", vec![0.37], 2),
            ("iswap", vec![], 2),
            ("swap", vec![], 3),
        ] {
            let steps = synth
                .synthesize(
                    &matrix_2q(name, &params).unwrap(),
                    &basis,
                    None,
                    Objective::Alone,
                )
                .unwrap();
            assert_eq!(
                steps.iter().filter(|s| matches!(s, Step::Gate(..))).count(),
                count,
                "{name}"
            );
        }
        assert!(two_qubit_basis("swap").is_none(), "SWAP cannot entangle");
    }
}
