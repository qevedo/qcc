//! Compilation that uses what is known about a circuit's ends.
//!
//! A compiler that keeps the whole unitary ignores two facts about almost
//! every circuit that runs on a machine: every qubit starts in |0>, and at
//! the end every qubit is measured in the computational basis (or dropped).
//! Two-qubit blocks at the ends then need fewer two-qubit gates than a
//! general two-qubit unitary's three:
//!
//! - **State preparation.** A block both of whose qubits are still |0> only
//!   has to prepare the state U|00>: by its Schmidt decomposition,
//!   (A ⊗ B) · CX · (Ry ⊗ I), one CX, none for a product state.
//! - **Isometry.** A block with one qubit still |0> only has to agree with U
//!   on the two inputs where that qubit is |0>: two CXs always suffice
//!   (from the diagonal trick below, applied to U†).
//! - **Up to a diagonal.** A block after which both qubits are only measured
//!   may be followed by any diagonal gate, which changes no outcome's
//!   probability: D · U needs two CXs for a well-chosen D (Shende, Markov and
//!   Bullock, "Smaller two-qubit circuits for quantum communication and
//!   computation", DATE 2004, arXiv:quant-ph/0308033; the closed form for D
//!   is the one Qiskit's `TwoQubitDecomposeUpToDiagonal` used).
//!
//! Diagonal gates acting only on qubits still in |0> are phases and go;
//! with [`Keep::Counts`], so do diagonal gates after which their qubits are
//! only measured. A wire that a block leaves in |0> whatever comes in on
//! the other (a SWAP with an idle qubit, routing's usual way of moving a
//! state) stays known, so the blocks after it profit too.
//!
//! This runs after the usual compilation, on its output, and only when the
//! caller asks for it ([`Keep::State`] or [`Keep::Counts`]): the result is
//! then no longer the same unitary, only the same state from |0...0> (up to
//! a global phase), or the same distribution of outcomes. Every replacement
//! is checked on the gates actually synthesized before it is used; the
//! tests check whole circuits by their states and distributions.
//!
//! `benchmarks/ideas/boundary.py` measured the idea first, in Python on
//! QCC's outputs; `benchmarks/compilation/ends.py` measures this pass.

use crate::gates::{matrix_1q, matrix_2q};
use crate::ir::{Instruction, cost};
use crate::linalg::{C, M2, M4, ONE, ZERO, kron};
use crate::lower::{Lowering, SynthesisCache};
use crate::passes::{
    Item, collect_blocks, merge_single_qubit_runs, on_the_same_pairs, pair_matrix, qubit_count,
};
use crate::two_qubit::Objective;

/// What a compilation must keep of its input.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Keep {
    /// The whole unitary (up to a global phase): nothing is assumed about
    /// the ends. The default, and what every other pass keeps.
    Unitary,
    /// The state reached from |0...0>, up to a global phase.
    State,
    /// The distribution of outcomes, from |0...0>, of measuring every qubit
    /// in the computational basis at the end (and of the circuit's own
    /// measurements). The final state's phases are not kept.
    Counts,
}

impl Keep {
    /// "unitary", "state" or "counts".
    pub fn parse(name: &str) -> Result<Keep, String> {
        match name {
            "unitary" => Ok(Keep::Unitary),
            "state" => Ok(Keep::State),
            "counts" => Ok(Keep::Counts),
            other => Err(format!(
                "unknown contract '{other}': expected 'unitary', 'state' or 'counts'"
            )),
        }
    }
}

/// How many times the rewrite runs at most: merging the single-qubit gates
/// after one round can form new blocks at the ends. On the benchmark
/// circuits a third round changed nothing.
const ROUNDS: usize = 3;

/// Below this, an amplitude is zero: a wire whose amplitudes of |1> are all
/// below it is still |0>, and a Schmidt coefficient below it is dropped.
const ZERO_AMPLITUDE: f64 = 1e-9;

/// How far a synthesized replacement may be from what it replaces (in each
/// matrix entry, after the global phase is taken out).
const CHECK: f64 = 1e-8;

/// `instructions`, compiled for `native` gates, rewritten to use what is
/// known about their ends under `keep`, then with their single-qubit runs
/// merged; the input itself if that is not cheaper (two-qubit gates first,
/// then all gates). [`Keep::Unitary`] returns the input.
///
/// The two-qubit gates stay on the pairs they were on, but a replacement
/// may run a CX-like gate the other way round: on a device whose couplers
/// have a direction, turn them round afterwards.
pub fn with_known_ends(
    instructions: Vec<Instruction>,
    native: &[String],
    keep: Keep,
) -> Vec<Instruction> {
    match keep {
        Keep::Unitary => instructions,
        Keep::State => polished(instructions, native, Keep::State),
        Keep::Counts => {
            // What keeps the state keeps the counts, and each is greedy:
            // either may end cheaper (the 8-qubit QFT: no CX as a state, 2
            // as counts).
            let as_state = polished(instructions.clone(), native, Keep::State);
            let as_counts = polished(instructions, native, Keep::Counts);
            if cost(&as_counts) <= cost(&as_state) {
                as_counts
            } else {
                as_state
            }
        }
    }
}

/// The rewrite under `keep`, then the pipeline and the rewrite again while
/// that gets cheaper.
fn polished(instructions: Vec<Instruction>, native: &[String], keep: Keep) -> Vec<Instruction> {
    let mut lowering = Lowering::new(native.iter().cloned());
    let cache = SynthesisCache::new();
    let mut best = rounds(instructions, &mut lowering, keep);
    // The rewritten blocks come out of a plain synthesis, with none of the
    // pipeline's last passes (Pauli and rotation pairs, gates moved
    // through symmetric blocks): on the chip with CX, the 16-qubit QFT's
    // gates in all went from 520 to 971 for 353 → 212 CXs before this.
    // So the pipeline runs again on the result, on the same pairs (it
    // keeps the unitary of what it is given), and the rewrite after it,
    // while that gets cheaper.
    for _ in 0..POLISH_ROUNDS {
        let polished = match on_the_same_pairs(&best, native, &cache) {
            Ok(polished) if cost(&polished) < cost(&best) => polished,
            _ => break,
        };
        let next = rounds(polished, &mut lowering, keep);
        if cost(&next) >= cost(&best) {
            break;
        }
        best = next;
    }
    best
}

/// How many times at most [`polished`] runs the pipeline again.
const POLISH_ROUNDS: usize = 2;

/// Up to [`ROUNDS`] rounds of [`round`], each with its single-qubit runs
/// merged, while they get cheaper.
fn rounds(instructions: Vec<Instruction>, lowering: &mut Lowering, keep: Keep) -> Vec<Instruction> {
    let mut best = instructions;
    for _ in 0..ROUNDS {
        let next = round(&best, lowering, keep);
        let next = merge_single_qubit_runs(next, &lowering.native, &lowering.bases_1q);
        if cost(&next) >= cost(&best) {
            break;
        }
        best = next;
    }
    best
}

/// One pass over the circuit's blocks, in order, tracking which wires are
/// still |0>.
fn round(instructions: &[Instruction], lowering: &mut Lowering, keep: Keep) -> Vec<Instruction> {
    let qubits = qubit_count(instructions);
    let (items, blocks) = collect_blocks(instructions.to_vec());
    // The items on each wire, in order, for what comes after an item.
    let touched = |item: &Item| -> Vec<usize> {
        match item {
            Item::Inst(inst) => inst.qubits.to_vec(),
            &Item::Block(b) => blocks[b].pair.to_vec(),
        }
    };
    let mut on_wire: Vec<Vec<usize>> = vec![Vec::new(); qubits];
    for (i, item) in items.iter().enumerate() {
        for q in touched(item) {
            on_wire[q].push(i);
        }
    }
    // With `Counts`, whether wire `q` ends after item `i`: what follows on
    // it is measured at once (or never touched again), perhaps after
    // single-qubit gates if `gates` allows them (before any barrier).
    // Returns those gates' items. A diagonal gate just before such an end
    // changes no outcome's probability, whatever happens after the
    // measurements: they leave each outcome's branch with its own phase.
    let ends_after = |q: usize, i: usize, gates: bool| -> Option<Vec<usize>> {
        if keep != Keep::Counts {
            return None;
        }
        let wire = &on_wire[q];
        let from = wire.partition_point(|&j| j <= i);
        let mut tail = Vec::new();
        let mut barrier = false;
        for &j in &wire[from..] {
            match &items[j] {
                Item::Inst(inst) if inst.name == "measure" => return Some(tail),
                Item::Inst(inst) if inst.name == "barrier" => barrier = true,
                Item::Inst(inst)
                    if gates && !barrier && inst.is_gate() && inst.qubits.len() == 1 =>
                {
                    tail.push(j)
                }
                _ => return None,
            }
        }
        Some(tail)
    };
    // Single-qubit gates taken into a block before them.
    let mut consumed = vec![false; items.len()];
    let mut zero = vec![true; qubits];
    // The single-qubit gates met on each wire while it was still |0>, not
    // emitted yet: the wire is in the state they prepare, and the next
    // block on it takes them in (collected blocks start at their first
    // two-qubit gate).
    let mut lead: Vec<Vec<Instruction>> = vec![Vec::new(); qubits];
    let mut out = Vec::with_capacity(instructions.len());
    let flush = |q: usize, lead: &mut Vec<Vec<Instruction>>, out: &mut Vec<Instruction>| {
        // Its leading diagonal gates are phases on |0>.
        let run = std::mem::take(&mut lead[q]);
        out.extend(run.into_iter().skip_while(is_diagonal));
    };
    for (i, item) in items.iter().enumerate() {
        if consumed[i] {
            continue;
        }
        match item {
            Item::Inst(inst) => {
                let one_qubit_gate = inst.is_gate() && inst.qubits.len() == 1;
                if one_qubit_gate && zero[inst.qubits[0]] {
                    lead[inst.qubits[0]].push(inst.clone());
                    continue;
                }
                for &q in &inst.qubits {
                    flush(q, &mut lead, &mut out);
                }
                match inst.name.as_str() {
                    "reset" => zero[inst.qubits[0]] = true,
                    "barrier" => {}
                    _ if inst.is_gate() && is_diagonal(inst) => {
                        // Invisible to the measurements after it.
                        if inst
                            .qubits
                            .iter()
                            .all(|&q| ends_after(q, i, false).is_some())
                        {
                            continue;
                        }
                        // Kept, but a wire in |0> stays so: a diagonal gate
                        // maps no basis state to another.
                    }
                    _ => {
                        for &q in &inst.qubits {
                            zero[q] = false;
                        }
                    }
                }
                out.push(inst.clone());
            }
            &Item::Block(b) => {
                let block = &blocks[b];
                let [p, q] = block.pair;
                let known = [zero[p], zero[q]];
                let mut body = std::mem::take(&mut lead[p]);
                body.append(&mut lead[q]);
                body.extend(block.instructions.iter().cloned());
                let tails = (ends_after(p, i, true), ends_after(q, i, true));
                let ends = if let (Some(a), Some(b)) = tails {
                    for j in a.into_iter().chain(b) {
                        consumed[j] = true;
                        if let Item::Inst(inst) = &items[j] {
                            body.push(inst.clone());
                        }
                    }
                    true
                } else {
                    false
                };
                let (replacement, matrix) = shortest(block.pair, &body, known, ends, lowering);
                let stays = match matrix {
                    Some(m) => leaves_zero(&m, known),
                    None => [false, false],
                };
                zero[p] = stays[0];
                zero[q] = stays[1];
                out.extend(replacement);
            }
        }
    }
    for q in 0..qubits {
        flush(q, &mut lead, &mut out);
    }
    out
}

/// The cheapest circuit found for a block on `pair` whose wires are known
/// to be |0> where `known` says, and are only measured after it if `ends`;
/// with the matrix of what was chosen (None if a gate has none).
fn shortest(
    pair: [usize; 2],
    instructions: &[Instruction],
    known: [bool; 2],
    ends: bool,
    lowering: &mut Lowering,
) -> (Vec<Instruction>, Option<M4>) {
    let mut best = instructions.to_vec();
    // Gates that change nothing the contract keeps, at either end.
    let mut stripped = strip_front(instructions, pair, known);
    if ends {
        stripped = strip_back(&stripped);
    }
    let Some(u) = pair_matrix(pair, &stripped) else {
        return (best, None);
    };
    if cost(&stripped) < cost(&best) {
        best = stripped;
    }
    let mut candidates: Vec<(M4, Fit)> = Vec::new();
    match known {
        [true, true] => candidates.push((state_preparation(&u), Fit::Columns(&[0]))),
        [true, false] => candidates.push((isometry(&u, 0), Fit::Columns(&[0, 1]))),
        [false, true] => candidates.push((isometry(&u, 1), Fit::Columns(&[0, 2]))),
        [false, false] => {}
    }
    if ends {
        candidates.push((up_to_diagonal(&u), Fit::UpToDiagonal));
        if known == [true, true] {
            // Only the probabilities of U|00> matter: prepare their square
            // roots, which needs no CX when they are a product.
            let mut real = M4::IDENTITY;
            for r in 0..4 {
                real.0[r][0] = C::new(u.0[r][0].norm(), 0.0);
            }
            candidates.push((state_preparation(&real), Fit::Magnitudes));
        }
    }
    for (v, fit) in candidates {
        let Ok(mut synthesized) = lowering.two_qubit(&v, pair, Objective::Alone) else {
            continue;
        };
        if ends {
            synthesized = strip_back(&synthesized);
        }
        // Checked on the gates themselves, not on the matrix asked for.
        let Some(got) = pair_matrix(pair, &synthesized) else {
            continue;
        };
        if fit.holds(&got, &u) && cost(&synthesized) < cost(&best) {
            best = synthesized;
        }
    }
    let matrix = pair_matrix(pair, &best);
    (best, matrix)
}

/// What a replacement V must have in common with the block's U.
#[derive(Clone, Copy)]
enum Fit {
    /// The same columns (the inputs with the known wires in |0>), up to one
    /// global phase.
    Columns(&'static [usize]),
    /// V = D · U for a diagonal D.
    UpToDiagonal,
    /// V|00> and U|00> have amplitudes of the same magnitudes.
    Magnitudes,
}

impl Fit {
    fn holds(self, v: &M4, u: &M4) -> bool {
        match self {
            Fit::Columns(columns) => {
                let overlap: C = columns
                    .iter()
                    .map(|&k| (0..4).map(|r| u.0[r][k].conj() * v.0[r][k]).sum::<C>())
                    .sum();
                if overlap.norm() < 0.5 {
                    return false;
                }
                let phase = overlap / overlap.norm();
                columns
                    .iter()
                    .all(|&k| (0..4).all(|r| (v.0[r][k] - phase * u.0[r][k]).norm() < CHECK))
            }
            Fit::Magnitudes => (0..4).all(|r| (v.0[r][0].norm() - u.0[r][0].norm()).abs() < CHECK),
            Fit::UpToDiagonal => {
                let d = *v * u.adjoint();
                (0..4).all(|r| {
                    (0..4).all(|c| {
                        let x = d.0[r][c].norm();
                        if r == c {
                            (x - 1.0).abs() < CHECK
                        } else {
                            x < CHECK
                        }
                    })
                })
            }
        }
    }
}

/// Whether `inst` has a diagonal matrix (a Z rotation, a controlled phase,
/// a ZZ rotation...).
fn is_diagonal(inst: &Instruction) -> bool {
    let off = |m: &[&[C]]| {
        m.iter().enumerate().all(|(r, row)| {
            row.iter()
                .enumerate()
                .all(|(c, x)| r == c || x.norm() < 1e-12)
        })
    };
    match inst.qubits.len() {
        1 => matrix_1q(&inst.name, &inst.params).is_some_and(|m| off(&[&m.0[0], &m.0[1]])),
        2 => matrix_2q(&inst.name, &inst.params)
            .is_some_and(|m| off(&[&m.0[0], &m.0[1], &m.0[2], &m.0[3]])),
        _ => false,
    }
}

/// `instructions` without the diagonal gates that act, at the block's
/// start, only on wires still |0>: phases. A diagonal gate on a |0> wire
/// and a busy one stays, as it may act on the busy one.
fn strip_front(
    instructions: &[Instruction],
    pair: [usize; 2],
    known: [bool; 2],
) -> Vec<Instruction> {
    let mut pristine = known;
    let wire = |q: usize| usize::from(q == pair[1]);
    let mut out = Vec::with_capacity(instructions.len());
    for inst in instructions {
        if is_diagonal(inst) && inst.qubits.iter().all(|&q| pristine[wire(q)]) {
            continue;
        }
        for &q in &inst.qubits {
            pristine[wire(q)] = false;
        }
        out.push(inst.clone());
    }
    out
}

/// `instructions` without the diagonal gates after which their wires do
/// nothing more: they change no outcome's probability.
fn strip_back(instructions: &[Instruction]) -> Vec<Instruction> {
    let mut done: Vec<usize> = Vec::new(); // wires a non-diagonal gate was found on
    let mut keep = vec![true; instructions.len()];
    for (i, inst) in instructions.iter().enumerate().rev() {
        if is_diagonal(inst) && inst.qubits.iter().all(|q| !done.contains(q)) {
            keep[i] = false;
            continue;
        }
        done.extend(inst.qubits.iter().copied());
    }
    instructions
        .iter()
        .zip(keep)
        .filter(|&(_, k)| k)
        .map(|(inst, _)| inst.clone())
        .collect()
}

/// Which wires of a block with matrix `m` are |0> after it, for every input
/// with the `known` wires in |0>.
fn leaves_zero(m: &M4, known: [bool; 2]) -> [bool; 2] {
    // Wire 0 is the most significant bit (2), wire 1 the least (1).
    let bit = |w: usize| 2 >> w;
    let inputs: Vec<usize> = (0..4)
        .filter(|&k| (0..2).all(|w| !known[w] || k & bit(w) == 0))
        .collect();
    [0, 1].map(|w| {
        inputs.iter().all(|&k| {
            (0..4)
                .filter(|r| r & bit(w) != 0)
                .all(|r| m.0[r][k].norm() < ZERO_AMPLITUDE)
        })
    })
}

/// A unitary V with at most one CX and V|00> = U|00>, from the Schmidt
/// decomposition of U|00> = σ0 |a0 b0> + σ1 |a1 b1>:
/// V = (A ⊗ B) · CX · (Ry(2θ) ⊗ I) with cos θ = σ0, sin θ = σ1. A product
/// state (σ1 = 0) needs no CX: V = A ⊗ B.
fn state_preparation(u: &M4) -> M4 {
    // The state as a 2×2 matrix: rows the first wire, columns the second.
    let m = M2::new(u.0[0][0], u.0[1][0], u.0[2][0], u.0[3][0]);
    let (a, sigma) = left_singular(&m);
    // Row k of A† M is σk b_kᵀ.
    let am = a.adjoint() * m;
    let b0 = [am.0[0][0] / sigma[0], am.0[0][1] / sigma[0]];
    let b1 = if sigma[1] > ZERO_AMPLITUDE {
        [am.0[1][0] / sigma[1], am.0[1][1] / sigma[1]]
    } else {
        [-b0[1].conj(), b0[0].conj()]
    };
    let b = M2::new(b0[0], b1[0], b0[1], b1[1]);
    if sigma[1] <= ZERO_AMPLITUDE {
        return kron(&a, &b);
    }
    let theta = sigma[1].atan2(sigma[0]);
    let ry = M2::new(
        C::new(theta.cos(), 0.0),
        C::new(-theta.sin(), 0.0),
        C::new(theta.sin(), 0.0),
        C::new(theta.cos(), 0.0),
    );
    let cx = matrix_2q("cx", &[]).expect("a standard gate");
    kron(&a, &b) * cx * kron(&ry, &M2::IDENTITY)
}

/// The left singular vectors of `m` (as the columns of a unitary, the
/// larger singular value first) and its singular values: the eigenvectors
/// of the Hermitian M M†, found in closed form.
fn left_singular(m: &M2) -> (M2, [f64; 2]) {
    let h = *m * m.adjoint();
    let (p, r, q) = (h.0[0][0].re, h.0[1][1].re, h.0[0][1]);
    let mean = (p + r) / 2.0;
    let spread = (((p - r) / 2.0).powi(2) + q.norm_sqr()).sqrt();
    let large = mean + spread;
    // σ0 σ1 = |det m|, more accurate for a small σ1 than mean - spread.
    let small = m.det().norm() / large.sqrt();
    // (q, λ - p) is an eigenvector for λ unless q = 0, when h is diagonal.
    let first = if q.norm() > 1e-14 {
        let v = [q, C::new(large - p, 0.0)];
        let norm = (v[0].norm_sqr() + v[1].norm_sqr()).sqrt();
        [v[0] / norm, v[1] / norm]
    } else if p >= r {
        [ONE, ZERO]
    } else {
        [ZERO, ONE]
    };
    let second = [-first[1].conj(), first[0].conj()];
    (
        M2::new(first[0], second[0], first[1], second[1]),
        [large.sqrt(), small],
    )
}

/// `u` scaled to determinant 1.
fn special(u: &M4) -> M4 {
    let det = u.det();
    // A fourth root of the determinant.
    let root = C::from_polar(det.norm().powf(0.25), det.arg() / 4.0);
    u.scale(root.inv())
}

/// A diagonal D for which D · U needs at most two CX-like gates, for U in
/// SU(4): the condition is that the trace of γ(D U) = D U (Y⊗Y) (D U)ᵀ (Y⊗Y)
/// be real (Shende, Markov and Bullock), and with D = diag(1, 1, e^{-iψ},
/// e^{iψ}) one angle ψ makes it so.
fn real_trace_diagonal(m: &M4) -> [C; 4] {
    let m = &m.0;
    let a1 = -m[1][3] * m[2][0] + m[1][2] * m[2][1] + m[1][1] * m[2][2] - m[1][0] * m[2][3];
    let a2 = m[0][3] * m[3][0] - m[0][2] * m[3][1] - m[0][1] * m[3][2] + m[0][0] * m[3][3];
    let psi = (a1.im + a2.im).atan2(a1.re - a2.re);
    [ONE, ONE, C::from_polar(1.0, -psi), C::from_polar(1.0, psi)]
}

fn diagonal(d: [C; 4]) -> M4 {
    let mut out = M4([[ZERO; 4]; 4]);
    for (k, x) in d.into_iter().enumerate() {
        out.0[k][k] = x;
    }
    out
}

/// D · U with at most two CX-like gates, D diagonal.
fn up_to_diagonal(u: &M4) -> M4 {
    let s = special(u);
    diagonal(real_trace_diagonal(&s)) * s
}

/// A unitary V with at most two CX-like gates that agrees with U, up to a
/// global phase, on the inputs where `wire` (0 the first, 1 the second) is
/// |0>. With C = D · U† of at most two CXs (D diagonal), U = C† D up to a
/// phase, and on those inputs D acts as the diagonal E that copies each of
/// their entries to the input with `wire` flipped: E acts on the other wire
/// only, so V = C† E needs no more CXs than C.
fn isometry(u: &M4, wire: usize) -> M4 {
    let s = special(&u.adjoint());
    let d = real_trace_diagonal(&s);
    let c = diagonal(d) * s;
    let bit = 2 >> wire;
    let e = [0, 1, 2, 3].map(|k| d[k & !bit]);
    c.adjoint() * diagonal(e)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::{RandomUnitary, Rng, circuit_unitary};
    use crate::two_qubit::cx_count;

    fn native() -> Vec<String> {
        ["rz", "sx", "x", "cx"].map(String::from).to_vec()
    }

    #[test]
    fn closed_forms_need_the_promised_cxs() {
        let mut rng = Rng::new(11);
        for _ in 0..200 {
            let u = rng.unitary4();
            let v = state_preparation(&u);
            assert!(cx_count(&v) <= 1);
            assert!(Fit::Columns(&[0]).holds(&v, &u));
            let w = up_to_diagonal(&u);
            assert!(cx_count(&w) <= 2);
            assert!(Fit::UpToDiagonal.holds(&w, &u));
            for (wire, fit) in [(0, Fit::Columns(&[0, 1])), (1, Fit::Columns(&[0, 2]))] {
                let v = isometry(&u, wire);
                assert!(cx_count(&v) <= 2);
                assert!(fit.holds(&v, &u), "wire {wire}");
            }
        }
    }

    #[test]
    fn product_states_need_no_cx() {
        let mut rng = Rng::new(3);
        for _ in 0..50 {
            let u = kron(&rng.unitary2(), &rng.unitary2()) * matrix_2q("cz", &[]).unwrap();
            assert_eq!(cx_count(&state_preparation(&u)), 0);
        }
    }

    /// The state of `instructions` on `n` qubits from |0...0>.
    fn state(instructions: &[Instruction], n: usize) -> Vec<C> {
        circuit_unitary(instructions, n)
            .iter()
            .map(|row| row[0])
            .collect()
    }

    fn same_state(a: &[C], b: &[C]) -> bool {
        let overlap: C = a.iter().zip(b).map(|(x, y)| x.conj() * y).sum();
        (overlap.norm() - 1.0).abs() < 1e-7
    }

    fn same_counts(a: &[C], b: &[C]) -> bool {
        a.iter()
            .zip(b)
            .all(|(x, y)| (x.norm_sqr() - y.norm_sqr()).abs() < 1e-7)
    }

    /// A random circuit of general two-qubit blocks, compiled.
    fn random_circuit(rng: &mut Rng, n: usize, blocks: usize) -> Vec<Instruction> {
        let mut raw = Vec::new();
        for _ in 0..blocks {
            let a = (rng.uniform() * n as f64) as usize % n;
            let b = (a + 1 + (rng.uniform() * (n - 1) as f64) as usize % (n - 1)) % n;
            for q in [a, b] {
                let angles = [
                    rng.uniform() * 6.3,
                    rng.uniform() * 6.3,
                    rng.uniform() * 6.3,
                ];
                raw.push(Instruction::gate("u", [q], angles));
            }
            raw.push(Instruction::gate("cx", [a, b], []));
            for q in [a, b] {
                raw.push(Instruction::gate("ry", [q], [rng.uniform() * 6.3]));
            }
            raw.push(Instruction::gate("cx", [b, a], []));
            raw.push(Instruction::gate("rz", [a], [rng.uniform() * 6.3]));
            raw.push(Instruction::gate("cx", [a, b], []));
        }
        crate::passes::compile(raw, native()).unwrap()
    }

    #[test]
    fn states_and_counts_are_kept() {
        let mut rng = Rng::new(5);
        for trial in 0..40 {
            let n = 2 + trial % 4;
            let compiled = random_circuit(&mut rng, n, 2 + trial % 7);
            let before = state(&compiled, n);
            let as_state = with_known_ends(compiled.clone(), &native(), Keep::State);
            assert!(same_state(&before, &state(&as_state, n)), "trial {trial}");
            assert!(cost(&as_state) <= cost(&compiled));
            let as_counts = with_known_ends(compiled.clone(), &native(), Keep::Counts);
            assert!(same_counts(&before, &state(&as_counts, n)), "trial {trial}");
            assert!(cost(&as_counts) <= cost(&as_state));
        }
    }

    #[test]
    fn a_first_block_prepares_a_state_with_one_cx() {
        let mut rng = Rng::new(8);
        let compiled = random_circuit(&mut rng, 2, 1);
        assert_eq!(cost(&compiled).0, 3);
        let out = with_known_ends(compiled.clone(), &native(), Keep::State);
        assert_eq!(cost(&out).0, 1);
        assert!(same_state(&state(&compiled, 2), &state(&out, 2)));
    }

    #[test]
    fn a_swap_with_an_idle_qubit_is_two_cxs_and_keeps_it_known() {
        // A state on qubit 0 moved to qubit 2 through idle qubit 1, then
        // entangled with qubit 3: each SWAP has a |0> input.
        let mut raw = vec![
            Instruction::gate("h", [0], []),
            Instruction::gate("t", [0], []),
            Instruction::gate("h", [3], []),
            Instruction::gate("swap", [0, 1], []),
            Instruction::gate("swap", [1, 2], []),
        ];
        raw.push(Instruction::gate("cx", [2, 3], []));
        let compiled = crate::passes::compile(raw, native()).unwrap();
        let out = with_known_ends(compiled.clone(), &native(), Keep::State);
        assert!(same_state(&state(&compiled, 4), &state(&out, 4)));
        assert!(
            cost(&out).0 < cost(&compiled).0,
            "{:?} {:?}",
            cost(&out),
            cost(&compiled)
        );
    }

    #[test]
    fn diagonal_gates_before_measurements_go_with_counts_only() {
        let raw = vec![
            Instruction::gate("h", [0], []),
            Instruction::gate("h", [1], []),
            Instruction::gate("cz", [0, 1], []),
            Instruction::gate("rz", [0], [0.3]),
        ];
        let compiled = crate::passes::compile(raw, native()).unwrap();
        let counts = with_known_ends(compiled.clone(), &native(), Keep::Counts);
        assert_eq!(cost(&counts).0, 0);
        let kept = with_known_ends(compiled.clone(), &native(), Keep::State);
        assert!(same_state(&state(&compiled, 2), &state(&kept, 2)));
        assert_eq!(
            with_known_ends(compiled.clone(), &native(), Keep::Unitary),
            compiled
        );
    }

    #[test]
    fn measurements_and_resets_are_respected() {
        // After a reset the wire is |0> again; after a measurement it is not.
        let mut rng = Rng::new(21);
        let mut raw = random_circuit(&mut rng, 2, 2);
        raw.push(Instruction {
            name: "measure".into(),
            qubits: [0].into_iter().collect(),
            params: Default::default(),
            clbits: vec![0],
        });
        raw.push(Instruction {
            name: "reset".into(),
            qubits: [1].into_iter().collect(),
            params: Default::default(),
            clbits: vec![],
        });
        raw.extend(random_circuit(&mut rng, 2, 1));
        let out = with_known_ends(raw.clone(), &native(), Keep::Counts);
        let names: Vec<&str> = out.iter().map(|i| i.name.as_str()).collect();
        assert_eq!(names.iter().filter(|n| **n == "measure").count(), 1);
        assert_eq!(names.iter().filter(|n| **n == "reset").count(), 1);
        // The block after the measurement and reset: qubit 1 is known, so it
        // is an isometry (2 CXs), and before measurement up to a diagonal
        // too; the first block prepares a state (1 CX).
        assert!(cost(&out).0 < cost(&raw).0);
    }
}
