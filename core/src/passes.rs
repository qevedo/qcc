//! Circuit passes: single-qubit merging, commutative cancellation, two-qubit
//! block resynthesis, and the default pipeline (which also runs
//! `phase_folding`). Matches
//! `qevedo/compiler/passes/{optimize,resynthesize,base}.py`.

use crate::commuting_blocks::{carry_through, gather_blocks_counting};
use crate::gates::{is_known_gate, matrix_1q, matrix_2q, signature};
use crate::hashing::FastMap;
use crate::ir::{Instruction, NON_GATES, cost, identical};
use crate::linalg::{M2, M4, kron};
use crate::lower::{Lowering, SynthesisCache};
use crate::one_qubit::{Basis1q, count_1q, remainder, synthesize_1q};
use crate::pauli_pairs::{insert_pauli_pairs, insert_rotation_pairs};
use crate::permutation::{final_measurements, measured_out, measured_where_they_end};
use crate::phase_folding::phase_folding;
use crate::symmetric_blocks::{shift_through_blocks, shift_through_symmetric_blocks};
use crate::two_qubit::{Objective, cx_count};
use std::collections::HashSet;
use std::f64::consts::TAU;

// -- single-qubit runs ---------------------------------------------------------------

/// `instructions` with each run of single-qubit gates on a qubit replaced by
/// its shortest native equivalent. A run is kept as it is when it is already
/// native and no shorter. Runs on different qubits commute, so each is emitted
/// where its qubit is next used.
pub fn merge_single_qubit_runs(
    instructions: Vec<Instruction>,
    native: &HashSet<String>,
    bases: &[Basis1q],
) -> Vec<Instruction> {
    let mut result = Vec::with_capacity(instructions.len());
    // Open runs by qubit, with the order they were opened in (for the final flush).
    let mut runs: FastMap<usize, (usize, Vec<Instruction>)> = FastMap::default();
    let mut opened = 0usize;
    let flush = |runs: &mut FastMap<usize, (usize, Vec<Instruction>)>,
                 q: usize,
                 result: &mut Vec<Instruction>| {
        if let Some((_, run)) = runs.remove(&q) {
            result.extend(resynthesize_run(run, bases, native));
        }
    };
    for inst in instructions {
        if inst.qubits.len() == 1
            && !NON_GATES.contains(&inst.name.as_str())
            && is_known_gate(&inst.name)
        {
            let entry = runs.entry(inst.qubits[0]).or_insert_with(|| {
                opened += 1;
                (opened, Vec::new())
            });
            entry.1.push(inst);
            continue;
        }
        for &q in &inst.qubits {
            flush(&mut runs, q, &mut result);
        }
        result.push(inst);
    }
    let mut remaining: Vec<(usize, usize)> =
        runs.iter().map(|(&q, (order, _))| (*order, q)).collect();
    remaining.sort();
    for (_, q) in remaining {
        flush(&mut runs, q, &mut result);
    }
    result
}

/// `cost(&merge_single_qubit_runs(instructions, native, bases))`, without
/// building the merged circuit.
fn merged_cost(
    instructions: &[Instruction],
    native: &HashSet<String>,
    bases: &[Basis1q],
) -> (usize, usize) {
    let mut two_qubit = 0;
    let mut total = 0;
    // Open runs by qubit: their unitary (None once a gate has no matrix),
    // length, and whether they are all native.
    let mut runs: FastMap<usize, (Option<M2>, usize, bool)> = FastMap::default();
    let close = |run: (Option<M2>, usize, bool)| -> usize {
        match run {
            (Some(m), len, all_native) if !bases.is_empty() => {
                let count = count_1q(&m, bases);
                if all_native { count.min(len) } else { count }
            }
            (_, len, _) => len,
        }
    };
    for inst in instructions {
        if inst.qubits.len() == 1
            && !NON_GATES.contains(&inst.name.as_str())
            && is_known_gate(&inst.name)
        {
            let run = runs
                .entry(inst.qubits[0])
                .or_insert((Some(M2::IDENTITY), 0, true));
            run.0 = match (run.0, matrix_1q(&inst.name, &inst.params)) {
                (Some(m), Some(g)) => Some(g * m),
                _ => None,
            };
            run.1 += 1;
            run.2 &= native.contains(inst.name.as_str());
            continue;
        }
        for q in &inst.qubits {
            if let Some(run) = runs.remove(q) {
                total += close(run);
            }
        }
        total += 1;
        if inst.qubits.len() > 1 {
            two_qubit += 1;
        }
    }
    total += runs.into_values().map(close).sum::<usize>();
    (two_qubit, total)
}

fn resynthesize_run(
    run: Vec<Instruction>,
    bases: &[Basis1q],
    native: &HashSet<String>,
) -> Vec<Instruction> {
    if bases.is_empty() {
        return run;
    }
    let mut m = M2::IDENTITY;
    for inst in &run {
        match matrix_1q(&inst.name, &inst.params) {
            Some(g) => m = g * m,
            None => return run,
        }
    }
    let ops = synthesize_1q(&m, bases);
    if run.iter().all(|i| native.contains(i.name.as_str())) && ops.len() >= run.len() {
        return run;
    }
    let q = run[0].qubits[0];
    ops.into_iter()
        .map(|op| Instruction::gate(&op.name, [q], op.params))
        .collect()
}

// -- cancellation ----------------------------------------------------------------------

const SELF_INVERSE: [&str; 13] = [
    "x", "y", "z", "h", "id", "cx", "cy", "cz", "ch", "swap", "ecr", "ccx", "cswap",
];
const SYMMETRIC: [&str; 7] = ["cz", "swap", "rxx", "ryy", "rzz", "cp", "cphase"];
const MERGEABLE: [&str; 12] = [
    "rz", "rx", "ry", "p", "u1", "phase", "rzz", "rxx", "ryy", "cp", "cphase", "cu1",
];

fn inverse_of(name: &str) -> Option<&'static str> {
    Some(match name {
        "s" => "sdg",
        "sdg" => "s",
        "t" => "tdg",
        "tdg" => "t",
        "sx" => "sxdg",
        "sxdg" => "sx",
        _ => return None,
    })
}

/// The period of a rotation's angle: a controlled rotation by 2π is a CZ-like phase, not a no-op.
fn rotation_period(name: &str) -> Option<f64> {
    match name {
        "rx" | "ry" | "rz" | "p" | "u1" | "phase" | "rxx" | "ryy" | "rzz" | "rzx" | "cp" => {
            Some(TAU)
        }
        "crx" | "cry" | "crz" => Some(2.0 * TAU),
        _ => None,
    }
}

fn is_inverse_pair(left: &Instruction, right: &Instruction) -> bool {
    let (a, b) = (left.name.as_str(), right.name.as_str());
    if !left.is_gate() || !right.is_gate() {
        return false;
    }
    if left.qubits != right.qubits && !(SYMMETRIC.contains(&a) && a == b) {
        return false;
    }
    if a == b && SELF_INVERSE.contains(&a) {
        return true;
    }
    if inverse_of(a) == Some(b) {
        return true;
    }
    if a == b && left.params.len() == 1 && right.params.len() == 1 {
        if let Some(period) = rotation_period(a) {
            return remainder(left.params[0] + right.params[0], period).abs() < 1e-12;
        }
    }
    false
}

/// How a gate acts on each of its qubits: Z if it commutes with Z there (like a
/// CX control), X if it commutes with X (like a CX target). Two gates commute
/// when every qubit they share has the same letter in both.
fn actions(inst: &Instruction) -> Vec<Option<char>> {
    let n = inst.qubits.len();
    let name = inst.name.as_str();
    let all = |c: char| vec![Some(c); n];
    match name {
        "rz" | "p" | "u1" | "phase" | "z" | "s" | "sdg" | "t" | "tdg" | "id" | "cz" | "cp"
        | "cphase" | "cu1" | "crz" | "rzz" | "ccz" => all('Z'),
        "x" | "sx" | "sxdg" | "rx" | "rxx" => all('X'),
        "cx" | "cnot" | "crx" | "ccx" => {
            let controls = if name == "ccx" { 2 } else { 1 };
            (0..n)
                .map(|i| Some(if i < controls { 'Z' } else { 'X' }))
                .collect()
        }
        "cy" | "ch" | "cry" | "csx" | "cu" | "cu3" | "cswap" => {
            (0..n).map(|i| (i == 0).then_some('Z')).collect()
        }
        _ => vec![None; n],
    }
}

fn commute(a: &Instruction, b: &Instruction) -> bool {
    if !a.is_gate() || !b.is_gate() {
        return !a.qubits.iter().any(|q| b.qubits.contains(q));
    }
    let (actions_a, actions_b) = (actions(a), actions(b));
    for (i, q) in a.qubits.iter().enumerate() {
        if let Some(j) = b.qubits.iter().position(|x| x == q) {
            if actions_a[i].is_none() || actions_a[i] != actions_b[j] {
                return false;
            }
        }
    }
    true
}

enum Combined {
    /// The two gates cancel.
    Cancel,
    /// The two gates are one gate.
    Merged(Instruction),
    NoMerge,
}

/// `left` followed by `right` as one gate.
fn combine(left: &Instruction, right: &Instruction) -> Combined {
    if is_inverse_pair(left, right) {
        return Combined::Cancel;
    }
    let (a, b) = (left.name.as_str(), right.name.as_str());
    if a != b || !MERGEABLE.contains(&a) || left.params.len() != 1 || right.params.len() != 1 {
        return Combined::NoMerge;
    }
    let same_set = left.qubits.len() == right.qubits.len()
        && left.qubits.iter().all(|q| right.qubits.contains(q));
    if left.qubits != right.qubits && !(SYMMETRIC.contains(&a) && same_set) {
        return Combined::NoMerge;
    }
    let angle = left.params[0] + right.params[0];
    let period = rotation_period(a).unwrap_or(TAU);
    if remainder(angle, period).abs() < 1e-12 {
        return Combined::Cancel;
    }
    Combined::Merged(Instruction::gate(&left.name, left.qubits.clone(), [angle]))
}

/// Cancel inverse pairs and merge rotations across gates they commute with:
/// `rz(a) q0; cx q0, q1; rz(b) q0` becomes `rz(a + b) q0; cx q0, q1`.
pub fn commutative_cancellation(instructions: Vec<Instruction>) -> Vec<Instruction> {
    /// How far back along a qubit to look for a partner.
    const WINDOW: usize = 32;
    let mut kept: Vec<Option<Instruction>> = Vec::with_capacity(instructions.len());
    let mut timelines: FastMap<usize, Vec<usize>> = FastMap::default();
    for inst in instructions {
        if let Some(partner) = find_partner(&inst, &kept, &timelines, WINDOW) {
            let previous = kept[partner].as_ref().unwrap();
            match combine(previous, &inst) {
                Combined::Cancel => {
                    for q in previous.qubits.clone() {
                        let line = timelines.get_mut(&q).unwrap();
                        let pos = line.iter().position(|&j| j == partner).unwrap();
                        line.remove(pos);
                    }
                    kept[partner] = None;
                    continue;
                }
                Combined::Merged(merged) => {
                    kept[partner] = Some(merged);
                    continue;
                }
                Combined::NoMerge => {}
            }
        }
        for &q in &inst.qubits {
            timelines.entry(q).or_default().push(kept.len());
        }
        kept.push(Some(inst));
    }
    kept.into_iter().flatten().collect()
}

/// An earlier gate on the same qubits that `inst` can reach by commuting.
fn find_partner(
    inst: &Instruction,
    kept: &[Option<Instruction>],
    timelines: &FastMap<usize, Vec<usize>>,
    window: usize,
) -> Option<usize> {
    if inst.qubits.is_empty() || !inst.is_gate() {
        return None;
    }
    let first = timelines.get(&inst.qubits[0])?;
    for &index in first.iter().rev().take(window) {
        let candidate = kept[index].as_ref().unwrap();
        let same_set = candidate.qubits.len() == inst.qubits.len()
            && candidate.qubits.iter().all(|q| inst.qubits.contains(q));
        if same_set
            && !matches!(combine(candidate, inst), Combined::NoMerge)
            && reachable(inst, index, kept, timelines)
        {
            return Some(index);
        }
        if !commute(candidate, inst) {
            return None;
        }
    }
    None
}

/// Whether every gate after `index` on `inst`'s other qubits commutes with `inst`.
fn reachable(
    inst: &Instruction,
    index: usize,
    kept: &[Option<Instruction>],
    timelines: &FastMap<usize, Vec<usize>>,
) -> bool {
    inst.qubits[1..].iter().all(|q| {
        timelines[q]
            .iter()
            .filter(|&&j| j > index)
            .all(|&j| commute(kept[j].as_ref().unwrap(), inst))
    })
}

// -- two-qubit blocks -------------------------------------------------------------------

#[derive(Clone)]
pub(crate) struct Block {
    pub(crate) pair: [usize; 2],
    pub(crate) instructions: Vec<Instruction>,
}

impl Block {
    /// The block's unitary, with `pair[0]` as the most significant qubit.
    pub(crate) fn matrix(&self) -> Option<M4> {
        pair_matrix(self.pair, &self.instructions)
    }
}

/// The unitary of `instructions`, all on the qubits of `pair`, with
/// `pair[0]` as the most significant qubit; None if one has no matrix.
pub(crate) fn pair_matrix<'a>(
    pair: [usize; 2],
    instructions: impl IntoIterator<Item = &'a Instruction>,
) -> Option<M4> {
    let mut out = M4::IDENTITY;
    for inst in instructions {
        out = pair_gate(pair, inst)? * out;
    }
    Some(out)
}

/// The unitary of one instruction on the qubits of `pair`, as
/// [`pair_matrix`] multiplies it in; None if it has no matrix.
pub(crate) fn pair_gate(pair: [usize; 2], inst: &Instruction) -> Option<M4> {
    Some(if inst.qubits.len() == 1 {
        let g = matrix_1q(&inst.name, &inst.params)?;
        if inst.qubits[0] == pair[0] {
            kron(&g, &M2::IDENTITY)
        } else {
            kron(&M2::IDENTITY, &g)
        }
    } else {
        let g = matrix_2q(&inst.name, &inst.params)?;
        if inst.qubits[0] == pair[0] {
            g
        } else {
            g.swapped()
        }
    })
}

pub(crate) enum Item {
    Inst(Instruction),
    Block(usize),
}

/// Replace each maximal run of gates on one pair of qubits by its cheapest
/// synthesis, when that has fewer two-qubit gates, or as many and fewer
/// gates inside the block ([`block_cost`]). As counting only inside can, in
/// rare circuits, cost more once single-qubit runs merge, the result is
/// compared, merged, with replacing only blocks that are cheaper in all
/// their gates and with the input, and the cheapest is kept.
pub fn resynthesize_two_qubit_blocks(
    instructions: Vec<Instruction>,
    lowering: &mut Lowering,
) -> Vec<Instruction> {
    resynthesize_permuting(instructions, lowering, false).0
}

/// [`resynthesize_two_qubit_blocks`], and with `permute`, also permutation-aware:
/// a block U may be synthesized as SWAP·U followed by a SWAP that is elided
/// by relabelling the qubits after it, when that is cheaper (a CX each way is
/// a SWAP and one CX). Returns the instructions and where each qubit's state
/// ends: on wire `wires[q]`.
pub fn resynthesize_permuting(
    instructions: Vec<Instruction>,
    lowering: &mut Lowering,
    permute: bool,
) -> (Vec<Instruction>, Vec<usize>) {
    let qubits = qubit_count(&instructions);
    let (items, blocks) = collect_blocks(instructions.clone());
    // What each block needs, worked out once for the requests and both measures.
    let plans: Vec<Option<Plan>> = blocks.iter().map(|b| plan(b, permute)).collect();
    // Both measures' syntheses at once, on all cores.
    lowering.prefetch_two_qubit(&synthesis_requests(&plans));
    let inside = resynthesize_blocks(&items, &blocks, &plans, qubits, lowering, Measure::Inside);
    let whole = resynthesize_blocks(&items, &blocks, &plans, qubits, lowering, Measure::Whole);
    let unchanged = (0..qubits).collect();
    let merged = |c: &[Instruction]| merged_cost(c, &lowering.native, &lowering.bases_1q);
    // The first of the cheapest, once merged: never worse than the input.
    [inside, whole, (instructions, unchanged)]
        .into_iter()
        .min_by_key(|(c, _)| merged(c))
        .expect("three candidates")
}

/// A block worth resynthesizing: its unitary, and whether SWAP·U is also
/// worth synthesizing, as it needs fewer CX-like gates than U (otherwise the
/// relabelling saves nothing, and synthesizing every generic block twice
/// would double the time).
struct Plan {
    matrix: M4,
    swapped: Option<M4>,
}

/// The block's [`Plan`], or None if a synthesis could not beat it (see
/// [`worth_resynthesizing`]) or one of its gates has no matrix.
fn plan(block: &Block, permute: bool) -> Option<Plan> {
    if !worth_resynthesizing(block) {
        return None;
    }
    let matrix = block.matrix()?;
    let swap = matrix_2q("swap", &[]).expect("a standard gate");
    let swapped =
        (permute && cx_count(&(swap * matrix)) < cx_count(&matrix)).then(|| swap * matrix);
    Some(Plan { matrix, swapped })
}

/// One more than the highest qubit index of `instructions`.
pub(crate) fn qubit_count(instructions: &[Instruction]) -> usize {
    instructions
        .iter()
        .flat_map(|i| i.qubits.iter().map(|&q| q + 1))
        .max()
        .unwrap_or(0)
}

/// How [`resynthesize_blocks`] compares a block with its synthesis.
#[derive(Clone, Copy)]
enum Measure {
    /// By [`block_cost`]: two-qubit gates, then gates inside the block.
    Inside,
    /// By [`cost`]: two-qubit gates, then all gates.
    Whole,
}

/// The circuit as instructions and maximal blocks of gates on one pair of
/// qubits (with the single-qubit gates before them), in order.
pub(crate) fn collect_blocks(instructions: Vec<Instruction>) -> (Vec<Item>, Vec<Block>) {
    // A block stands where its first gate was: gates that come later on other
    // qubits commute with the rest of the block.
    let mut result: Vec<Item> = Vec::new();
    let mut blocks: Vec<Block> = Vec::new();
    let mut open: FastMap<usize, usize> = FastMap::default();
    // Single-qubit gates on qubits in no block yet, with the order they started
    // in; a block that starts on the qubit absorbs them.
    let mut pending: FastMap<usize, (usize, Vec<Instruction>)> = FastMap::default();
    let mut started = 0usize;

    fn close(
        q: usize,
        open: &mut FastMap<usize, usize>,
        blocks: &[Block],
        pending: &mut FastMap<usize, (usize, Vec<Instruction>)>,
        result: &mut Vec<Item>,
    ) {
        if let Some(b) = open.remove(&q) {
            for p in blocks[b].pair {
                open.remove(&p);
            }
        }
        if let Some((_, run)) = pending.remove(&q) {
            result.extend(run.into_iter().map(Item::Inst));
        }
    }

    for inst in instructions {
        let gate = inst.is_gate() && is_known_gate(&inst.name);
        if gate && inst.qubits.len() == 1 {
            let q = inst.qubits[0];
            match open.get(&q) {
                Some(&b) => blocks[b].instructions.push(inst),
                None => {
                    pending
                        .entry(q)
                        .or_insert_with(|| {
                            started += 1;
                            (started, Vec::new())
                        })
                        .1
                        .push(inst);
                }
            }
            continue;
        }
        if gate && inst.qubits.len() == 2 {
            let (a, b) = (inst.qubits[0], inst.qubits[1]);
            if let (Some(&x), Some(&y)) = (open.get(&a), open.get(&b)) {
                if x == y {
                    blocks[x].instructions.push(inst);
                    continue;
                }
            }
            close(a, &mut open, &blocks, &mut pending, &mut result);
            close(b, &mut open, &blocks, &mut pending, &mut result);
            let mut body: Vec<Instruction> = Vec::new();
            for q in [a, b] {
                if let Some((_, run)) = pending.remove(&q) {
                    body.extend(run);
                }
            }
            body.push(inst);
            blocks.push(Block {
                pair: [a, b],
                instructions: body,
            });
            open.insert(a, blocks.len() - 1);
            open.insert(b, blocks.len() - 1);
            result.push(Item::Block(blocks.len() - 1));
            continue;
        }
        for q in inst.qubits.clone() {
            close(q, &mut open, &blocks, &mut pending, &mut result);
        }
        result.push(Item::Inst(inst));
    }
    let mut remaining: Vec<(usize, usize)> =
        pending.iter().map(|(&q, (order, _))| (*order, q)).collect();
    remaining.sort();
    for (_, q) in remaining {
        if let Some((_, run)) = pending.remove(&q) {
            result.extend(run.into_iter().map(Item::Inst));
        }
    }
    (result, blocks)
}

/// Each block replaced by the cheapest of it and its syntheses, by `measure`.
fn resynthesize_blocks(
    items: &[Item],
    blocks: &[Block],
    plans: &[Option<Plan>],
    qubits: usize,
    lowering: &mut Lowering,
    measure: Measure,
) -> (Vec<Instruction>, Vec<usize>) {
    // A block synthesized with its SWAP elided moves its qubits' states to
    // each other's wires, and everything after is relabelled to follow them.
    let mut wires: Vec<usize> = (0..qubits).collect();
    let mut out = Vec::new();
    for item in items {
        match item {
            Item::Inst(inst) => out.push(inst.relabel(&wires)),
            &Item::Block(b) => {
                let block = &blocks[b];
                let [p, q] = block.pair;
                let (synthesized, swapped) =
                    best_for_block(block, plans[b].as_ref(), lowering, measure);
                let synthesized = synthesized.as_deref().unwrap_or(&block.instructions);
                out.extend(synthesized.iter().map(|i| i.relabel(&wires)));
                if swapped {
                    wires.swap(p, q);
                }
            }
        }
    }
    (out, wires)
}

/// The unitaries [`resynthesize_blocks`] will synthesize, under both
/// measures' objectives.
fn synthesis_requests(plans: &[Option<Plan>]) -> Vec<(M4, Objective)> {
    let mut requests = Vec::new();
    for plan in plans.iter().flatten() {
        for objective in [Objective::InCircuit, Objective::Alone] {
            requests.push((plan.matrix, objective));
            if let Some(swapped) = plan.swapped {
                requests.push((swapped, objective));
            }
        }
    }
    requests
}

/// Whether a synthesis could beat the block: not with fewer than two
/// two-qubit gates and three gates in all.
fn worth_resynthesizing(block: &Block) -> bool {
    let two_qubit_gates = block
        .instructions
        .iter()
        .filter(|i| i.qubits.len() == 2)
        .count();
    two_qubit_gates >= 2 || block.instructions.len() > 3
}

/// The cheapest of the block, its synthesis and, if its plan says so, the
/// synthesis of SWAP·U; and whether that last one, whose SWAP the caller
/// elides, was chosen. None stands for the block itself, left uncopied.
fn best_for_block(
    block: &Block,
    plan: Option<&Plan>,
    lowering: &mut Lowering,
    measure: Measure,
) -> (Option<Vec<Instruction>>, bool) {
    let Some(plan) = plan else {
        return (None, false);
    };
    let better = |candidate: &[Instruction], original: &[Instruction]| match measure {
        Measure::Inside => block_cost(candidate) < block_cost(original),
        Measure::Whole => cost(candidate) < cost(original),
    };
    // Inside counts the gates between the block's first and last two-qubit
    // gates first, and so should the synthesis.
    let objective = match measure {
        Measure::Inside => Objective::InCircuit,
        Measure::Whole => Objective::Alone,
    };
    let mut best = match lowering.two_qubit(&plan.matrix, block.pair, objective) {
        Ok(candidate) if better(&candidate, &block.instructions) => Some(candidate),
        _ => None,
    };
    let mut swapped = false;
    if let Some(m) = &plan.swapped {
        if let Ok(candidate) = lowering.two_qubit(m, block.pair, objective) {
            if better(&candidate, best.as_deref().unwrap_or(&block.instructions)) {
                (best, swapped) = (Some(candidate), true);
            }
        }
    }
    (best, swapped)
}

/// What a block costs once its outer single-qubit gates have merged with
/// their neighbours' (as the next single-qubit merge does): its two-qubit
/// gates, then the single-qubit gates between its first and last two-qubit
/// gate, then all its gates. Counting the outer gates in full would refuse a
/// synthesis that saves many gates inside the block for a few more outside.
fn block_cost(instructions: &[Instruction]) -> (usize, usize, usize) {
    let two_qubit: Vec<usize> = (0..instructions.len())
        .filter(|&i| instructions[i].qubits.len() == 2)
        .collect();
    let inside = match (two_qubit.first(), two_qubit.last()) {
        (Some(&first), Some(&last)) => instructions[first..last]
            .iter()
            .filter(|i| i.qubits.len() == 1)
            .count(),
        _ => 0,
    };
    (two_qubit.len(), inside, instructions.len())
}

// -- pipeline ---------------------------------------------------------------------------

/// Run named passes in order: "decompose", "merge_1q", "commutative_cancellation"
/// and "resynthesize_2q", sharing one lowering (and its caches).
pub fn run_passes(
    instructions: Vec<Instruction>,
    native: impl IntoIterator<Item = String>,
    passes: &[&str],
) -> Result<Vec<Instruction>, String> {
    let mut lowering = Lowering::new(native);
    let mut current = instructions;
    for pass in passes {
        current = match *pass {
            "decompose" => {
                let mut out = Vec::with_capacity(current.len());
                for inst in &current {
                    out.extend(lowering.lower(inst)?);
                }
                out
            }
            "merge_1q" => merge_single_qubit_runs(current, &lowering.native, &lowering.bases_1q),
            "commutative_cancellation" => commutative_cancellation(current),
            "resynthesize_2q" => resynthesize_two_qubit_blocks(current, &mut lowering),
            "phase_folding" => phase_folding(current),
            "merge_rotations" => crate::pauli_network::merge_rotations(current),
            "pauli_network" => match crate::pauli_network::synthesize(&current, false) {
                Some((out, _)) => out,
                None => current,
            },
            "pauli_network_permuting" => match crate::pauli_network::synthesize(&current, true) {
                Some((out, _)) => out,
                None => current,
            },
            "symmetric_blocks" => shift_through_symmetric_blocks(current, &lowering.bases_1q),
            other => return Err(format!("unknown pass '{other}'")),
        };
    }
    Ok(current)
}

/// The default pipeline: lower to native gates; phase folding, merging
/// single-qubit runs, commutative cancellation and block resynthesis; the
/// same without resynthesis; moving gates through symmetric blocks; and a
/// final merge.
///
/// Every two-qubit gate of the result acts on two qubits that some gate of
/// the input acts on together, so that an input already routed for a device
/// stays routed: this is what the Qiskit plugin needs. The result is then
/// optimized again while that makes it cheaper ([`settled`]). The whole is
/// also done with aligned three-CX syntheses, and kept if cheaper
/// ([`beside_aligned`]). For CZ-like devices the result is optimized once
/// more from its gates in another order ([`read_again_late`]).
///
/// A circuit with final measurements is compiled without them, and they are
/// put back where they were ([`final_measurements`]).
pub fn compile(
    instructions: Vec<Instruction>,
    native: impl IntoIterator<Item = String>,
) -> Result<Vec<Instruction>, String> {
    let native: Vec<String> = native.into_iter().collect();
    if let Some((body, measurements)) = final_measurements(&instructions) {
        let mut out = compile_whole(body, &native)?;
        out.extend(measurements);
        return Ok(out);
    }
    compile_whole(instructions, &native)
}

/// [`compile`] of the whole circuit, measurements and all.
fn compile_whole(
    instructions: Vec<Instruction>,
    native: &[String],
) -> Result<Vec<Instruction>, String> {
    let native = native.to_vec();
    let with = |cache: &SynthesisCache| {
        let out = on_the_same_pairs(&instructions, &native, cache)?;
        if !settles(&native) {
            return Ok(out);
        }
        settled(out, |out| on_the_same_pairs(out, &native, cache))
    };
    let cache = SynthesisCache::new();
    let out = beside_aligned(&native, &cache, with, |out| cost(out))?;
    read_again_late(out, &native, &cache, |late, cache| {
        on_the_same_pairs(late, &native, cache)
    })
}

/// Whether a compilation for `native` is also tried with aligned syntheses
/// ([`beside_aligned`]): when its two-qubit gates are CX-like, whose
/// three-gate syntheses can run their gates either way round.
pub(crate) fn aligns(native: &[String]) -> bool {
    native
        .iter()
        .any(|g| ["cx", "cz", "cy", "ch", "ecr"].contains(&g.as_str()))
}

/// `compile(cache)` with the usual syntheses, then, if [`aligns`] allows and
/// the usual compilation synthesized a unitary with three two-qubit gates
/// (else the aligned one would be the same), with an aligned cache sharing
/// `cache`'s CX counts ([`SynthesisCache::aligned_beside`]): the aligned
/// result is kept when it needs no
/// more two-qubit gates and no more gates in all (by `cost_of`), and
/// differs; the usual one otherwise, so no circuit gets costlier.
///
/// The two run one after the other: each compilation already keeps the
/// cores busy with its own candidates.
pub(crate) fn beside_aligned<T: PartialEq>(
    native: &[String],
    cache: &SynthesisCache,
    compile: impl Fn(&SynthesisCache) -> Result<T, String>,
    cost_of: impl Fn(&T) -> (usize, usize),
) -> Result<T, String> {
    let usual = compile(cache)?;
    if !aligns(native) || !cache.made_three_gate_syntheses() {
        return Ok(usual);
    }
    match compile(&cache.aligned_beside()) {
        Ok(aligned) if cheaper(cost_of(&aligned), cost_of(&usual)) => Ok(aligned),
        _ => Ok(usual),
    }
}

/// Whether results for `native` are settled ([`settled`]): only where
/// [`until_fixed_point`] runs no rounds, for CX itself. For CZ-like gates
/// the rounds have already run the pipeline until it stopped shrinking, and
/// settling found little more (on the chip, 4 gates of the 8-qubit
/// Hamiltonian over the 16 benchmark rows) for 1.12× the time.
pub(crate) fn settles(native: &[String]) -> bool {
    through_cx(native).is_none()
}

/// How many times at most [`settled`] optimizes a result again. On the
/// benchmarks the second time never found anything the first had not.
const MAX_SETTLING: usize = 4;

/// `out`, a final result, optimized again by `again` while that makes it
/// strictly cheaper (two-qubit gates first), at most [`MAX_SETTLING`] times:
/// never costlier than `out`.
///
/// The pipeline is not a fixed point of itself. Its last passes (moving
/// single-qubit gates through CX-like gates, carrying gates between blocks,
/// Pauli and rotation pairs) leave runs and blocks in places the passes
/// before them did not see, and a second run finds more: inside Qiskit (the
/// plugin, which runs [`compile`] on Qiskit's routed circuit), 16-qubit
/// Quantum Volume on the heavy-hex chip with CX went from 3203 gates to 3164,
/// below Qiskit's own optimization (3182), and the Heisenberg chain from 625
/// to 613; on the chip with QCC alone, the 16-qubit Hamiltonian from 1959
/// to 1953. Over the 34 held-out chip compilations with CX it removed 5
/// CXs and 43 gates in all (19 got cheaper), and none got costlier. For CX the rounds
/// of [`until_fixed_point`] never ran (a second run never removed a CX
/// all-to-all, where it saves about one gate in 2700: not worth a third
/// more time there, so all-to-all results are not settled). Only results
/// for CX are settled ([`settles`]).
///
/// It costs one or two more runs of the pipeline, on one circuit: on a
/// chip only the cheapest candidate is settled, not each of them.
pub(crate) fn settled(
    mut out: Vec<Instruction>,
    mut again: impl FnMut(&[Instruction]) -> Result<Vec<Instruction>, String>,
) -> Result<Vec<Instruction>, String> {
    for _ in 0..MAX_SETTLING {
        let next = again(&out)?;
        if cost(&next) >= cost(&out) {
            break;
        }
        out = next;
    }
    Ok(out)
}

/// `out`, a final result for `native`, optimized once more by `again` from
/// its gates in another order ([`as_late_as_possible`]) and with aligned
/// three-CX syntheses (an aligned cache sharing the CX counts of `cache`,
/// the compilation's own: [`SynthesisCache::aligned_beside`]), and kept if cheaper
/// (no costlier in either count, cheaper in one); `out` otherwise, so no
/// circuit gets costlier. Only for CZ-like devices other than CX, whose
/// results the rounds of [`until_fixed_point`] have left at a fixed point
/// of the pipeline.
///
/// That fixed point depends on the order the gates are read in and on the
/// syntheses' form, not only on the circuit: each round reads the circuit
/// through CX, and where a CZ's H lands, which runs merge and which blocks
/// gather follow the order of the gates. On the heavy-hex chip with CZ, the
/// 16-qubit QFT, at 1421 gates after its rounds, went to 1351 optimized
/// again with aligned syntheses in its own order and to 1340 with its gates
/// as late as possible (1366 as early as possible, 1421 with the usual
/// syntheses in either order). Over the chip's 16 benchmark rows with CZ
/// it took 103 gates (17697 → 17594), over the 34 held-out ones 147 gates
/// and 7 CZs; in Qiskit (the plugin) 33 gates and 3 CZs. Rereading the
/// result in its own order, or once more after a first rereading, found
/// less: each reading reaches another fixed point, and the first one kept
/// decides which.
///
/// With CX the results are settled ([`settled`]) instead, where the late
/// order found 5 gates on one chip row (the 8-qubit QAOA) for about a
/// tenth more time; all to all, 1 gate in 30751 with CZ. Neither reads
/// again.
pub(crate) fn read_again_late(
    out: Vec<Instruction>,
    native: &[String],
    cache: &SynthesisCache,
    again: impl FnOnce(&[Instruction], &SynthesisCache) -> Result<Vec<Instruction>, String>,
) -> Result<Vec<Instruction>, String> {
    if settles(native) || !aligns(native) {
        return Ok(out);
    }
    let late = again(&as_late_as_possible(&out), &cache.aligned_beside())?;
    Ok(if cheaper(cost(&late), cost(&out)) {
        late
    } else {
        out
    })
}

/// `instructions` in another topological order: each as late as the
/// instructions after it on its qubits and classical bits allow, layer by
/// layer from the end, in their own order within a layer. Instructions on
/// disjoint wires may swap; those sharing a wire keep their order, so the
/// circuit is the same.
pub(crate) fn as_late_as_possible(instructions: &[Instruction]) -> Vec<Instruction> {
    // Classical bit c is wire `qubits + c`.
    let qubits = instructions
        .iter()
        .flat_map(|i| i.qubits.iter().map(|&q| q + 1))
        .max()
        .unwrap_or(0);
    fn wires(inst: &Instruction, qubits: usize) -> impl Iterator<Item = usize> + '_ {
        let clbits = inst.clbits.iter().map(move |&c| qubits + c);
        inst.qubits.iter().copied().chain(clbits)
    }
    // Layers counted from the end: 0 for the last instruction on each of
    // its wires, one more than the latest layer after it otherwise.
    let mut after: Vec<usize> = Vec::new();
    let mut layer = vec![0; instructions.len()];
    for (k, inst) in instructions.iter().enumerate().rev() {
        let l = wires(inst, qubits)
            .map(|w| after.get(w).copied().unwrap_or(0))
            .max()
            .unwrap_or(0);
        for w in wires(inst, qubits) {
            if after.len() <= w {
                after.resize(w + 1, 0);
            }
            after[w] = l + 1;
        }
        layer[k] = l;
    }
    let mut order: Vec<usize> = (0..instructions.len()).collect();
    order.sort_by_key(|&k| (std::cmp::Reverse(layer[k]), k));
    order.into_iter().map(|k| instructions[k].clone()).collect()
}

/// [`compile`] on borrowed instructions, as device compilation runs it on the
/// physical qubits once routed.
pub(crate) fn on_the_same_pairs(
    instructions: &[Instruction],
    native: &[String],
    cache: &SynthesisCache,
) -> Result<Vec<Instruction>, String> {
    let (out, _) = best_pipeline(
        instructions,
        native,
        Relabel::Never,
        false,
        Last::first(native),
        cache,
    )?;
    until_fixed_point(out, native, cache)
}

/// How many times at most [`until_fixed_point`] runs the pipeline again.
/// On the 16-qubit Hamiltonian, on the heavy-hex chip with CZ, the eighth
/// round still removed CZs; each round costs about as much as the first.
const MAX_ROUNDS: usize = 8;

/// For a device whose two-qubit gate is CX-like but not CX, the pipeline run
/// again on its own result, without relabelling or new pairs, while that
/// needs fewer gates (two-qubit gates first), at most [`MAX_ROUNDS`] times.
///
/// For CX the pipeline is nearly a fixed point already: a second run never
/// removed a two-qubit gate on the benchmarks. For CZ it is not. The
/// circuit is read through CX (each CZ as H·CX·H, the H on its second
/// qubit) so that phase folding sees parities, and is then translated back,
/// and every translation leaves its single-qubit gates in other places, so
/// the next reading sees parities and blocks the last one did not. On the
/// heavy-hex chip the 16-qubit Hamiltonian went from 1379 CZs and 5372 gates
/// to 1292 and 4572 this way. Qiskit's optimization stage likewise repeats
/// its passes until the circuit stops shrinking. Every round is the default
/// pipeline, and a round is kept only when it is strictly cheaper, so the
/// result is never worse than one run.
fn until_fixed_point(
    mut out: Vec<Instruction>,
    native: &[String],
    cache: &SynthesisCache,
) -> Result<Vec<Instruction>, String> {
    let bases = crate::one_qubit::bases_for(&native.iter().cloned().collect());
    if through_cx(native).is_none() {
        return Ok(with_rotation_pairs(out, &bases));
    }
    for last in [Last::Yes, Last::Carrying] {
        // A carrying round costs as much as any other, and finds nothing
        // new where no gate of the result can be carried.
        if last == Last::Carrying && carry_through(out.clone(), false, &bases) == out {
            break;
        }
        for _ in 0..MAX_ROUNDS {
            let (next, _) = best_pipeline(&out, native, Relabel::Never, false, last, cache)?;
            if cost(&next) >= cost(&out) {
                break;
            }
            out = next;
        }
    }
    // Pauli pairs (`pauli_pairs.rs`) last, on the rounds' result. Inside the
    // rounds they changed which fixed point the rounds reached: on the chip
    // the 16-qubit Hamiltonian ended at 1226 CZs and 4229 gates instead of
    // 1231 and 4208, the 8-qubit QAOA all-to-all at 223 gates instead of
    // 213. Once at the end they cannot make anything costlier.
    Ok(with_rotation_pairs(insert_pauli_pairs(out, &bases), &bases))
}

/// `out` with rotation pairs (`insert_rotation_pairs`), once, on a result
/// no pipeline will see again. Inside the pipeline only Pauli pairs run:
/// with rotations the circuits gathering and carrying are judged on
/// changed, and the keep rules fell back to costlier ones (the adder
/// all-to-all lost its gathered CXs, 181 back to 196 at 32 qubits; the
/// 16-qubit Hamiltonian on the chip with CX went from 1321 to 1336 CXs).
/// Here every choice is made as without them, so the two-qubit gates stay
/// as they were and no circuit gets more gates; kept only if no costlier,
/// in case a count read off angles and a synthesis ever disagreed.
fn with_rotation_pairs(out: Vec<Instruction>, bases: &[Basis1q]) -> Vec<Instruction> {
    let paired = insert_rotation_pairs(out.clone(), bases);
    if cost(&paired) <= cost(&out) {
        paired
    } else {
        out
    }
}

/// What becomes of a pipeline's result.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Last {
    /// It will be optimized again: routed first, or translated from CX.
    No,
    /// It is the result: single-qubit gates may be shifted through CX-like
    /// gates (`symmetric_blocks.rs`).
    Yes,
    /// As `Yes`, and gates of a block may be carried to the next block on
    /// its pair (`carry_through` in `commuting_blocks.rs`).
    Carrying,
}

impl Last {
    /// For the first pipeline whose result is final: carrying, unless
    /// [`until_fixed_point`] will run rounds, which carry only once they
    /// stop finding anything without.
    pub(crate) fn first(native: &[String]) -> Last {
        if through_cx(native).is_some() {
            Last::Yes
        } else {
            Last::Carrying
        }
    }
}

/// Whether the pipeline may leave qubits' states on other wires at the end.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Relabel {
    /// No: the output implements the input's unitary.
    Never,
    /// Only when that cannot be seen: every moved state is measured last.
    IfMeasured,
    /// Yes; the caller is told where each state ends.
    Always,
}

/// [`compile`], with permutation-aware block resynthesis when `relabel`
/// allows it. Returns the instructions and where each qubit's state ends: on
/// wire `wires[q]`.
///
/// For a device whose two-qubit gate is CX-like but not CX (CZ, ECR, …), the
/// circuit is also compiled for CX first and then for the device, and the
/// cheaper result kept: phase folding sees parities through CNOTs, but not
/// through the single-qubit gates that turn a CZ into one. The result is
/// then optimized again until it stops shrinking ([`until_fixed_point`]);
/// those rounds move no state to another wire. For devices other than CX,
/// the whole is also done with aligned syntheses ([`beside_aligned`]).
///
/// A circuit with final measurements is compiled without them, and they are
/// put back on the wires where their qubits' states end
/// ([`final_measurements`]): with `IfMeasured`, the states may then move
/// freely if every one that moves is measured; else the body is compiled in
/// place, next to the whole circuit as before, and the cheaper kept.
pub fn compile_relabelling(
    instructions: Vec<Instruction>,
    native: impl IntoIterator<Item = String>,
    relabel: Relabel,
) -> Result<(Vec<Instruction>, Vec<usize>), String> {
    let native: Vec<String> = native.into_iter().collect();
    let Some((body, measurements)) = final_measurements(&instructions) else {
        return compile_relabelling_whole(instructions, &native, relabel);
    };
    let apart = |relabel: Relabel| {
        let (out, wires) = compile_relabelling_whole(body.clone(), &native, relabel)?;
        Ok::<_, String>(measured_where_they_end(out, wires, &measurements))
    };
    match relabel {
        Relabel::Never | Relabel::Always => apart(relabel),
        Relabel::IfMeasured => {
            let free = apart(Relabel::Always)?;
            if measured_out(&free.0, &free.1) {
                return Ok(free);
            }
            // A state that is not measured moved: the measured ones alone
            // may not, as the whole circuit's compilation allows.
            let in_place = apart(Relabel::Never)?;
            let whole = compile_relabelling_whole(instructions, &native, relabel)?;
            Ok(if cost(&whole.0) < cost(&in_place.0) {
                whole
            } else {
                in_place
            })
        }
    }
}

/// [`compile_relabelling`] of the whole circuit, measurements and all: the
/// compilation before measurements were split off. With `keep="counts"`
/// the Python pipeline also tries it, as the rewrite of the measured ends
/// sometimes finds more from it (see `NativePipeline`).
pub fn compile_relabelling_whole(
    instructions: Vec<Instruction>,
    native: &[String],
    relabel: Relabel,
) -> Result<(Vec<Instruction>, Vec<usize>), String> {
    let native = native.to_vec();
    let with = |cache: &SynthesisCache| {
        let (out, wires) = best_pipeline(
            &instructions,
            &native,
            relabel,
            true,
            Last::first(&native),
            cache,
        )?;
        Ok((until_fixed_point(out, &native, cache)?, wires))
    };
    // All-to-all with CX, aligned syntheses changed no result of the
    // benchmark, the small circuits or the held-out ones, for 1.18× the
    // time; with CZ the Heisenberg chains lost 9 and 58 gates.
    if settles(&native) {
        return with(&SynthesisCache::new());
    }
    beside_aligned(&native, &SynthesisCache::new(), with, |(out, _)| cost(out))
}

/// The cheapest of [`pipeline`], for CX-like devices [`pipeline`] through
/// CX, and with `new_pairs` (two-qubit gates may act on pairs of qubits the
/// input does not use) the Pauli network, among those `relabel` allows.
/// `last` says the result will not be optimized again (routed, then
/// optimized on the chip's qubits, for one), so its single-qubit gates may
/// be shifted through CX-like gates (`symmetric_blocks.rs`).
pub(crate) fn best_pipeline(
    instructions: &[Instruction],
    native: &[String],
    relabel: Relabel,
    new_pairs: bool,
    last: Last,
    cache: &SynthesisCache,
) -> Result<(Vec<Instruction>, Vec<usize>), String> {
    let permute = relabel != Relabel::Never;
    let lowered = new_pairs
        .then(|| lowered_for_network(instructions, native))
        .flatten();
    let (candidates, networks) =
        beside_network(instructions, native, lowered, permute, last, cache);
    let mut candidates = candidates?;
    candidates.extend(paying_network(networks, &candidates));
    if new_pairs {
        let windowed = windowed_networks(instructions, native, permute, last, cache);
        candidates.extend(paying_network(windowed, &candidates));
    }
    let allowed = |(out, wires): &(Vec<Instruction>, Vec<usize>)| {
        let moved = wires.iter().enumerate().any(|(q, &w)| q != w);
        !moved || relabel == Relabel::Always || measured_out(out, wires)
    };
    // A candidate that moved qubits it may not move is out; but if it was
    // cheaper than every one that stays, the same search without moving
    // qubits may be cheaper too (a coupled-cluster ansatz of 320 rotations
    // on 8 qubits, not measured: 2082 CXs compiled directly, 437 as a
    // network that leaves its qubits permuted, 452 as one that does not).
    let cheapest_refused = candidates
        .iter()
        .filter(|candidate| !allowed(candidate))
        .map(|(out, _)| cost(out))
        .min();
    // The first of the cheapest: the direct compilation on ties.
    let best = candidates
        .into_iter()
        .filter(allowed)
        .min_by_key(|(out, _)| cost(out));
    let in_place = || best_pipeline(instructions, native, Relabel::Never, new_pairs, last, cache);
    match (best, cheapest_refused) {
        (Some(best), Some(refused)) if refused < cost(&best.0) => {
            let again = in_place()?;
            Ok(if cost(&again.0) < cost(&best.0) {
                again
            } else {
                best
            })
        }
        (Some(best), _) => Ok(best),
        (None, _) => in_place(),
    }
}

/// A circuit of Pauli exponentials with more rotations than a network of
/// the whole is tried on ([`of_exponentials`] and not [`dense_in_cx`]), cut
/// into windows of a few dozen two-qubit gates
/// ([`windows`](crate::device::windows)), each window synthesized again as
/// a Pauli network where that needs fewer CXs than the window has, and the
/// whole then through the [`pipeline`]: one candidate for each of the
/// chip's window widths that changed a window, in their order.
///
/// Such circuits were compiled directly, all to all, and only there: a
/// coupled-cluster ansatz of 1872 rotations on 12 qubits (double and single
/// excitations under the Jordan-Wigner mapping) kept 15708 CXs, while the
/// same circuit compiled for a line of 12 qubits, where the windows of
/// `windowed_on_chip` run, needed 10054. With these windows it needs 7137.
/// A window holds a few excitations, which share most of their CXs.
///
/// Not below the limit: there the whole circuit's network is tried, and on
/// the benchmark's Hamiltonians (64 to 128 rotations) the windows won
/// nothing and cost 1.6 to 1.9 times the compile time; on the 320 rotations
/// of the same ansatz on 8 qubits the whole network needs 449 CXs and the
/// best windows 771.
///
/// [`of_exponentials`]: crate::pauli_network::of_exponentials
/// [`dense_in_cx`]: crate::pauli_network::dense_in_cx
fn windowed_networks(
    instructions: &[Instruction],
    native: &[String],
    permute: bool,
    last: Last,
    cache: &SynthesisCache,
) -> Vec<Candidate> {
    let lowered = lowered_to_cx(instructions, native).filter(|l| {
        crate::pauli_network::of_exponentials(l) && !crate::pauli_network::dense_in_cx(l)
    });
    let Some(lowered) = lowered else {
        return Vec::new();
    };
    let widths = crate::device::WINDOW_WIDTHS;
    crate::parallel::map_ordered(widths.len(), |w| {
        let mut out = Vec::with_capacity(lowered.len());
        let mut changed = false;
        for window in crate::device::windows(&lowered, widths[w]) {
            match crate::pauli_network::synthesize(window, false) {
                Some((network, _)) if cost(&network).0 < cost(window).0 => {
                    out.extend(network);
                    changed = true;
                }
                _ => out.extend_from_slice(window),
            }
        }
        if !changed {
            return None;
        }
        pipeline(&out, native, permute, last, cache).ok()
    })
    .into_iter()
    .flatten()
    .collect()
}

/// For [`compile_for_device`](crate::device::compile_for_device), which
/// routes both: the cheapest of [`best_pipeline`] without new pairs, and the
/// Pauli network when [`best_pipeline`] with new pairs would choose it
/// instead. Each is what those two calls return, with relabelling always
/// allowed, but the direct candidates are compiled once, beside the network,
/// instead of once for each call.
pub(crate) fn with_and_without_network(
    instructions: &[Instruction],
    native: &[String],
    last: Last,
    cache: &SynthesisCache,
) -> Result<Vec<Candidate>, String> {
    let lowered = lowered_for_network(instructions, native);
    let (candidates, networks) = beside_network(instructions, native, lowered, true, last, cache);
    let candidates = candidates?;
    let network = paying_network(networks, &candidates);
    let best = candidates
        .into_iter()
        .min_by_key(|(out, _)| cost(out))
        .expect("the direct compilation");
    // Chosen with new pairs only if strictly cheaper: the direct ones win ties.
    let network = network.filter(|(out, _)| cost(out) < cost(&best.0) && *out != best.0);
    Ok(std::iter::once(best).chain(network).collect())
}

/// Below this many instructions, candidates are compiled one after the
/// other: a thread costs a few tenths of a millisecond, as much as the
/// whole compilation of an 8-qubit GHZ circuit for CZ.
const SIDE_BY_SIDE_MIN: usize = 64;

/// A compiled circuit, and where each qubit's state ends.
pub(crate) type Candidate = (Vec<Instruction>, Vec<usize>);

/// The [`direct_candidates`], and the Pauli network if the circuit was
/// lowered for one (`lowered`). The network is synthesized from the input
/// alone, so it is worked out beside the other candidates, and judged
/// against them after.
fn beside_network(
    instructions: &[Instruction],
    native: &[String],
    lowered: Option<Vec<Instruction>>,
    permute: bool,
    last: Last,
    cache: &SynthesisCache,
) -> (Result<Vec<Candidate>, String>, Vec<Candidate>) {
    match lowered {
        Some(lowered) => crate::parallel::join_if(
            instructions.len() >= SIDE_BY_SIDE_MIN,
            || direct_candidates(instructions, native, permute, last, cache),
            || through_pauli_network(&lowered, native, permute, last, cache),
        ),
        None => (
            direct_candidates(instructions, native, permute, last, cache),
            Vec::new(),
        ),
    }
}

/// The [`pipeline`], and for CX-like devices the [`pipeline`] through CX,
/// in that order. The two read only the input, so they run side by side;
/// most of the time of the rounds of [`until_fixed_point`] is these two.
fn direct_candidates(
    instructions: &[Instruction],
    native: &[String],
    permute: bool,
    last: Last,
    cache: &SynthesisCache,
) -> Result<Vec<Candidate>, String> {
    let Some(via) = through_cx(native) else {
        return Ok(vec![pipeline(instructions, native, permute, last, cache)?]);
    };
    let (direct, through) = crate::parallel::join_if(
        instructions.len() >= SIDE_BY_SIDE_MIN,
        || pipeline(instructions, native, permute, last, cache),
        || {
            let (middle, first) = pipeline(instructions, &via, permute, Last::No, cache).ok()?;
            Some(
                pipeline(&middle, native, permute, last, cache).map(|(out, second)| {
                    let wires = first
                        .iter()
                        .map(|&w| second.get(w).copied().unwrap_or(w))
                        .collect();
                    (out, wires)
                }),
            )
        },
    );
    let mut candidates = vec![direct?];
    if let Some(through) = through {
        candidates.push(through?);
    }
    Ok(candidates)
}

/// Whether a Pauli network is worth keeping among `candidates`: it can
/// trade single-qubit gates for CXs, and on the 32-qubit Hamiltonian its
/// trials with the usual local penalty would: 663 CXs and 1581 gates in
/// all, against 740 and 1555. Whether that pays depends on the device's
/// error rates, which the pipeline does not know, so a network is kept
/// only when it needs no more of either than the best of them.
fn network_pays((out, _): &Candidate, candidates: &[Candidate]) -> bool {
    let (two, all) = cost(out);
    let best = candidates.iter().map(|(out, _)| cost(out)).min();
    best.is_none_or(|(b_two, b_all)| two <= b_two && all <= b_all)
}

/// The first of the cheapest of `networks` that pay ([`network_pays`]).
/// The trials are judged against the direct compilation one by one, not
/// by their own cheapest: on the 32-qubit Hamiltonian the trial with the
/// fewest CXs needs more gates in all than the direct compilation, and a
/// trial with a few more CXs and fewer gates is the one that pays.
fn paying_network(networks: Vec<Candidate>, candidates: &[Candidate]) -> Option<Candidate> {
    networks
        .into_iter()
        .filter(|network| network_pays(network, candidates))
        .min_by_key(|(out, _)| cost(out))
}

/// The circuit lowered to CX ([`lowered_for_network`]), synthesized again
/// as a Pauli network (`pauli_network.rs`) once for each of
/// [`network_trials`], each then through the [`pipeline`]: the results of
/// the trials that give a network, in the order of the trials.
///
/// Many trials give the same network as another (on small circuits the
/// seeds' noise often breaks no tie differently), and the pipeline, nine
/// tenths of a trial's time, then runs once for all of them
/// ([`Shared`](crate::parallel::Shared)): its result depends on the network
/// alone, so every trial's candidate is what it was with a pipeline each.
fn through_pauli_network(
    lowered: &[Instruction],
    native: &[String],
    permute: bool,
    last: Last,
    cache: &SynthesisCache,
) -> Vec<Candidate> {
    let same =
        |(a, a_wires): &Candidate, (b, b_wires): &Candidate| a_wires == b_wires && identical(a, b);
    let shared = crate::parallel::Shared::new();
    let trial = |(seed, local_penalty): (u64, f64)| -> Option<Candidate> {
        let network =
            crate::pauli_network::synthesize_seeded(lowered, permute, seed, local_penalty)?;
        shared.get(network, same, |(network, first)| {
            let (out, second) = pipeline(network, native, permute, last, cache).ok()?;
            let wires = first
                .iter()
                .map(|&w| second.get(w).copied().unwrap_or(w))
                .collect();
            Some((out, wires))
        })
    };
    let results: Vec<Option<Candidate>> = if cfg!(target_arch = "wasm32") {
        network_trials().map(trial).collect()
    } else {
        // Trials are independent: one thread each.
        std::thread::scope(|scope| {
            let handles: Vec<_> = network_trials()
                .map(|t| {
                    let trial = &trial;
                    scope.spawn(move || trial(t))
                })
                .collect();
            handles
                .into_iter()
                .map(|h| h.join().expect("a Pauli-network thread"))
                .collect()
        })
    };
    results.into_iter().flatten().collect()
}

/// The Pauli networks [`through_pauli_network`] synthesizes side by side,
/// as (seed, local penalty): seeds 0 (no randomness) to 7 with the usual
/// penalty for each single-qubit Clifford a candidate CX needs, which only
/// breaks ties, and seeds 0 to 3 with a penalty ten times as large, which
/// gives up some weight for fewer local Cliffords.
///
/// Neither penalty is better everywhere. On the 32-qubit Hamiltonian the
/// usual one finds 663 CXs at best, and every trial needs more gates in all
/// than the direct compilation (1581 at least, against 1555); the larger
/// one finds 687 CXs and 1511 gates. On the 16-qubit one, the usual penalty
/// finds 313 CXs, and eight trials with the larger 335 at best. Running both keeps whatever the usual
/// trials found (the larger ones only add candidates), so no circuit can
/// get worse; more trials with the larger penalty found little more (see
/// `docs/improvement-log.md`, 2026-11-07).
pub(crate) fn network_trials() -> impl Iterator<Item = (u64, f64)> {
    use crate::pauli_network::{FRUGAL_LOCAL_PENALTY, LOCAL_PENALTY};
    let usual = (0..8).map(|seed| (seed, LOCAL_PENALTY));
    let frugal = (0..4).map(|seed| (seed, FRUGAL_LOCAL_PENALTY));
    usual.chain(frugal)
}

/// The circuit lowered to CX, if the Pauli network is worth trying on it.
pub(crate) fn lowered_for_network(
    instructions: &[Instruction],
    native: &[String],
) -> Option<Vec<Instruction>> {
    lowered_to_cx(instructions, native).filter(|l| crate::pauli_network::promising(l))
}

/// The circuit lowered to `native` with CX as its two-qubit gate, as the
/// Pauli network reads it.
pub(crate) fn lowered_to_cx(
    instructions: &[Instruction],
    native: &[String],
) -> Option<Vec<Instruction>> {
    let via = if native.iter().any(|g| g == "r") {
        // The network reads Z rotations between CXs; phased X rotations
        // hide them. Read the circuit in IBM's gates instead: the network's
        // result goes through the pipeline for `native` all the same.
        ["rz", "sx", "x", "cx"].map(String::from).to_vec()
    } else if native.iter().any(|g| g == "cx") {
        native.to_vec()
    } else {
        through_cx(native)?
    };
    let mut lowering = Lowering::new(via);
    let mut lowered = Vec::with_capacity(instructions.len());
    for inst in instructions {
        lowered.extend(lowering.lower(inst).ok()?);
    }
    Some(lowered)
}

/// `native` with CX as its two-qubit gate, if its two-qubit gates are
/// CX-like but do not include CX.
fn through_cx(native: &[String]) -> Option<Vec<String>> {
    let two_qubit = |name: &str| signature(name).is_some_and(|(arity, _)| arity == 2);
    let cx_like = ["cz", "cy", "ch", "ecr"];
    let gates: Vec<&String> = native.iter().filter(|g| two_qubit(g)).collect();
    if gates.is_empty()
        || native.iter().any(|g| g == "cx")
        || !gates.iter().all(|g| cx_like.contains(&g.as_str()))
    {
        return None;
    }
    let mut via: Vec<String> = native.iter().filter(|g| !two_qubit(g)).cloned().collect();
    via.push("cx".to_string());
    Some(via)
}

/// The default pipeline (see [`compile`]), with permutation-aware block
/// resynthesis if `permute`, and for a result that will not be optimized
/// again (`last`) single-qubit gates shifted through CX-like gates, and
/// with [`Last::Carrying`] gates carried between blocks on the same pair.
fn pipeline(
    instructions: &[Instruction],
    native: &[String],
    permute: bool,
    last: Last,
    cache: &SynthesisCache,
) -> Result<(Vec<Instruction>, Vec<usize>), String> {
    let mut lowering = Lowering::sharing(native.iter().cloned(), cache);
    let rounds_follow = through_cx(native).is_some();
    let mut current = Vec::with_capacity(instructions.len());
    for inst in instructions {
        current.extend(lowering.lower(inst)?);
    }
    // Phase folding first, while rotations are still Z rotations between
    // CNOTs; each pass can expose work for the next.
    let cleanup = |current: Vec<Instruction>, lowering: &Lowering| {
        let current = crate::pauli_network::merge_rotations(current);
        let current = phase_folding(current);
        let current = merge_single_qubit_runs(current, &lowering.native, &lowering.bases_1q);
        commutative_cancellation(current)
    };
    let current = cleanup(current, &lowering);
    // The rest of the pipeline after gathering; returns the circuit, where
    // each state ends, and what the circuit would cost without carrying.
    let mut finish = |current: Vec<Instruction>| {
        let (current, wires) = resynthesize_permuting(current, &mut lowering, permute);
        let carried = if last == Last::Carrying {
            carry_through(current.clone(), false, &lowering.bases_1q)
        } else {
            current.clone()
        };
        let carried =
            (carried != current).then(|| resynthesize_permuting(carried, &mut lowering, false).0);
        // Once more, without resynthesis: a second one never removed a gate
        // on the benchmarks, and resynthesis is most of the time.
        let tail = |current: Vec<Instruction>, lowering: &Lowering| {
            let current = cleanup(current, lowering);
            let current = shift_through_blocks(current, &lowering.bases_1q, last != Last::No);
            let current = merge_single_qubit_runs(current, &lowering.native, &lowering.bases_1q);
            // Pauli pairs on final results; for CX-like devices other than
            // CX once the rounds of `until_fixed_point` are over (see there).
            if last == Last::No || rounds_follow {
                current
            } else {
                insert_pauli_pairs(current, &lowering.bases_1q)
            }
        };
        let plain = tail(current, &lowering);
        let plain_cost = cost(&plain);
        // Carrying lowers the two-qubit gates of the blocks it joins, but
        // their single-qubit gates can grow: kept only if no costlier in
        // either, as for gathering below.
        let current = match carried.map(|c| tail(c, &lowering)) {
            Some(c) if no_costlier(cost(&c), plain_cost) => c,
            _ => plain,
        };
        (current, wires, plain_cost)
    };
    // Gathering blocks through commuting gates can trade single-qubit gates
    // for two-qubit ones: on the 16-qubit adder, with relabelling, 85 CXs
    // and 252 gates in all against 92 and 245, as the SWAPs elided from the
    // gathered blocks leave generic single-qubit gates behind. As for the
    // Pauli network (`best_pipeline`), the gathered circuit is kept only
    // when it needs no more of either.
    let gathered = gather_blocks_counting(current.clone(), permute, cache.cx_counts());
    if gathered == current {
        let (out, wires, _) = finish(current);
        return Ok((out, wires));
    }
    let with = finish(gathered);
    let without = finish(current);
    // Judged as they would be without carrying: carrying makes each no
    // costlier, but could make the circuit without gathering cheaper in all
    // gates and costlier in two-qubit ones than the gathered one, which
    // the rule would then refuse.
    let (out, wires, _) = if no_costlier(with.2, without.2) {
        with
    } else {
        without
    };
    Ok((out, wires))
}

/// Whether a circuit costing `a` needs no more two-qubit gates and no more
/// gates in all than one costing `b`, and fewer of one of them.
pub(crate) fn cheaper(a: (usize, usize), b: (usize, usize)) -> bool {
    no_costlier(a, b) && a != b
}

/// Whether a circuit costing `(two, all)` needs no more two-qubit gates and
/// no more gates in all than one costing `(b_two, b_all)`.
fn no_costlier((two, all): (usize, usize), (b_two, b_all): (usize, usize)) -> bool {
    two <= b_two && all <= b_all
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::{Rng, circuit_unitary, dense_equal_up_to_phase, pauli_exponentials};

    const INPUT: [&str; 33] = [
        "id", "x", "y", "z", "h", "s", "sdg", "t", "tdg", "sx", "sxdg", "rx", "ry", "rz", "p",
        "u1", "u2", "u3", "cx", "cy", "cz", "ch", "csx", "swap", "iswap", "ecr", "cp", "crx",
        "cry", "crz", "rxx", "rzz", "cu",
    ];

    fn random_circuit(rng: &mut Rng, n: usize, length: usize) -> Vec<Instruction> {
        (0..length)
            .map(|_| {
                let name = INPUT[rng.below(INPUT.len())];
                let (arity, count) = signature(name).unwrap();
                let first = rng.below(n);
                let qubits = if arity == 1 {
                    vec![first]
                } else {
                    vec![first, (first + 1 + rng.below(n - 1)) % n]
                };
                Instruction::gate(
                    name,
                    qubits,
                    (0..count).map(|_| rng.range(-3.0, 3.0)).collect::<Vec<_>>(),
                )
            })
            .collect()
    }

    fn natives(names: &[&str]) -> Vec<String> {
        names.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn compiled_circuits_are_equivalent_and_native() {
        let devices: [&[&str]; 6] = [
            &["rz", "sx", "x", "cx"],
            &["rz", "rx", "cz"],
            &["u3", "ecr"],
            &["rx", "ry", "rxx"],
            &["rz", "r", "cz"],
            &["r", "cz"],
        ];
        let mut rng = Rng::new(9);
        for device in devices {
            for _ in 0..40 {
                let circuit = random_circuit(&mut rng, 3, 25);
                let out = compile(circuit.clone(), natives(device)).unwrap();
                assert!(
                    out.iter().all(|i| device.contains(&i.name.as_str())),
                    "{device:?}"
                );
                assert!(dense_equal_up_to_phase(
                    &circuit_unitary(&out, 3),
                    &circuit_unitary(&circuit, 3),
                    1e-8
                ));
            }
        }
    }

    #[test]
    fn repeated_rounds_keep_the_unitary_and_the_pairs_and_never_cost_more() {
        // Rounds of the pipeline on its own result, for CZ-like devices
        // (`until_fixed_point`): each must keep the circuit and its pairs,
        // never end costlier than one run, and on some of these circuits
        // find something the first run left. For CX they change nothing.
        let devices: [&[&str]; 3] = [
            &["rz", "sx", "x", "cz"],
            &["u3", "ecr"],
            &["rz", "sx", "x", "cx"],
        ];
        let mut rng = Rng::new(17);
        for device in devices {
            let native = natives(device);
            let mut cheaper = 0;
            for _ in 0..30 {
                let circuit = random_circuit(&mut rng, 4, 40);
                let (once, _) = best_pipeline(
                    &circuit,
                    &native,
                    Relabel::Never,
                    false,
                    Last::first(&native),
                    &fresh(),
                )
                .unwrap();
                let out = compile(circuit.clone(), native.clone()).unwrap();
                assert!(dense_equal_up_to_phase(
                    &circuit_unitary(&out, 4),
                    &circuit_unitary(&circuit, 4),
                    1e-8
                ));
                let pair = |i: &Instruction| {
                    let mut p = [i.qubits[0], i.qubits[1]];
                    p.sort();
                    p
                };
                let pairs: HashSet<[usize; 2]> = circuit
                    .iter()
                    .filter(|i| i.qubits.len() == 2)
                    .map(pair)
                    .collect();
                assert!(
                    out.iter()
                        .filter(|i| i.qubits.len() == 2)
                        .all(|i| pairs.contains(&pair(i)))
                );
                assert!(cost(&out) <= cost(&once), "{device:?}");
                // Without rounds, the first pipeline's result with rotation
                // pairs once (`with_rotation_pairs`), and nothing else; then
                // `compile` settles it (`settled`), with nothing else either.
                // With rounds, the rounds' result alone. Then the same with
                // aligned syntheses beside it (`beside_aligned`), taken only
                // if no costlier in either count; then, with rounds, read
                // again late (`read_again_late`).
                let usual = |cache: &SynthesisCache| {
                    let first = on_the_same_pairs(&circuit, &native, cache).unwrap();
                    if through_cx(&native).is_some() {
                        return first;
                    }
                    let again = |c: &[Instruction]| on_the_same_pairs(c, &native, cache);
                    settled(first, again).unwrap()
                };
                if through_cx(&native).is_none() {
                    let bases = crate::one_qubit::bases_for(&native.iter().cloned().collect());
                    let first = on_the_same_pairs(&circuit, &native, &fresh()).unwrap();
                    assert_eq!(first, with_rotation_pairs(once.clone(), &bases));
                }
                let first = fresh();
                let (plain, aligned) = (usual(&first), usual(&first.aligned_beside()));
                let chosen = if super::cheaper(cost(&aligned), cost(&plain)) {
                    aligned
                } else {
                    plain
                };
                let again = |late: &[Instruction], cache: &SynthesisCache| {
                    on_the_same_pairs(late, &native, cache)
                };
                assert_eq!(
                    out,
                    read_again_late(chosen, &native, &first, again).unwrap()
                );
                cheaper += usize::from(cost(&out) < cost(&once));
            }
            if through_cx(&native).is_some() {
                assert!(cheaper > 0, "{device:?}: no circuit got cheaper");
            }
        }
    }

    /// Heisenberg-like layers on a line of `n` qubits: each pair's XX, YY
    /// and ZZ terms at random angles (a block needing three CXs), with
    /// random single-qubit gates between layers.
    fn exchange_layers(rng: &mut Rng, n: usize, layers: usize) -> Vec<Instruction> {
        let mut out = Vec::new();
        for layer in 0..layers {
            for q in (layer % 2..n - 1).step_by(2) {
                for name in ["rxx", "ryy", "rzz"] {
                    out.push(Instruction::gate(name, [q, q + 1], [rng.range(-1.5, 1.5)]));
                }
            }
            for q in 0..n {
                let params = [
                    rng.range(-3.0, 3.0),
                    rng.range(-3.0, 3.0),
                    rng.range(-3.0, 3.0),
                ];
                out.push(Instruction::gate("u3", [q], params));
            }
        }
        out
    }

    #[test]
    fn aligned_syntheses_are_a_candidate_that_never_costs_more() {
        // `compile` also compiles with aligned three-CX syntheses
        // (`beside_aligned`) and keeps that only if cheaper: the result
        // must keep the circuit and its pairs, never cost more than the
        // usual compilation, and on some of these circuits (three-CX
        // blocks, as in Heisenberg chains) be strictly cheaper.
        for device in [&["rz", "sx", "x", "cx"], &["rz", "sx", "x", "cz"]] {
            let native = natives(device);
            let mut rng = Rng::new(41);
            let mut cheaper = 0;
            for _ in 0..12 {
                let circuit = exchange_layers(&mut rng, 4, 4);
                let out = compile(circuit.clone(), native.clone()).unwrap();
                assert!(dense_equal_up_to_phase(
                    &circuit_unitary(&out, 4),
                    &circuit_unitary(&circuit, 4),
                    1e-8
                ));
                assert!(
                    out.iter()
                        .filter(|i| i.qubits.len() == 2)
                        .all(|i| i.qubits[0].abs_diff(i.qubits[1]) == 1)
                );
                let cache = fresh();
                let mut usual = on_the_same_pairs(&circuit, &native, &cache).unwrap();
                if settles(&native) {
                    let again = |c: &[Instruction]| on_the_same_pairs(c, &native, &cache);
                    usual = settled(usual, again).unwrap();
                }
                assert!(cache.made_three_gate_syntheses());
                assert!(no_costlier(cost(&out), cost(&usual)), "{device:?}");
                cheaper += usize::from(cost(&out) != cost(&usual));
            }
            assert!(cheaper > 0, "{device:?}: no circuit got cheaper");
        }
    }

    #[test]
    fn gates_as_late_as_possible_keep_the_circuit_and_each_wire_in_order() {
        // `as_late_as_possible` may only swap instructions on disjoint
        // wires: every qubit and classical bit must see its instructions in
        // the same order, the unitary must stay, and (else the test would be
        // vacuous) some circuits must come out in another order.
        let mut rng = Rng::new(31);
        let mut moved = 0;
        for _ in 0..30 {
            let mut circuit = random_circuit(&mut rng, 4, 30);
            let gates = circuit.clone();
            circuit.push(Instruction {
                name: "barrier".into(),
                qubits: [1, 2].into_iter().collect(),
                params: Default::default(),
                clbits: Vec::new(),
            });
            for q in [0, 3, 1] {
                circuit.push(Instruction {
                    name: "measure".into(),
                    qubits: [q].into_iter().collect(),
                    params: Default::default(),
                    clbits: vec![q % 2],
                });
            }
            let late = as_late_as_possible(&circuit);
            assert_eq!(late.len(), circuit.len());
            let on_wire = |c: &[Instruction], w: usize| -> Vec<Instruction> {
                c.iter()
                    .filter(|i| i.qubits.contains(&w) || i.clbits.iter().any(|&b| b + 4 == w))
                    .cloned()
                    .collect()
            };
            for w in 0..6 {
                assert!(on_wire(&late, w) == on_wire(&circuit, w), "wire {w}");
            }
            let late_gates = as_late_as_possible(&gates);
            assert!(dense_equal_up_to_phase(
                &circuit_unitary(&late_gates, 4),
                &circuit_unitary(&gates, 4),
                1e-10
            ));
            moved += usize::from(late != circuit);
        }
        assert!(moved > 0, "no circuit was reordered");
    }

    #[test]
    fn reading_again_late_keeps_the_circuit_and_never_costs_more() {
        // `read_again_late` optimizes a CZ result again from its gates as
        // late as possible, with aligned syntheses, and keeps that only if
        // cheaper: the result must keep the circuit and its pairs, never
        // cost more than what it was given, and on some of these circuits
        // be strictly cheaper. For CX it must change nothing.
        let mut cheaper_ones = 0;
        for device in [&["rz", "sx", "x", "cz"], &["rz", "sx", "x", "cx"]] {
            let native = natives(device);
            let mut rng = Rng::new(43);
            for _ in 0..40 {
                let circuit = random_circuit(&mut rng, 4, 40);
                let out = on_the_same_pairs(&circuit, &native, &fresh()).unwrap();
                let again = |late: &[Instruction], cache: &SynthesisCache| {
                    on_the_same_pairs(late, &native, cache)
                };
                let read = read_again_late(out.clone(), &native, &fresh(), again).unwrap();
                assert!(dense_equal_up_to_phase(
                    &circuit_unitary(&read, 4),
                    &circuit_unitary(&circuit, 4),
                    1e-8
                ));
                let pair = |i: &Instruction| {
                    let mut p = [i.qubits[0], i.qubits[1]];
                    p.sort();
                    p
                };
                let pairs: HashSet<[usize; 2]> = circuit
                    .iter()
                    .filter(|i| i.qubits.len() == 2)
                    .map(pair)
                    .collect();
                assert!(
                    read.iter()
                        .filter(|i| i.qubits.len() == 2)
                        .all(|i| pairs.contains(&pair(i)))
                );
                assert!(no_costlier(cost(&read), cost(&out)), "{device:?}");
                if settles(&native) {
                    assert!(read == out, "CX results are not read again");
                } else {
                    cheaper_ones += usize::from(cost(&read) != cost(&out));
                }
            }
        }
        assert!(cheaper_ones > 0, "no CZ result got cheaper");
    }

    #[test]
    fn settling_keeps_the_unitary_and_the_pairs_and_only_takes_cheaper_runs() {
        // `compile` optimizes its result again while that is strictly
        // cheaper (`settled`). The result must keep the circuit and its
        // pairs, never cost more than one run, and for CX, where there are
        // no rounds, some of these circuits must get cheaper (else the
        // settling would be vacuous here).
        let native = natives(&["rz", "sx", "x", "cx"]);
        let mut rng = Rng::new(23);
        let mut cheaper = 0;
        for _ in 0..40 {
            let circuit = random_circuit(&mut rng, 4, 40);
            let once = on_the_same_pairs(&circuit, &native, &fresh()).unwrap();
            let out = compile(circuit.clone(), native.clone()).unwrap();
            assert!(dense_equal_up_to_phase(
                &circuit_unitary(&out, 4),
                &circuit_unitary(&circuit, 4),
                1e-8
            ));
            let pair = |i: &Instruction| {
                let mut p = [i.qubits[0], i.qubits[1]];
                p.sort();
                p
            };
            let pairs: HashSet<[usize; 2]> = circuit
                .iter()
                .filter(|i| i.qubits.len() == 2)
                .map(pair)
                .collect();
            assert!(
                out.iter()
                    .filter(|i| i.qubits.len() == 2)
                    .all(|i| pairs.contains(&pair(i)))
            );
            assert!(cost(&out) <= cost(&once));
            cheaper += usize::from(cost(&out) < cost(&once));
        }
        assert!(cheaper > 0, "no circuit got cheaper");
    }

    #[test]
    fn settling_stops_at_the_first_run_that_is_not_cheaper() {
        // Runs that shrink a circuit by one gate twice, then grow it: two
        // runs are kept, the third is refused and ends the settling, and
        // the fourth is never made.
        let gate = |q: usize| Instruction::gate("x", [q], Vec::<f64>::new());
        let start: Vec<Instruction> = (0..5).map(gate).collect();
        let mut runs = 0;
        let out = settled(start, |c| {
            runs += 1;
            Ok(if runs <= 2 {
                c[1..].to_vec()
            } else {
                c.iter().cloned().chain([gate(9)]).collect()
            })
        })
        .unwrap();
        assert_eq!(out.len(), 3);
        assert_eq!(runs, 3);
        // At most MAX_SETTLING runs, even if each is cheaper.
        let start: Vec<Instruction> = (0..20).map(gate).collect();
        let mut runs = 0;
        let out = settled(start, |c| {
            runs += 1;
            Ok(c[1..].to_vec())
        })
        .unwrap();
        assert_eq!((runs, out.len()), (MAX_SETTLING, 20 - MAX_SETTLING));
    }

    #[test]
    fn a_cx_is_carried_to_the_next_block_on_its_pair() {
        // cx 0,1; h 1; cx 1,2; cx 0,1 is h 1; cx 1,2; then cz 0,1 · cx 0,1
        // on {0, 1}, one CX (see `carry_through`): two CXs, not three. The
        // same backwards; and for CZ, where the rounds of `until_fixed_point`
        // already found it. The Z rotations around them take the
        // single-qubit gates the joined block needs, so the circuit is
        // cheaper in all its gates too, as the pipeline requires.
        let rz = |q: usize, t: f64| Instruction::gate("rz", [q], [t]);
        let forward = vec![
            Instruction::gate("cx", [0, 1], []),
            Instruction::gate("h", [1], []),
            Instruction::gate("cx", [1, 2], []),
            Instruction::gate("cx", [0, 1], []),
            rz(0, 0.3),
            rz(1, 0.4),
        ];
        let backward = vec![
            rz(0, 0.3),
            rz(1, 0.4),
            Instruction::gate("cx", [0, 1], []),
            Instruction::gate("cx", [1, 2], []),
            Instruction::gate("h", [1], []),
            Instruction::gate("cx", [0, 1], []),
        ];
        for circuit in [forward, backward] {
            for native in [["rz", "sx", "x", "cx"], ["rz", "sx", "x", "cz"]] {
                let out = compile(circuit.clone(), natives(&native)).unwrap();
                assert_eq!(cost(&out).0, 2, "{native:?}");
                assert!(dense_equal_up_to_phase(
                    &circuit_unitary(&out, 3),
                    &circuit_unitary(&circuit, 3),
                    1e-8
                ));
            }
        }
    }

    #[test]
    fn three_qubit_definitions_compile() {
        let circuit = vec![
            Instruction::gate("h", [0], []),
            Instruction::gate("ccx", [0, 1, 2], []),
            Instruction::gate("cswap", [2, 0, 1], []),
        ];
        let out = compile(circuit, natives(&["rz", "sx", "x", "cx"])).unwrap();
        assert!(out.iter().filter(|i| i.name == "cx").count() <= 14);
    }

    #[test]
    fn passes_preserve_the_unitary_and_never_cost_more() {
        let mut rng = Rng::new(4);
        let native = natives(&["rz", "sx", "x", "cx"]);
        let mut lowering = Lowering::new(native.clone());
        for _ in 0..200 {
            let raw = random_circuit(&mut rng, 3, 12);
            let mut circuit = Vec::new();
            for inst in &raw {
                circuit.extend(lowering.lower(inst).unwrap());
            }
            let reference = circuit_unitary(&circuit, 3);
            // Resynthesis may leave single-qubit gates for the next merge.
            let resynthesized = resynthesize_two_qubit_blocks(circuit.clone(), &mut lowering);
            let merge = |c: Vec<Instruction>| {
                merge_single_qubit_runs(c, &lowering.native, &lowering.bases_1q)
            };
            assert!(cost(&merge(resynthesized.clone())) <= cost(&merge(circuit.clone())));
            for out in [
                commutative_cancellation(circuit.clone()),
                resynthesized,
                merge(circuit.clone()),
            ] {
                assert!(dense_equal_up_to_phase(
                    &circuit_unitary(&out, 3),
                    &reference,
                    1e-8
                ));
            }
            assert!(cost(&commutative_cancellation(circuit.clone())) <= cost(&circuit));
            assert!(cost(&merge(circuit.clone())) <= cost(&circuit));
        }
    }

    #[test]
    fn errors() {
        let unknown = vec![Instruction::gate("mystery", [0], [])];
        assert!(
            compile(unknown, natives(&["rz", "sx", "cx"]))
                .unwrap_err()
                .contains("cannot lower gate 'mystery'")
        );
        let no_2q = vec![Instruction::gate("cx", [0, 1], [])];
        assert!(
            compile(no_2q, natives(&["rz", "sx", "swap"]))
                .unwrap_err()
                .contains("no supported two-qubit gate")
        );
    }

    #[test]
    fn commutation_rules() {
        let g =
            |name: &str, q: &[usize], p: &[f64]| Instruction::gate(name, q.to_vec(), p.to_vec());
        let out = commutative_cancellation(vec![
            g("rz", &[0], &[0.25]),
            g("cx", &[0, 1], &[]),
            g("rz", &[0], &[0.5]),
        ]);
        assert_eq!(out, vec![g("rz", &[0], &[0.75]), g("cx", &[0, 1], &[])]);
        let blocked = commutative_cancellation(vec![
            g("cx", &[0, 1], &[]),
            g("cx", &[1, 2], &[]),
            g("cx", &[0, 1], &[]),
        ]);
        assert_eq!(blocked.len(), 3);
        let twice = commutative_cancellation(vec![
            g("crx", &[0, 1], &[std::f64::consts::PI]),
            g("crx", &[0, 1], &[std::f64::consts::PI]),
        ]);
        // crx(π) crx(π) = crx(2π) is a CZ-like phase, not the identity: both stay.
        assert_eq!(twice.len(), 2);
    }

    /// `circuit` followed by SWAPs that move every state back from `wires`.
    fn restored(mut circuit: Vec<Instruction>, mut wires: Vec<usize>) -> Vec<Instruction> {
        for q in 0..wires.len() {
            let w = wires[q];
            if w != q {
                circuit.push(Instruction::gate("swap", [w, q], []));
                let p = wires.iter().position(|&x| x == q).expect("a permutation");
                wires[p] = w;
                wires[q] = q;
            }
        }
        circuit
    }

    #[test]
    fn a_cx_each_way_becomes_one_cx_and_a_relabelling() {
        let g = |name: &str, q: &[usize]| Instruction::gate(name, q.to_vec(), []);
        let circuit = vec![
            g("h", &[0]),
            g("cx", &[0, 1]),
            g("cx", &[1, 0]),
            g("t", &[1]),
        ];
        let native = natives(&["rz", "sx", "x", "cx"]);
        let kept = compile(circuit.clone(), native.clone()).unwrap();
        let (out, wires) =
            compile_relabelling(circuit.clone(), native.clone(), Relabel::Always).unwrap();
        assert_eq!(cost(&kept).0, 2);
        assert_eq!(cost(&out).0, 1);
        assert_eq!(wires, vec![1, 0]);
        assert!(dense_equal_up_to_phase(
            &circuit_unitary(&restored(out, wires), 2),
            &circuit_unitary(&circuit, 2),
            1e-8
        ));
        // Unmeasured, the relabelling would show: IfMeasured keeps the CXs.
        let (unmeasured, wires) =
            compile_relabelling(circuit, native, Relabel::IfMeasured).unwrap();
        assert_eq!((cost(&unmeasured).0, wires), (2, vec![0, 1]));
    }

    /// `circuit` with qubit `q` measured into bit `bits[q]` at the end, for
    /// the qubits `bits` lists.
    fn measured(mut circuit: Vec<Instruction>, bits: &[(usize, usize)]) -> Vec<Instruction> {
        circuit.extend(bits.iter().map(|&(q, c)| Instruction {
            name: "measure".into(),
            qubits: [q].into(),
            params: [].into(),
            clbits: vec![c],
        }));
        circuit
    }

    /// The gates of `out` and, for each measurement, (wire, bit).
    fn gates_and_reads(out: &[Instruction]) -> (Vec<Instruction>, Vec<(usize, usize)>) {
        let (reads, gates): (Vec<_>, Vec<_>) =
            out.iter().cloned().partition(|i| i.name == "measure");
        let mut reads: Vec<_> = reads.iter().map(|m| (m.qubits[0], m.clbits[0])).collect();
        reads.sort_by_key(|&(_, c)| c);
        (gates, reads)
    }

    #[test]
    fn measured_circuits_compile_as_well_as_unmeasured_ones() {
        // Measured, a circuit of Pauli exponentials is no circuit of Pauli
        // exponentials to the network: it is compiled without its final
        // measurements, which then read the wires where the states end.
        let mut rng = Rng::new(29);
        let native = natives(&["rz", "sx", "x", "cx"]);
        let n = 5;
        let mut fewer = 0;
        for _ in 0..8 {
            let circuit = pauli_exponentials(&mut rng, n, 6);
            // Bits in another order than the qubits, so that a measurement
            // put on the wrong wire would show.
            let bits: Vec<(usize, usize)> = (0..n).map(|q| (q, (q + 2) % n)).collect();
            let (free, _) =
                compile_relabelling(circuit.clone(), native.clone(), Relabel::Always).unwrap();
            let whole = measured(circuit.clone(), &bits);
            let (old, _) =
                compile_relabelling_whole(whole.clone(), &native, Relabel::IfMeasured).unwrap();
            for relabel in [Relabel::Always, Relabel::IfMeasured] {
                let (out, wires) =
                    compile_relabelling(whole.clone(), native.clone(), relabel).unwrap();
                assert!(measured_out(&out, &wires));
                let (gates, reads) = gates_and_reads(&out);
                assert_eq!(cost(&gates), cost(&free));
                // Qubit q's state, on wire wires[q], goes to q's bit.
                let mut expected: Vec<_> = bits.iter().map(|&(q, c)| (wires[q], c)).collect();
                expected.sort_by_key(|&(_, c)| c);
                assert_eq!(reads, expected);
                assert!(dense_equal_up_to_phase(
                    &circuit_unitary(&restored(gates, wires), n),
                    &circuit_unitary(&circuit, n),
                    1e-7
                ));
            }
            fewer += usize::from(cost(&free).0 < cost(&old).0);
        }
        assert!(
            fewer >= 4,
            "fewer two-qubit gates than before {fewer} times in 8"
        );
    }

    #[test]
    fn partly_measured_circuits_move_only_measured_states() {
        let mut rng = Rng::new(31);
        let native = natives(&["rz", "sx", "x", "cx"]);
        let n = 4;
        for _ in 0..8 {
            let circuit = pauli_exponentials(&mut rng, n, 5);
            let bits = [(0, 0), (2, 1)];
            let whole = measured(circuit.clone(), &bits);
            let (out, wires) =
                compile_relabelling(whole.clone(), native.clone(), Relabel::IfMeasured).unwrap();
            assert!(measured_out(&out, &wires));
            let (old, _) = compile_relabelling_whole(whole, &native, Relabel::IfMeasured).unwrap();
            assert!(cost(&out) <= cost(&old));
            let (gates, reads) = gates_and_reads(&out);
            assert_eq!(reads, vec![(wires[0], 0), (wires[2], 1)]);
            assert!(dense_equal_up_to_phase(
                &circuit_unitary(&restored(gates, wires), n),
                &circuit_unitary(&circuit, n),
                1e-7
            ));
            // In place, the measurements stay where they were.
            let kept = compile(measured(circuit.clone(), &bits), native.clone()).unwrap();
            let (gates, reads) = gates_and_reads(&kept);
            assert_eq!(reads, vec![(0, 0), (2, 1)]);
            assert!(dense_equal_up_to_phase(
                &circuit_unitary(&gates, n),
                &circuit_unitary(&circuit, n),
                1e-7
            ));
        }
    }

    #[test]
    fn pauli_networks_are_kept_only_when_they_cost_no_more() {
        let mut rng = Rng::new(23);
        let native = natives(&["rz", "sx", "x", "cx"]);
        let mut kept = 0;
        for _ in 0..12 {
            let n = 5;
            let circuit = pauli_exponentials(&mut rng, n, 6);
            let (out, wires) =
                compile_relabelling(circuit.clone(), native.clone(), Relabel::Always).unwrap();
            assert!(dense_equal_up_to_phase(
                &circuit_unitary(&restored(out.clone(), wires.clone()), n),
                &circuit_unitary(&circuit, n),
                1e-7
            ));
            // No more two-qubit gates, nor gates in all, than without it.
            let (direct, _) = pipeline(&circuit, &native, true, Last::Carrying, &fresh()).unwrap();
            let ((two, all), (direct_two, direct_all)) = (cost(&out), cost(&direct));
            assert!(two <= direct_two && all <= direct_all);
            kept += usize::from(two < direct_two);
            // The seeded trials run side by side, but the result is always the same.
            let again = compile_relabelling(circuit, native.clone(), Relabel::Always).unwrap();
            assert_eq!((out, wires), again);
        }
        assert!(kept >= 6, "the network was kept {kept} times in 12");
    }

    #[test]
    fn phased_x_devices_get_pauli_networks_too() {
        // The network reads Z rotations between CXs, which a circuit lowered
        // to phased X rotations hides; it is read in IBM's gates instead, so
        // {r, cz} and {rz, r, cz} keep as few two-qubit gates as {rz, sx, x,
        // cz}, and stay exact.
        let mut rng = Rng::new(41);
        let mut fewer = 0;
        for _ in 0..6 {
            let n = 5;
            let circuit = pauli_exponentials(&mut rng, n, 6);
            let compile = |names: &[&str]| {
                let (out, wires) =
                    compile_relabelling(circuit.clone(), natives(names), Relabel::Always).unwrap();
                assert!(out.iter().all(|i| names.contains(&i.name.as_str())));
                assert!(dense_equal_up_to_phase(
                    &circuit_unitary(&restored(out.clone(), wires), n),
                    &circuit_unitary(&circuit, n),
                    1e-7
                ));
                cost(&out).0
            };
            let ibm = compile(&["rz", "sx", "x", "cz"]);
            for names in [&["r", "cz"][..], &["rz", "r", "cz"]] {
                assert_eq!(compile(names), ibm, "{names:?}");
            }
            let direct = cost(
                &pipeline(
                    &circuit,
                    &natives(&["r", "cz"]),
                    true,
                    Last::Carrying,
                    &fresh(),
                )
                .unwrap()
                .0,
            );
            fewer += usize::from(ibm < direct.0);
        }
        assert!(fewer >= 3, "{fewer}");
    }

    #[test]
    fn networks_are_judged_one_by_one() {
        // A circuit of `two` CXs and `one` Z rotations.
        let circuit = |two: usize, one: usize| -> Candidate {
            let mut out = vec![Instruction::gate("cx", [0, 1], []); two];
            out.extend(vec![Instruction::gate("rz", [0], [0.1]); one]);
            (out, vec![0, 1])
        };
        let direct = [circuit(740, 815)];
        // The trial with the fewest CXs needs more gates in all than the
        // direct compilation; the next pays, and the first of the cheapest
        // that pay is kept.
        let networks = vec![
            circuit(663, 918),
            circuit(706, 797),
            circuit(687, 824),
            circuit(687, 824),
            circuit(741, 700),
        ];
        let chosen = paying_network(networks, &direct).expect("a network that pays");
        assert_eq!(cost(&chosen.0), (687, 1511));
        assert!(paying_network(vec![circuit(663, 918)], &direct).is_none());
        assert!(paying_network(Vec::new(), &direct).is_none());
    }

    #[test]
    fn both_penalties_are_tried_and_only_add_candidates() {
        use crate::pauli_network::{FRUGAL_LOCAL_PENALTY, LOCAL_PENALTY};
        let trials: Vec<(u64, f64)> = network_trials().collect();
        // The usual trials first, all of them, so that the larger penalty
        // can only add networks to choose from.
        let usual: Vec<(u64, f64)> = (0..8).map(|s| (s, LOCAL_PENALTY)).collect();
        assert_eq!(trials[..8], usual[..]);
        assert!(trials[8..].iter().all(|&(_, p)| p == FRUGAL_LOCAL_PENALTY));
        assert!(trials.len() > 8);
    }

    /// A cache of syntheses no other pipeline has filled.
    fn fresh() -> SynthesisCache {
        SynthesisCache::new()
    }

    /// The candidates of [`best_pipeline`] one after the other, as it chose
    /// among them before they ran side by side, each pipeline with a cache
    /// of its own (as before syntheses were shared).
    fn best_pipeline_serially(
        instructions: &[Instruction],
        native: &[String],
        new_pairs: bool,
    ) -> (Vec<Instruction>, Vec<usize>) {
        let mut candidates =
            vec![pipeline(instructions, native, true, Last::No, &fresh()).unwrap()];
        if let Some(via) = through_cx(native) {
            let (middle, first) = pipeline(instructions, &via, true, Last::No, &fresh()).unwrap();
            let (out, second) = pipeline(&middle, native, true, Last::No, &fresh()).unwrap();
            let wires = first.iter().map(|&w| second[w]).collect();
            candidates.push((out, wires));
        }
        if new_pairs && let Some(lowered) = lowered_for_network(instructions, native) {
            // Each trial on its own, in order; the first of the cheapest of
            // those that need no more of either count than the best so far.
            let best = candidates.iter().map(|(out, _)| cost(out)).min().unwrap();
            let mut chosen: Option<(Vec<Instruction>, Vec<usize>)> = None;
            for (seed, penalty) in network_trials() {
                let Some((network, first)) =
                    crate::pauli_network::synthesize_seeded(&lowered, true, seed, penalty)
                else {
                    continue;
                };
                let (out, second) = pipeline(&network, native, true, Last::No, &fresh()).unwrap();
                let (two, all) = cost(&out);
                let cheaper = chosen.as_ref().is_none_or(|(c, _)| (two, all) < cost(c));
                if two <= best.0 && all <= best.1 && cheaper {
                    let wires = first.iter().map(|&w| second.get(w).copied().unwrap_or(w));
                    chosen = Some((out, wires.collect()));
                }
            }
            candidates.extend(chosen);
        }
        candidates
            .into_iter()
            .min_by_key(|(out, _)| cost(out))
            .unwrap()
    }

    #[test]
    fn repeated_networks_get_the_candidates_of_a_pipeline_each() {
        // Small circuits, where trials often repeat a network: the
        // candidates must be those of one pipeline per trial, in order.
        let mut rng = Rng::new(47);
        let shared = SynthesisCache::new();
        let (mut trials, mut distinct) = (0, 0);
        for native in [
            natives(&["rz", "sx", "x", "cx"]),
            natives(&["rz", "sx", "x", "cz"]),
        ] {
            for round in 0..6 {
                let circuit = if round % 2 == 0 {
                    pauli_exponentials(&mut rng, 3, 4)
                } else {
                    random_circuit(&mut rng, 3, 20)
                };
                let lowered = lowered_to_cx(&circuit, &native).unwrap();
                let mut networks: Vec<(Vec<Instruction>, Vec<usize>)> = Vec::new();
                let mut expected = Vec::new();
                for (seed, penalty) in network_trials() {
                    let Some((network, first)) =
                        crate::pauli_network::synthesize_seeded(&lowered, true, seed, penalty)
                    else {
                        continue;
                    };
                    let (out, second) =
                        pipeline(&network, &native, true, Last::No, &fresh()).unwrap();
                    let wires = first.iter().map(|&w| second.get(w).copied().unwrap_or(w));
                    expected.push((out, wires.collect::<Vec<usize>>()));
                    trials += 1;
                    if !networks
                        .iter()
                        .any(|(n, f)| *f == first && identical(n, &network))
                    {
                        distinct += 1;
                    }
                    networks.push((network, first));
                }
                let got = through_pauli_network(&lowered, &native, true, Last::No, &shared);
                assert_eq!(got, expected);
            }
        }
        // Not vacuous: some trials repeated a network, and some did not.
        assert!(distinct < trials, "{distinct} distinct of {trials}");
        assert!(distinct > 12, "{distinct} distinct of {trials}");
    }

    #[test]
    fn candidates_side_by_side_choose_as_one_after_the_other() {
        let mut rng = Rng::new(31);
        let mut networks = 0;
        // One cache for everything compiled here, as in a compilation: what
        // earlier circuits left in it must change nothing.
        let shared = SynthesisCache::new();
        for native in [
            natives(&["rz", "sx", "x", "cx"]),
            natives(&["rz", "sx", "x", "cz"]),
        ] {
            for round in 0..8 {
                // Pauli exponentials, where the network is tried and often
                // wins, and random circuits of 4 qubits, small enough for it
                // to be tried too (`promising`), where it seldom wins.
                let circuit = if round % 2 == 0 {
                    pauli_exponentials(&mut rng, 5, 6)
                } else {
                    random_circuit(&mut rng, 4, 30)
                };
                let without = best_pipeline_serially(&circuit, &native, false);
                let with = best_pipeline_serially(&circuit, &native, true);
                for (new_pairs, expected) in [(false, &without), (true, &with)] {
                    let got = best_pipeline(
                        &circuit,
                        &native,
                        Relabel::Always,
                        new_pairs,
                        Last::No,
                        &shared,
                    )
                    .unwrap();
                    assert_eq!(&got, expected);
                }
                // What device compilation routes: the first, and the second
                // when new pairs change the choice.
                let mut expected = vec![without.clone()];
                if with.0 != without.0 {
                    expected.push(with);
                    networks += 1;
                }
                assert_eq!(
                    with_and_without_network(&circuit, &native, Last::No, &shared).unwrap(),
                    expected
                );
            }
        }
        assert!(networks >= 4, "a network was chosen {networks} times");
    }

    /// Random layers of CX, H, S and T on `n` qubits, as the benchmark's
    /// Clifford+T circuits: about one CX per T rotation.
    fn clifford_t_layers(rng: &mut Rng, n: usize, layers: usize) -> Vec<Instruction> {
        let mut circuit = Vec::new();
        for _ in 0..layers {
            let mut order: Vec<usize> = (0..n).collect();
            for i in (1..n).rev() {
                order.swap(i, rng.below(i + 1));
            }
            for pair in order.chunks_exact(2) {
                if rng.below(2) == 0 {
                    circuit.push(Instruction::gate("cx", [pair[0], pair[1]], []));
                }
            }
            for q in 0..n {
                match rng.below(4) {
                    0 => circuit.push(Instruction::gate("h", [q], [])),
                    1 => circuit.push(Instruction::gate("s", [q], [])),
                    2 => circuit.push(Instruction::gate("t", [q], [])),
                    _ => {}
                }
            }
        }
        circuit
    }

    #[test]
    fn small_circuits_get_networks_whatever_their_cxs_per_rotation() {
        // Clifford+T layers spend about one CX per T, too few for
        // `dense_in_cx`; on up to 6 qubits the network is tried anyway, kept
        // only when it needs no more of either count, and often kept.
        let mut rng = Rng::new(47);
        let mut cheaper = 0;
        for native in [
            natives(&["rz", "sx", "x", "cx"]),
            natives(&["rz", "sx", "x", "cz"]),
        ] {
            for round in 0..8 {
                let n = 3 + round % 4;
                let circuit = clifford_t_layers(&mut rng, n, 16);
                let lowered = lowered_to_cx(&circuit, &native).unwrap();
                assert!(!crate::pauli_network::dense_in_cx(&lowered));
                assert!(crate::pauli_network::promising(&lowered));
                let shared = SynthesisCache::new();
                let without = best_pipeline(
                    &circuit,
                    &native,
                    Relabel::Always,
                    false,
                    Last::first(&native),
                    &shared,
                )
                .unwrap();
                let (out, wires) =
                    compile_relabelling(circuit.clone(), native.clone(), Relabel::Always).unwrap();
                assert!(dense_equal_up_to_phase(
                    &circuit_unitary(&restored(out.clone(), wires), n),
                    &circuit_unitary(&circuit, n),
                    1e-7
                ));
                let (two, all) = cost(&out);
                let before = cost(&until_fixed_point(without.0, &native, &shared).unwrap());
                assert!(
                    two <= before.0 && all <= before.1,
                    "{n}: {:?} > {before:?}",
                    (two, all)
                );
                cheaper += usize::from(two < before.0);
            }
        }
        assert!(cheaper >= 4, "fewer two-qubit gates {cheaper} times");
        // From 7 qubits up, the same kind of circuit is left to the direct
        // compilation: there the network was kept on 2 of 66 circuits.
        let wide = clifford_t_layers(&mut rng, 7, 16);
        let lowered = lowered_to_cx(&wide, &natives(&["rz", "sx", "x", "cx"])).unwrap();
        assert!(!crate::pauli_network::promising(&lowered));
    }

    #[test]
    fn relabelled_compilations_agree_up_to_the_permutation() {
        let mut rng = Rng::new(17);
        let native = natives(&["rz", "sx", "x", "cx"]);
        for _ in 0..60 {
            let circuit = random_circuit(&mut rng, 3, 25);
            let (out, wires) =
                compile_relabelling(circuit.clone(), native.clone(), Relabel::Always).unwrap();
            assert!(dense_equal_up_to_phase(
                &circuit_unitary(&restored(out, wires), 3),
                &circuit_unitary(&circuit, 3),
                1e-7
            ));
        }
    }

    #[test]
    fn merged_cost_counts_what_the_merge_leaves() {
        let mut rng = Rng::new(9);
        for native in [
            &["rz", "sx", "x", "cx"][..],
            &["u3", "cx"],
            &["rx", "ry", "rxx"],
            &["r", "cz"],
            &["rz", "r", "cz"],
        ] {
            let lowering = Lowering::new(natives(native));
            for _ in 0..50 {
                let circuit = random_circuit(&mut rng, 3, 30);
                let merged =
                    merge_single_qubit_runs(circuit.clone(), &lowering.native, &lowering.bases_1q);
                assert_eq!(
                    merged_cost(&circuit, &lowering.native, &lowering.bases_1q),
                    cost(&merged)
                );
            }
        }
    }
}
