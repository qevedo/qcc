//! Compiling for a device whose qubits are not all coupled.
//!
//! The circuit is optimized on logical qubits first (fewer two-qubit gates
//! leave the router less to do), laid out and routed with SABRE
//! ([`crate::routing`]), and optimized again on the physical qubits, where
//! every pass keeps each two-qubit gate on the pair it was routed to. On a
//! device whose couplings have a direction, gates the other way round are
//! turned around with single-qubit gates. A circuit whose two-qubit gates
//! all act on coupled pairs already is not routed again.

use crate::gates::matrix_2q;
use crate::ir::{Instruction, cost, identical};
use crate::linalg::{M2, equal_up_to_phase4, kron};
use crate::lower::{Lowering, SynthesisCache};
use crate::passes::{
    Last, aligns, cheaper, commutative_cancellation, lowered_to_cx, merge_single_qubit_runs,
    network_trials, on_the_same_pairs, read_again_late, settled, settles, with_and_without_network,
};
use crate::pauli_network::{
    MAX_QUBITS, TreeCosts, dense_in_cx, merge_rotations, non_clifford_rotations, placement,
    promising_on_chip, synthesize_on,
};
use crate::permutation::final_measurements;
use crate::phase_folding::phase_folding;
use crate::routing::{CouplingGraph, SabreOptions, layout_and_route_and_first, route, route_ahead};
use crate::two_qubit::kak;
use std::collections::HashSet;

/// SABRE as device compilation uses it: a layout that needs no SWAP when
/// there is one, more layout trials than the routing defaults, and SWAPs
/// that merge with the block before them counted for what they cost (see
/// `routing/sabre.rs`). On the 19-qubit heavy-hex
/// benchmark these took 8% of the two-qubit gates off.
///
/// Each layout is also routed 16 times with different tie-breaking rather
/// than the default 4 ([`USUAL_SWAP_TRIALS`]): SABRE's choices vary a lot
/// from one tie-breaking to the next (Qiskit's own level 3 leaves Quantum
/// Volume at 16 qubits with 798 to 840 CNOTs on this chip, depending on its
/// seed). Routing itself got 2–3× cheaper in the same change (see
/// `routing/sabre.rs`), so the wider search costs about what four routings
/// per layout used to.
pub fn routing_options() -> SabreOptions {
    SabreOptions {
        trials: 32,
        swap_trials: 16,
        merge_weight: 0.5,
        perfect_layout: true,
        ..SabreOptions::default()
    }
}

/// The routings per layout of SABRE's defaults, and of device compilation
/// before it searched more widely: the routing those would have chosen is
/// optimized too, next to the wider search's (see [`compile_for_device`]).
pub const USUAL_SWAP_TRIALS: usize = 4;

/// The device: its qubits and the pairs it couples.
pub struct Device<'a> {
    pub qubits: usize,
    pub edges: &'a [(usize, usize)],
    /// Whether a two-qubit gate runs only from the first qubit of an edge to
    /// its second.
    pub directed: bool,
}

/// A circuit compiled for a device.
#[derive(Clone, Debug, PartialEq)]
pub struct DeviceCircuit {
    /// The circuit, on the device's physical qubits.
    pub instructions: Vec<Instruction>,
    /// `initial_layout[q]`: the physical qubit that holds logical qubit `q` at
    /// the start.
    pub initial_layout: Vec<usize>,
    /// `final_layout[q]`: the physical qubit that holds its state at the end.
    pub final_layout: Vec<usize>,
}

/// Compile `instructions` for `device` and its `native` gates.
///
/// A circuit with final measurements is compiled without them, and each is
/// put back on the physical qubit where its qubit's state ends
/// ([`final_measurements`]): measured, the chip's 8-qubit Hamiltonian of
/// the benchmark kept 273 CXs, against 186 without its measurements. A
/// qubit that is only measured, after every qubit the body uses, has no
/// place in the body's layout: such a circuit is compiled whole.
pub fn compile_for_device(
    instructions: Vec<Instruction>,
    native: impl IntoIterator<Item = String>,
    device: &Device,
    options: &SabreOptions,
) -> Result<DeviceCircuit, String> {
    let native: Vec<String> = native.into_iter().collect();
    if let Some((body, measurements)) = final_measurements(&instructions) {
        let width = |instructions: &[Instruction]| {
            instructions
                .iter()
                .flat_map(|i| i.qubits.iter().map(|&q| q + 1))
                .max()
                .unwrap_or(0)
        };
        if width(&measurements) <= width(&body) {
            let mut out = compile_whole_for_device(body, &native, device, options)?;
            let final_layout = &out.final_layout;
            out.instructions
                .extend(measurements.iter().map(|m| m.relabel(final_layout)));
            return Ok(out);
        }
    }
    compile_whole_for_device(instructions, &native, device, options)
}

/// [`compile_for_device`] of the whole circuit, measurements and all: the
/// compilation before measurements were split off (see
/// [`compile_relabelling_whole`](crate::passes::compile_relabelling_whole)).
pub fn compile_whole_for_device(
    instructions: Vec<Instruction>,
    native: &[String],
    device: &Device,
    options: &SabreOptions,
) -> Result<DeviceCircuit, String> {
    let native = native.to_vec();
    let compile = |cache: &SynthesisCache, chip: &Chip| {
        compile_with(&instructions, &native, device, options, chip, cache)
    };
    let cache = SynthesisCache::new();
    let usual = compile(&cache, &Chip::USUAL)?;
    let logical_three_gates = usual.logical_three_gates;
    let windows_won = usual.windows_won;
    let usual = usual.circuit;
    // Compiled again with aligned three-CX syntheses (see `beside_aligned`
    // in `passes.rs`), but only where the circuit on logical qubits needed
    // such syntheses: Quantum Volume, the Heisenberg chain and the QFT of
    // the benchmark, not its Hamiltonians, Clifford+T or adders, which
    // need them only once routed, and where a second compilation found 8
    // gates over the 20 rows with CX and CZ (the 16-qubit QAOA with CZ,
    // 703 → 695) for about twice the time. The aligned syntheses matter
    // most before routing: on the 16-qubit Quantum Volume with CX, 783
    // CXs became 735 that way, and stayed 783 when only the chosen
    // routing was optimized again with them.
    //
    // The aligned compilation cuts the circuit into windows
    // (`windowed_on_chip`) only if a windowed candidate won the usual one.
    // The windows are the largest part of these circuits' time (Quantum
    // Volume 16 with CZ: 846 of 3027 ms in the aligned compilation alone)
    // and never won on them. Over the 300 compilations of `paired.py`, no
    // output changed, and the 16-qubit Quantum Volume on the chip took
    // 1693 → 1199 ms with CZ, 837 → 555 ms with CX (see
    // `docs/improvement-log.md`, 2026-12-19).
    let mut best = if !aligns(&native) || !logical_three_gates {
        usual
    } else {
        let chip = if windows_won {
            Chip::USUAL
        } else {
            Chip::NO_WINDOWS
        };
        let aligned = compile(&cache.aligned_beside(), &chip)?.circuit;
        let cost_of = |c: &DeviceCircuit| cost(&c.instructions);
        if cheaper(cost_of(&aligned), cost_of(&usual)) {
            aligned
        } else {
            usual
        }
    };
    // For CZ-like devices, the result optimized once more on its physical
    // qubits from another order of its gates, with aligned syntheses
    // (`read_again_late`): the 16-qubit QFT with CZ, 1421 → 1340 gates.
    best.instructions = read_again_late(best.instructions, &native, &cache, |late, cache| {
        on_physical_qubits(late, &native, device, cache)
    })?;
    Ok(best)
}

/// `instructions`, compiled for `device` (on its physical qubits), rewritten
/// with what is known about their ends under `keep`
/// ([`boundary::with_known_ends`](crate::boundary::with_known_ends)), with
/// two-qubit gates turned round where the couplers have a direction.
pub fn with_known_ends_on(
    instructions: Vec<Instruction>,
    native: &[String],
    device: &Device,
    keep: crate::boundary::Keep,
) -> Vec<Instruction> {
    let out = crate::boundary::with_known_ends(instructions, native, keep);
    if device.directed {
        let allowed: HashSet<(usize, usize)> = device.edges.iter().copied().collect();
        return turn_around(out, &allowed, native);
    }
    out
}

/// What [`compile_with`] synthesizes on the chip's own pairs besides routing
/// (the tests compare compilations with and without each).
struct Chip<'w> {
    /// The Pauli networks of the whole circuit (`networks_on_chip`).
    networks: bool,
    /// The widths of the windows of [`windowed_on_chip`], none if empty.
    windows: &'w [usize],
    /// The candidates from compact starts ([`compact_candidates`]), on a
    /// chip at least [`COMPACT_ABOVE`] times the circuit's size.
    compact: bool,
}

impl Chip<'static> {
    const USUAL: Chip<'static> = Chip {
        networks: true,
        windows: &WINDOW_WIDTHS,
        compact: true,
    };
    /// The usual, without windows.
    const NO_WINDOWS: Chip<'static> = Chip {
        networks: true,
        windows: &[],
        compact: true,
    };
}

/// What [`compile_with`] returns.
struct Compiled {
    /// The cheapest candidate, settled.
    circuit: DeviceCircuit,
    /// Whether the pipelines on logical qubits (or, for a circuit routed
    /// already, on its own) synthesized a unitary with three two-qubit
    /// gates ([`SynthesisCache::made_three_gate_syntheses`]).
    logical_three_gates: bool,
    /// Whether the cheapest candidate was one of [`windowed_on_chip`]'s.
    windows_won: bool,
}

/// [`compile_for_device`], with or without what is synthesized on the chip
/// (`chip`), with `cache`'s syntheses: one cache for every pipeline below,
/// on logical qubits, then on each candidate's physical qubits, round after
/// round. Also says whether the pipelines on logical qubits synthesized a
/// unitary with three two-qubit gates, and whether a windowed candidate won
/// (see [`Compiled`]).
fn compile_with(
    instructions: &[Instruction],
    native: &[String],
    device: &Device,
    options: &SabreOptions,
    chip: &Chip,
    cache: &SynthesisCache,
) -> Result<Compiled, String> {
    let native = native.to_vec();
    let instructions = instructions.to_vec();
    let cache = cache.clone();
    let graph = CouplingGraph::new(device.qubits, device.edges)?;
    let logical = instructions
        .iter()
        .flat_map(|i| i.qubits.iter().map(|&q| q + 1))
        .max()
        .unwrap_or(0);
    if logical > device.qubits {
        return Err(format!(
            "{logical} qubits do not fit on a device of {}",
            device.qubits
        ));
    }
    let coupled = |a: usize, b: usize| graph.distance(a, b) == 1;
    let routed_already = instructions
        .iter()
        .filter(|i| i.is_gate() && i.qubits.len() == 2)
        .all(|i| coupled(i.qubits[0], i.qubits[1]));
    if routed_already {
        let identity: Vec<usize> = (0..logical).collect();
        let out = on_physical_qubits(&instructions, &native, device, &cache)?;
        let circuit = DeviceCircuit {
            instructions: out,
            initial_layout: identity.clone(),
            final_layout: identity,
        };
        return Ok(Compiled {
            circuit,
            logical_three_gates: cache.made_three_gate_syntheses(),
            windows_won: false,
        });
    }
    // On logical qubits, where relabelling is free (the final layout reports
    // it). A Pauli network can need far more routing than it saves, so a
    // result with one is routed next to one without, and the cheaper kept.
    let logical_candidates = with_and_without_network(&instructions, &native, Last::No, &cache)?;
    let logical_three_gates = cache.made_three_gate_syntheses();
    // Each candidate is laid out and routed on its own thread. The CNOTs a
    // routing's SWAPs cost are only an estimate of what the optimized circuit
    // will need (the single-qubit gates, a CZ device's rounds and a Pauli
    // network's local Cliffords all move it), so the cheapest routing of the
    // wide search can come out worse than the one the usual four routings
    // per layout would have kept: both are optimized, and the cheaper kept.
    // On 40 held-out circuits on the benchmark chip, the wide search alone
    // left 3 with more two-qubit gates than before; with both, none.
    let routings: Vec<(usize, crate::routing::Routed)> =
        crate::parallel::map_ordered(logical_candidates.len(), |i| {
            layout_and_route_and_first(
                &logical_candidates[i].0,
                logical,
                &graph,
                options,
                USUAL_SWAP_TRIALS,
            )
        })
        .into_iter()
        .enumerate()
        .map(|(i, routed)| routed.map(|r| r.into_iter().map(move |r| (i, r))))
        .collect::<Result<Vec<_>, String>>()?
        .into_iter()
        .flatten()
        .collect();
    // What each routing leaves: the routed circuit, its initial layout and
    // where each logical qubit's state ends.
    let mut jobs: Vec<DeviceCircuit> = routings
        .iter()
        .map(|(i, routed)| {
            let (_, moved) = &logical_candidates[*i];
            let final_layout: Vec<usize> = (0..logical)
                .map(|q| routed.final_layout[moved.get(q).copied().unwrap_or(q)])
                .collect();
            DeviceCircuit {
                instructions: routed.instructions.clone(),
                initial_layout: routed.initial_layout.clone(),
                final_layout,
            }
        })
        .collect();
    // A circuit of Pauli rotations is also synthesized again on the chip's
    // own pairs, from the layouts the routings found, and routed as one more
    // candidate (see `networks_on_chip`); so is any small circuit with a
    // non-Clifford rotation that every routing needed SWAPs for
    // (`promising_on_chip`), as routing costs Clifford+T layers more than
    // the network does there.
    //
    // A logical network that `promising` tried only because the circuit is
    // small (not `dense_in_cx`) is routed as one more candidate, and its
    // routings seed a second group of the chip's networks, ranked apart from
    // the first, which starts from the direct candidate's routings alone as
    // without it. Mixed into one group, the new layouts could have another
    // trial ranked first that lost once optimized (a 4-qubit Clifford+T
    // circuit on the chip with CZ got 55 / 268 gates that way, against
    // 55 / 252 before); apart, the old candidates all stay. With the first
    // group alone, the chip kept less than half of what the logical network
    // gains (the 15 circuits of 3 qubits of the tuning grid, with CX: 187 →
    // 175 CXs, against 167 with both groups).
    let lowered = chip
        .networks
        .then(|| lowered_to_cx(&instructions, &native))
        .flatten();
    let seeds = match &lowered {
        Some(l) if !dense_in_cx(l) => routings.iter().filter(|(i, _)| *i == 0).count(),
        _ => routings.len(),
    };
    let needs_swaps = routings[..seeds].iter().all(|(_, r)| r.swaps > 0);
    let lowered = lowered.filter(|l| promising_on_chip(l, logical, needs_swaps));
    let direct = routings.iter().filter(|(i, _)| *i == 0).count();
    let mut on_chip = Vec::new();
    if let Some(lowered) = lowered {
        let networks = |jobs: &[DeviceCircuit]| {
            let layouts: Vec<Vec<usize>> = jobs.iter().map(|j| j.initial_layout.clone()).collect();
            on_regions(&layouts, logical, &graph, |layouts, graph| {
                networks_on_chip(&lowered, logical, layouts, graph, options)
            })
        };
        on_chip = networks(&jobs[..seeds]);
        if seeds < jobs.len() {
            on_chip.extend(networks(&jobs[seeds..]));
        }
    }
    // The direct candidate is also cut into windows of a few dozen
    // two-qubit gates, each routed or synthesized as a network on the chip
    // from where the last one left the qubits (`windowed_on_chip`), where
    // every routing of it needed SWAPs and it has a non-Clifford rotation.
    // The networks of the whole circuit above lose from about 12 qubits up;
    // a window's rotations stay short and its Clifford small.
    let windowed_from = jobs.len() + on_chip.len();
    if !chip.windows.is_empty() && routings[..direct].iter().all(|(_, r)| r.swaps > 0) {
        let (circuit, moved) = &logical_candidates[0];
        let lowered = lowered_to_cx(circuit, &native).filter(|l| non_clifford_rotations(l) > 0);
        if let Some(lowered) = lowered {
            let mut layouts: Vec<Vec<usize>> = Vec::new();
            for job in &jobs[..direct] {
                if !layouts.contains(&job.initial_layout) {
                    layouts.push(job.initial_layout.clone());
                }
            }
            on_chip.extend(windowed_on_chip(
                &lowered,
                moved,
                logical,
                &layouts,
                chip.windows,
                &graph,
                options,
            ));
        }
    }
    let windowed_until = jobs.len() + on_chip.len();
    jobs.extend(on_chip);
    // On a chip at least `COMPACT_ABOVE` times the circuit's size, each
    // logical candidate that every routing needed SWAPs for is also laid
    // out from compact starts (`compact_layout_and_route`), and its routing
    // is one more candidate, with the chip's networks and windows from its
    // layout as the others have from theirs. They come after every other
    // candidate and are ranked apart from them (the networks' and windows'
    // own rankings pick among the new layouts only), so the others are
    // optimized as before and these can only add a cheaper one. Mixed into
    // the usual trials instead, the compact starts changed which routing
    // won and lost rows (see `docs/experiments.md`, 2027-01-02).
    let mut compact_windows_from = usize::MAX;
    let compact_chip = device.qubits <= COMPACT_WHOLE_CHIP_UP_TO || device.qubits > REGIONS_ABOVE;
    if chip.compact && compact_chip && device.qubits >= COMPACT_ABOVE * logical {
        let compact = compact_candidates(&logical_candidates, &routings, logical, &graph, options)?;
        let layouts = |from_direct: bool| -> Vec<Vec<usize>> {
            compact
                .iter()
                .filter(|(i, _)| !from_direct || *i == 0)
                .map(|(_, job)| job.initial_layout.clone())
                .collect()
        };
        let all_layouts = layouts(false);
        jobs.extend(compact.iter().map(|(_, job)| job.clone()));
        let lowered = chip
            .networks
            .then(|| lowered_to_cx(&instructions, &native))
            .flatten()
            .filter(|l| promising_on_chip(l, logical, true));
        if let Some(lowered) = lowered.filter(|_| !all_layouts.is_empty()) {
            jobs.extend(on_regions(
                &all_layouts,
                logical,
                &graph,
                |layouts, graph| networks_on_chip(&lowered, logical, layouts, graph, options),
            ));
        }
        let direct_layouts = layouts(true);
        if !chip.windows.is_empty() && !direct_layouts.is_empty() {
            let (circuit, moved) = &logical_candidates[0];
            let lowered = lowered_to_cx(circuit, &native).filter(|l| non_clifford_rotations(l) > 0);
            if let Some(lowered) = lowered {
                compact_windows_from = jobs.len();
                jobs.extend(windowed_on_chip(
                    &lowered,
                    moved,
                    logical,
                    &direct_layouts,
                    chip.windows,
                    &graph,
                    options,
                ));
            }
        }
    }
    // Each routing is then optimized on the chip's qubits on its own thread
    // (the rounds of `until_fixed_point` make that most of the time for CZ),
    // and the cheapest kept: the first on ties, as in a loop. A job equal to
    // an earlier one (two routings, or a routing and a chip network, can
    // leave the same circuit from the same layout) is optimized once for
    // both (`map_distinct`).
    let same = |a: &DeviceCircuit, b: &DeviceCircuit| {
        a.initial_layout == b.initial_layout
            && a.final_layout == b.final_layout
            && identical(&a.instructions, &b.instructions)
    };
    let routed = crate::parallel::map_distinct(&jobs, same, |job| {
        let out = on_physical_qubits(&job.instructions, &native, device, &cache)?;
        Ok::<_, String>(DeviceCircuit {
            instructions: out,
            initial_layout: job.initial_layout.clone(),
            final_layout: job.final_layout.clone(),
        })
    });
    let mut best: Option<DeviceCircuit> = None;
    let mut windows_won = false;
    for (j, candidate) in routed.into_iter().enumerate() {
        let candidate = candidate?;
        if best
            .as_ref()
            .is_none_or(|b| cost(&candidate.instructions) < cost(&b.instructions))
        {
            best = Some(candidate);
            windows_won = (windowed_from..windowed_until).contains(&j) || j >= compact_windows_from;
        }
    }
    // The cheapest optimized again while that makes it cheaper (`settled`):
    // the pipeline's last passes leave work for another run of it (the
    // 16-qubit Hamiltonian with CX, 1959 → 1953 gates). Only the winner, as
    // settling every candidate would multiply its cost by the candidates.
    let mut best = best.expect("a candidate");
    if settles(&native) {
        best.instructions = settled(best.instructions, |out| {
            on_physical_qubits(out, &native, device, &cache)
        })?;
    }
    Ok(Compiled {
        circuit: best,
        logical_three_gates,
        windows_won,
    })
}

/// How many times the circuit's qubits a chip needs for the compact
/// starts of [`compact_candidates`]. IBM's 156-qubit Heron layout and
/// 127-qubit Eagle have them for circuits of up to 39 and 31 qubits, the
/// benchmark's 19-qubit chip for circuits of up to 4 (of the 30 chip rows
/// of 3 and 4 qubits in `small.py`, CX and CZ, 9 got fewer two-qubit gates
/// and none more). Chips of 2 or 3 times the circuit's size, as the
/// 19-qubit chip for the benchmark's 8-qubit circuits, were not tried.
const COMPACT_ABOVE: usize = 4;

/// The layout trials from compact starts of each candidate: fewer than
/// the usual 32, as they all start close together. 16 gave no fewer gates
/// on `large.py` (4274 / 4181 CXs / CZs against 4285 / 4166).
const COMPACT_TRIALS: usize = 8;

/// The largest chip within the networks' bitsets that gets the candidates
/// of [`compact_candidates`]. Between it and [`REGIONS_ABOVE`] (the
/// 120-qubit Nighthawk, the 127-qubit Eagle), the chip's networks and
/// windows run on the whole chip and take seconds per layout, and the
/// compact candidates tripled the time on FakeSherbrooke (`calibrated.py`,
/// the 16 circuits moved 51.7 → 155.2 s with their networks in regions,
/// 186.9 s on the whole chip; Clifford+T-16 6.4 → 68.5 s) for 4 rows with
/// fewer ECRs, 2 of them with a lower estimate once moved, and the same
/// geometric mean by default (0.115); above [`REGIONS_ABOVE`] they run in
/// regions and cost less.
const COMPACT_WHOLE_CHIP_UP_TO: usize = 64;

/// For each of `candidates` (the logical candidates, with where each
/// leaves its qubits' states) whose every routing of `routings` needed
/// SWAPs, the best routing from [`COMPACT_TRIALS`] compact starts
/// (`compact_layout_and_route`), as a job like the others: the candidate's
/// index and the routed circuit with its layouts.
fn compact_candidates(
    candidates: &[(Vec<Instruction>, Vec<usize>)],
    routings: &[(usize, crate::routing::Routed)],
    logical: usize,
    graph: &CouplingGraph,
    options: &SabreOptions,
) -> Result<Vec<(usize, DeviceCircuit)>, String> {
    let compact_options = SabreOptions {
        trials: COMPACT_TRIALS,
        ..*options
    };
    let routed = crate::parallel::map_ordered(candidates.len(), |i| {
        let needs_swaps = routings
            .iter()
            .filter(|(j, _)| *j == i)
            .all(|(_, r)| r.swaps > 0);
        if !needs_swaps {
            return Ok(None);
        }
        crate::routing::compact_layout_and_route(&candidates[i].0, logical, graph, &compact_options)
            .map(Some)
    });
    let mut jobs = Vec::new();
    for (i, routed) in routed.into_iter().enumerate() {
        let Some(routed) = routed? else { continue };
        let moved = &candidates[i].1;
        let final_layout: Vec<usize> = (0..logical)
            .map(|q| routed.final_layout[moved.get(q).copied().unwrap_or(q)])
            .collect();
        jobs.push((
            i,
            DeviceCircuit {
                instructions: routed.instructions,
                initial_layout: routed.initial_layout,
                final_layout,
            },
        ));
    }
    Ok(jobs)
}

/// A Pauli network synthesized on the chip's pairs, as a routed candidate:
/// for each initial layout of `routed` (the routings of the other
/// candidates), each placement of the rotations improved from one of them
/// or grown greedily (`placement` in `pauli_network.rs`), and each of the
/// pipeline's network trials, the rotations of
/// `lowered` placed by that layout and synthesized again with every CX that
/// sets them up on a coupled pair (`synthesize_on` in `pauli_network.rs`),
/// each with two endings: the Clifford left at the end synthesized on the
/// chip's pairs too, or synthesized as off a device, whose CXs are not, and
/// routed from there. Of each ending, the trial needing fewest CXs and
/// SWAPs once its cancelling CXs and mergeable rotations are gone, which is
/// then optimized like the others. The Clifford on the chip wins the
/// ranking on nearly every trial, but not every optimized result: with it
/// alone (in a first version, which gathered each pair's X image first),
/// the 8-qubit benchmark Hamiltonian got 191 CNOTs instead of 0.4.15's 189.
///
/// Synthesized off the chip and routed, a network's CXs land on pairs far
/// apart: the 16-qubit benchmark Hamiltonian needs 313 CXs on all pairs and
/// 1321 routed on the heavy-hex chip. The greedy synthesis on the chip
/// leaves many CXs that cancel (about 3000 raw for the same Hamiltonian),
/// so the candidates are ranked after a light cleanup: ranked on raw
/// counts, the one optimized was rarely the best.
fn networks_on_chip(
    lowered: &[Instruction],
    logical: usize,
    routed: &[Vec<usize>],
    graph: &CouplingGraph,
    options: &SabreOptions,
) -> Vec<DeviceCircuit> {
    let mut layouts: Vec<Vec<usize>> = Vec::new();
    for layout in routed {
        if !layouts.contains(layout) {
            layouts.push(layout.clone());
        }
    }
    // Besides SABRE's layouts, placements chosen for the rotations
    // themselves (`placement`): one grown greedily, and each of SABRE's
    // improved by exchanges. SABRE lays out the circuit as written, CX
    // ladders and all, and its layouts are not the best for the network:
    // on 22 held-out Hamiltonians (6–16 qubits) on the benchmark chip, these
    // took the CNOTs from 10463 to 10068, more on none. Without SABRE's own
    // layouts they would leave 10265 (8 and 16 qubits got worse), and with
    // only half the trials on the new ones 10142.
    let from_sabre = layouts.len();
    let mut placed = Vec::new();
    placed.extend(placement(lowered, logical, graph, None));
    for layout in &layouts {
        placed.extend(placement(lowered, logical, graph, Some(layout)));
    }
    for layout in placed {
        if !layouts.contains(&layout) {
            layouts.push(layout);
        }
    }
    let trials: Vec<(usize, &Vec<usize>, (u64, f64))> = layouts
        .iter()
        .enumerate()
        .flat_map(|(l, layout)| {
            let placed = usize::from(l >= from_sabre);
            network_trials().map(move |trial| (placed, layout, trial))
        })
        .collect();
    // One table of spanning-tree costs for every trial: they all score
    // supports of the same chip's qubits.
    let trees = TreeCosts::new(graph);
    // A trial that gives the same networks from the same layout as another
    // is cleaned up and routed once for both (`Shared`): on small circuits
    // about a quarter of the trials do (349 of 1260 over `small.py`'s 30 on
    // the chip, with CX).
    type Trial<'a> = (&'a Vec<usize>, Vec<(Vec<Instruction>, Vec<usize>)>);
    let same = |(a_layout, a): &Trial, (b_layout, b): &Trial| {
        a_layout == b_layout
            && a.len() == b.len()
            && a.iter()
                .zip(b)
                .all(|((a, a_wires), (b, b_wires))| a_wires == b_wires && identical(a, b))
    };
    let routed_networks = |layout: &Vec<usize>, networks: &Vec<(Vec<Instruction>, Vec<usize>)>| {
        let mut kinds = Vec::new();
        for (network, wires) in networks {
            let Some((estimate, instructions, ends)) =
                cleaned_and_routed(network.clone(), wires, graph, options)
            else {
                kinds.push(None);
                continue;
            };
            // Logical qubit q starts on layout[q], and the network and its
            // routing leave that state on ends[layout[q]].
            let final_layout = (0..logical).map(|q| ends[layout[q]]).collect();
            let circuit = DeviceCircuit {
                instructions,
                initial_layout: layout.to_vec(),
                final_layout,
            };
            kinds.push(Some((estimate, circuit)));
        }
        Some(kinds)
    };
    let shared = crate::parallel::Shared::new();
    let candidates = crate::parallel::map_ordered(trials.len(), |t| {
        let (_, layout, (seed, penalty)) = trials[t];
        let placed: Vec<Instruction> = lowered.iter().map(|i| i.relabel(layout)).collect();
        let networks = synthesize_on(&placed, graph, seed, penalty, trees.as_ref())?;
        shared.get((layout, networks), same, |(layout, networks)| {
            routed_networks(layout, networks)
        })
    });
    // Of each kind of tail, the first of the cheapest, as in a loop; from
    // SABRE's layouts and from the placements apart, so that the candidates
    // of SABRE's layouts are still optimized: a placement can win the
    // ranking and lose once optimized (with one best of all, a held-out
    // 9-qubit Hamiltonian with CZ got 259 CZs instead of 258).
    let mut best: [Vec<Option<(usize, DeviceCircuit)>>; 2] = [Vec::new(), Vec::new()];
    for (&(placed, _, _), kinds) in trials.iter().zip(candidates) {
        let Some(kinds) = kinds else { continue };
        let best = &mut best[placed];
        best.resize_with(best.len().max(kinds.len()), || None);
        for (b, candidate) in best.iter_mut().zip(kinds) {
            let Some(candidate) = candidate else { continue };
            if b.as_ref().is_none_or(|(c, _)| candidate.0 < *c) {
                *b = Some(candidate);
            }
        }
    }
    best.into_iter()
        .flatten()
        .flatten()
        .map(|(_, circuit)| circuit)
        .collect()
}

/// A network of `synthesize_on` (on all of `graph`'s qubits) after a light
/// cleanup, routed where its CXs are not on coupled pairs (its second
/// ending), as `networks_on_chip` ranks it: the CXs and what its SWAPs cost,
/// the routed circuit, and `ends[p]`, where the state of physical qubit `p`
/// before the network is after it.
fn cleaned_and_routed(
    network: Vec<Instruction>,
    wires: &[usize],
    graph: &CouplingGraph,
    options: &SabreOptions,
) -> Option<(usize, Vec<Instruction>, Vec<usize>)> {
    let n = graph.qubits();
    let identity: Vec<usize> = (0..n).collect();
    let network = commutative_cancellation(phase_folding(merge_rotations(network)));
    let routed = route(&network, n, graph, &identity, options).ok()?;
    let cxs = routed
        .instructions
        .iter()
        .filter(|i| i.name == "cx")
        .count();
    let ends = (0..n).map(|p| routed.final_layout[wires[p]]).collect();
    Some((cxs + routed.swap_cost, routed.instructions, ends))
}

/// The widths of [`windowed_on_chip`]'s windows, in two-qubit gates: one
/// windowed candidate for each width and each initial layout.
///
/// No one width is best. On the benchmark chip with CX, windows of 32 took
/// the 16-qubit adder from 146 CNOTs to 133 and the 8-qubit Clifford+T
/// circuit from 198 to 175; windows of 64 the 16-qubit Hamiltonian from 1035
/// to 1006; windows of 96 the 16-qubit Clifford+T circuit from 733 to 731.
/// See `docs/improvement-log.md` (2026-12-07) for the tuning.
pub const WINDOW_WIDTHS: [usize; 4] = [32, 48, 64, 96];

/// Routings of each window from the same layout, with different
/// tie-breaking, of which the cheapest is compared with the window's
/// networks. With one, routing a circuit window by window cost 5–10% more
/// CNOTs than routing it whole (a window's routing cannot choose its
/// layout, and the window's networks won mostly by beating that); sixteen,
/// as `routing_options` routes each layout, made up most of it.
const WINDOW_ROUTINGS: usize = 16;

/// Two-qubit gates of the windows after the one being routed that SABRE
/// looks ahead at (`route_ahead`), as its extended set holds.
const WINDOW_LOOKAHEAD: usize = 20;

/// The windowed candidates, cheapest by their windows' estimates first,
/// that are optimized like the routed ones. With every candidate optimized
/// (8 on the benchmark chip) instead of 2, one row got 2 CNOTs fewer (the
/// 8-qubit QFT, 80 → 78); with 1, one of 9 tuning circuits got 5 more.
const WINDOWED_OPTIMIZED: usize = 2;

/// `circuit` (lowered to CX, on logical qubits, its state of qubit `q` left
/// on wire `moved[q]` as the direct candidate's) cut into windows of a few
/// dozen two-qubit gates, each window either routed by SABRE from where the
/// last one left the qubits or synthesized again as a Pauli network on the
/// chip's pairs from there (`synthesize_on`), whichever needs fewer CXs and
/// SWAPs once cleaned up, as `networks_on_chip` ranks its trials.
///
/// A Pauli network of the whole circuit pays on a chip for small circuits:
/// it never routes, and the CXs that set up its rotations are shared. From
/// about 12 qubits up it loses (on 27 random Clifford+T circuits of 12 to
/// 16 qubits, 25 needed more CXs than the routed circuit): conjugated by
/// every Clifford before them, the rotations' Pauli strings, and the
/// Clifford left at the end, spread over the chip. A window's rotations are
/// conjugated only by the window's own Cliffords, and what it leaves at the
/// end is a Clifford of a few dozen CXs, synthesized on the chip's pairs
/// with its final placement free (`clifford_on`), which then becomes the
/// next window's layout.
///
/// One candidate for each width of `widths` and each of `layouts` (SABRE's
/// initial layouts of the direct candidate); the [`WINDOWED_OPTIMIZED`]
/// cheapest by the sum of their windows' estimates are returned.
fn windowed_on_chip(
    circuit: &[Instruction],
    moved: &[usize],
    logical: usize,
    layouts: &[Vec<usize>],
    widths: &[usize],
    graph: &CouplingGraph,
    options: &SabreOptions,
) -> Vec<DeviceCircuit> {
    let trees = TreeCosts::new(graph);
    let candidates: Vec<(usize, &Vec<usize>)> = widths
        .iter()
        .flat_map(|&width| layouts.iter().map(move |layout| (width, layout)))
        .collect();
    let windowed = crate::parallel::map_ordered(candidates.len(), |c| {
        let (width, layout) = candidates[c];
        let windows = windows(circuit, width);
        windowed(&windows, logical, layout, graph, options, trees.as_ref())
    });
    let mut ranked: Vec<(usize, DeviceCircuit)> = candidates
        .iter()
        .zip(windowed)
        .filter_map(|(&(_, layout), windowed)| {
            let (estimate, instructions, ends) = windowed?;
            let final_layout = (0..logical)
                .map(|q| ends[moved.get(q).copied().unwrap_or(q)])
                .collect();
            let circuit = DeviceCircuit {
                instructions,
                initial_layout: layout.clone(),
                final_layout,
            };
            Some((estimate, circuit))
        })
        .collect();
    // Stable: the first of equal estimates, as in a loop.
    ranked.sort_by_key(|(estimate, _)| *estimate);
    ranked
        .into_iter()
        .take(WINDOWED_OPTIMIZED)
        .map(|(_, circuit)| circuit)
        .collect()
}

/// `circuit` cut before every `width`-th two-qubit gate after the first
/// (each window has `width` two-qubit gates, the last one up to `width`).
pub(crate) fn windows(circuit: &[Instruction], width: usize) -> Vec<&[Instruction]> {
    let mut windows = Vec::new();
    let (mut start, mut two_qubit) = (0, 0);
    for (i, inst) in circuit.iter().enumerate() {
        if inst.qubits.len() == 2 {
            if two_qubit == width {
                windows.push(&circuit[start..i]);
                (start, two_qubit) = (i, 0);
            }
            two_qubit += 1;
        }
    }
    windows.push(&circuit[start..]);
    windows
}

/// One candidate of [`windowed_on_chip`]: the windows in turn from
/// `layout`, each routed or synthesized on the chip, whichever its estimate
/// prefers (routing on ties). Returns the sum of the windows' estimates,
/// the circuit on physical qubits, and where each logical qubit's state
/// ends; None if a window could not be routed.
fn windowed(
    windows: &[&[Instruction]],
    logical: usize,
    layout: &[usize],
    graph: &CouplingGraph,
    options: &SabreOptions,
    trees: Option<&TreeCosts>,
) -> Option<(usize, Vec<Instruction>, Vec<usize>)> {
    // `at[q]`: the physical qubit holding logical qubit q's state.
    let mut at = layout.to_vec();
    let mut out = Vec::new();
    let mut estimate = 0;
    for (k, window) in windows.iter().enumerate() {
        let ahead: Vec<(usize, usize)> = windows[k + 1..]
            .iter()
            .flat_map(|w| w.iter())
            .filter(|i| i.qubits.len() == 2)
            .take(WINDOW_LOOKAHEAD)
            .map(|i| (i.qubits[0], i.qubits[1]))
            .collect();
        let mut best = routed_window(window, logical, &at, &ahead, graph, options)?;
        if let Some(network) = window_network(window, &at, graph, options, trees) {
            if network.0 < best.0 {
                best = network;
            }
        }
        let (cxs, instructions, ends) = best;
        estimate += cxs;
        out.extend(instructions);
        at = ends;
    }
    Some((estimate, out, at))
}

/// The cheapest of [`WINDOW_ROUTINGS`] routings of `window` from `at`
/// (`route_ahead`, seeds apart), by its CXs and what its SWAPs cost, with
/// where each logical qubit ends.
fn routed_window(
    window: &[Instruction],
    logical: usize,
    at: &[usize],
    ahead: &[(usize, usize)],
    graph: &CouplingGraph,
    options: &SabreOptions,
) -> Option<(usize, Vec<Instruction>, Vec<usize>)> {
    let mut best: Option<(usize, Vec<Instruction>, Vec<usize>)> = None;
    for k in 0..WINDOW_ROUTINGS as u64 {
        let options = SabreOptions {
            seed: options.seed.wrapping_add(k),
            ..*options
        };
        let routed = route_ahead(window, logical, graph, at, ahead, &options).ok()?;
        let cxs = routed
            .instructions
            .iter()
            .filter(|i| i.name == "cx")
            .count();
        let estimate = cxs + routed.swap_cost;
        if best.as_ref().is_none_or(|(b, _, _)| estimate < *b) {
            best = Some((estimate, routed.instructions, routed.final_layout));
        }
    }
    best
}

/// The cheapest network of `window` placed by `at` over the pipeline's
/// trials (`network_trials`) and both endings of `synthesize_on`, ranked as
/// `networks_on_chip` ranks them, with where each logical qubit ends. On a
/// chip of more than [`REGIONS_ABOVE`] qubits, synthesized on the region
/// around `at` (as [`on_regions`]); the windows are still routed on the
/// whole chip, which routing a window on the region would give up (with
/// both on the region, the 16-qubit QAOA with CZ kept 226 CZs, against 217
/// routed whole and without networks).
fn window_network(
    window: &[Instruction],
    at: &[usize],
    graph: &CouplingGraph,
    options: &SabreOptions,
    trees: Option<&TreeCosts>,
) -> Option<(usize, Vec<Instruction>, Vec<usize>)> {
    if graph.qubits() > REGIONS_ABOVE {
        let region = Region::around(graph, at, at.len() + REGION_MARGIN, MAX_QUBITS)?;
        let local: Vec<usize> = at.iter().map(|&p| region.index(p)).collect();
        let trees = TreeCosts::new(&region.graph);
        let (estimate, instructions, ends) =
            window_network_on(window, &local, &region.graph, options, trees.as_ref())?;
        let instructions = instructions
            .iter()
            .map(|i| i.relabel(&region.qubits))
            .collect();
        let ends = ends.into_iter().map(|r| region.qubits[r]).collect();
        return Some((estimate, instructions, ends));
    }
    window_network_on(window, at, graph, options, trees)
}

/// [`window_network`] on all of `graph`.
fn window_network_on(
    window: &[Instruction],
    at: &[usize],
    graph: &CouplingGraph,
    options: &SabreOptions,
    trees: Option<&TreeCosts>,
) -> Option<(usize, Vec<Instruction>, Vec<usize>)> {
    let placed: Vec<Instruction> = window.iter().map(|i| i.relabel(at)).collect();
    let mut best: Option<(usize, Vec<Instruction>, Vec<usize>)> = None;
    for (seed, penalty) in network_trials() {
        let Some(networks) = synthesize_on(&placed, graph, seed, penalty, trees) else {
            continue;
        };
        for (network, wires) in networks {
            let Some((estimate, instructions, ends)) =
                cleaned_and_routed(network, &wires, graph, options)
            else {
                continue;
            };
            if best.as_ref().is_none_or(|(b, _, _)| estimate < *b) {
                let ends = at.iter().map(|&p| ends[p]).collect();
                best = Some((estimate, instructions, ends));
            }
        }
    }
    best
}

/// The pipeline on physical qubits: no relabelling, every pass keeps the
/// pairs, repeated while it shrinks the circuit (for CZ-like devices); then
/// gates turned around where the couplings have a direction.
fn on_physical_qubits(
    physical: &[Instruction],
    native: &[String],
    device: &Device,
    cache: &SynthesisCache,
) -> Result<Vec<Instruction>, String> {
    let mut out = on_the_same_pairs(physical, native, cache)?;
    if device.directed {
        let allowed: HashSet<(usize, usize)> = device.edges.iter().copied().collect();
        out = turn_around(out, &allowed, native);
    }
    Ok(out)
}

/// Rewrite two-qubit gates on `(b, a)` where only `(a, b)` is allowed as
/// single-qubit gates around the gate on `(a, b)`, found from the KAK
/// decompositions of the gate both ways round, then merge the runs.
pub(crate) fn turn_around(
    instructions: Vec<Instruction>,
    allowed: &HashSet<(usize, usize)>,
    native: &[String],
) -> Vec<Instruction> {
    let lowering = Lowering::new(native.iter().cloned());
    let mut out = Vec::with_capacity(instructions.len());
    for inst in instructions {
        let reversible = inst.is_gate() && inst.qubits.len() == 2;
        let (b, a) = match inst.qubits.as_slice() {
            &[b, a] if reversible && !allowed.contains(&(b, a)) && allowed.contains(&(a, b)) => {
                (b, a)
            }
            _ => {
                out.push(inst);
                continue;
            }
        };
        match reversal(&inst.name, &inst.params) {
            Some([before_a, before_b, after_a, after_b]) => {
                for (q, m) in [(a, before_a), (b, before_b)] {
                    out.extend(lowering.one_qubit(&m, q).unwrap_or_default());
                }
                out.push(Instruction::gate(&inst.name, [a, b], inst.params.clone()));
                for (q, m) in [(a, after_a), (b, after_b)] {
                    out.extend(lowering.one_qubit(&m, q).unwrap_or_default());
                }
            }
            None => out.push(inst),
        }
    }
    merge_single_qubit_runs(out, &lowering.native, &lowering.bases_1q)
}

/// Single-qubit gates `[before_a, before_b, after_a, after_b]` with
/// g on (b, a) = (after_a ⊗ after_b) · g on (a, b) · (before_a ⊗ before_b),
/// `a` the first factor; None if the gate is unknown.
fn reversal(name: &str, params: &[f64]) -> Option<[M2; 4]> {
    let forward = matrix_2q(name, params)?;
    let swap = matrix_2q("swap", &[])?;
    let reversed = swap * forward * swap;
    let (f, r) = (kak(&forward), kak(&reversed));
    // forward ∝ (fa1 ⊗ fa0) C (fb1 ⊗ fb0), reversed ∝ (ra1 ⊗ ra0) C (rb1 ⊗ rb0).
    let out = [
        f.b1.adjoint() * r.b1,
        f.b0.adjoint() * r.b0,
        r.a1 * f.a1.adjoint(),
        r.a0 * f.a0.adjoint(),
    ];
    let rebuilt = kron(&out[2], &out[3]) * forward * kron(&out[0], &out[1]);
    equal_up_to_phase4(&rebuilt, &reversed, 1e-9).then_some(out)
}

/// A connected part of a chip: `qubits[r]` is the chip's qubit for the
/// part's qubit `r` (in the chip's order), and `graph` couples the part's
/// qubits as the chip couples theirs.
struct Region {
    qubits: Vec<usize>,
    graph: CouplingGraph,
}

impl Region {
    /// The qubits of `layout`, joined by shortest paths where they are
    /// apart, and then the nearest others, breadth first from those (each
    /// qubit's neighbours in the chip's order), up to `size` qubits in all;
    /// None if that takes more than `limit`.
    fn around(
        graph: &CouplingGraph,
        layout: &[usize],
        size: usize,
        limit: usize,
    ) -> Option<Region> {
        let n = graph.qubits();
        let mut inside = vec![false; n];
        let mut frontier: Vec<usize> = Vec::new();
        for &p in layout {
            if !inside[p] {
                inside[p] = true;
                frontier.push(p);
            }
        }
        let &first = layout.first()?;
        // While some of the layout's qubits are apart from the first one's
        // part, the shortest path from that part to the nearest of them.
        loop {
            let mut part = vec![false; n];
            part[first] = true;
            let mut queue = std::collections::VecDeque::from([first]);
            while let Some(p) = queue.pop_front() {
                for &q in graph.neighbours(p) {
                    if inside[q] && !part[q] {
                        part[q] = true;
                        queue.push_back(q);
                    }
                }
            }
            if layout.iter().all(|&p| part[p]) {
                break;
            }
            let mut previous = vec![usize::MAX; n];
            let mut queue: std::collections::VecDeque<usize> =
                (0..n).filter(|&p| part[p]).collect();
            let mut reached = None;
            'search: while let Some(p) = queue.pop_front() {
                for &q in graph.neighbours(p) {
                    if !part[q] && previous[q] == usize::MAX {
                        previous[q] = p;
                        if inside[q] {
                            reached = Some(q);
                            break 'search;
                        }
                        queue.push_back(q);
                    }
                }
            }
            // The chip is connected, so the search reaches the rest.
            let mut p = previous[reached?];
            while !part[p] {
                inside[p] = true;
                frontier.push(p);
                p = previous[p];
            }
        }
        let mut count = frontier.len();
        while count < size.min(n) && !frontier.is_empty() {
            let mut next = Vec::new();
            'layer: for &p in &frontier {
                for &q in graph.neighbours(p) {
                    if count >= size {
                        break 'layer;
                    }
                    if !inside[q] {
                        inside[q] = true;
                        next.push(q);
                        count += 1;
                    }
                }
            }
            frontier = next;
        }
        if count > limit {
            return None;
        }
        Region::of(graph, &inside)
    }

    /// The qubits marked `inside`, if the chip's couplings among them
    /// connect them all.
    fn of(graph: &CouplingGraph, inside: &[bool]) -> Option<Region> {
        let qubits: Vec<usize> = (0..inside.len()).filter(|&p| inside[p]).collect();
        let mut index = vec![usize::MAX; inside.len()];
        for (r, &p) in qubits.iter().enumerate() {
            index[p] = r;
        }
        let edges: Vec<(usize, usize)> = graph
            .edges()
            .iter()
            .filter(|&&(a, b)| inside[a] && inside[b])
            .map(|&(a, b)| (index[a], index[b]))
            .collect();
        let graph = CouplingGraph::new(qubits.len(), &edges).ok()?;
        Some(Region { qubits, graph })
    }

    /// The part's qubit for chip qubit `p`, which must be in it.
    fn index(&self, p: usize) -> usize {
        self.qubits
            .binary_search(&p)
            .expect("a qubit of the region")
    }

    /// `circuit`, on the part's qubits, put back on the chip's.
    fn lift(&self, circuit: DeviceCircuit) -> DeviceCircuit {
        let on_chip = |layout: Vec<usize>| layout.into_iter().map(|r| self.qubits[r]).collect();
        DeviceCircuit {
            instructions: circuit
                .instructions
                .iter()
                .map(|i| i.relabel(&self.qubits))
                .collect(),
            initial_layout: on_chip(circuit.initial_layout),
            final_layout: on_chip(circuit.final_layout),
        }
    }
}

/// Chips of more qubits than this get their Pauli networks in regions
/// ([`on_regions`], [`window_network`]): the networks' Pauli strings are
/// bitsets of [`MAX_QUBITS`] qubits, and without regions a chip beyond them
/// had none (IBM's 156-qubit Heron machines).
const REGIONS_ABOVE: usize = MAX_QUBITS;

/// Qubits a region has beyond the circuit's: a few spare qubits leave the
/// network's placement room to move. Over the 32 benchmark circuits on
/// `heavy_hex(8, 16)` (156 qubits), regions of 2, 4 and 6 more left 4193,
/// 4226 and 4177 CZs (4352, 4342 and 4327 CXs), against 4742 (4982)
/// without networks; twice the circuit's qubits, more time and no fewer
/// (the 16-qubit Hamiltonian with CZ, 1064 → 1060 CZs, 5.9 → 9.7 s). Up
/// to 16 qubits, 4 more keep the region within the dense table of
/// spanning-tree costs (`TreeCosts`, 20 qubits).
const REGION_MARGIN: usize = 4;

/// `synthesize(layouts, graph)`, the candidates synthesized on the chip's
/// pairs from `layouts` (`networks_on_chip`), on all of `graph`; on a chip
/// of more than [`REGIONS_ABOVE`] qubits, on the region around each layout
/// instead ([`Region::around`], [`REGION_MARGIN`] qubits more than the
/// circuit's), layouts with the same region together, and put back on the
/// chip's qubits. A network in a region is still a candidate like any
/// other: the routed ones stay, and the cheapest is kept.
///
/// On IBM's 156-qubit layout (`heavy_hex(8, 16)`), the 8-qubit benchmark
/// Hamiltonian went from 317 CZs (no network: the chip is beyond the
/// bitsets) to 179, and the 16-qubit one from 1336 to 1064.
fn on_regions(
    layouts: &[Vec<usize>],
    logical: usize,
    graph: &CouplingGraph,
    synthesize: impl Fn(&[Vec<usize>], &CouplingGraph) -> Vec<DeviceCircuit>,
) -> Vec<DeviceCircuit> {
    if graph.qubits() <= REGIONS_ABOVE {
        return synthesize(layouts, graph);
    }
    let size = logical + REGION_MARGIN;
    let mut groups: Vec<(Region, Vec<Vec<usize>>)> = Vec::new();
    for layout in layouts {
        let used = &layout[..logical];
        let Some(region) = Region::around(graph, used, size, MAX_QUBITS) else {
            continue;
        };
        let local: Vec<usize> = layout
            .iter()
            .take(logical)
            .map(|&p| region.index(p))
            .collect();
        match groups.iter_mut().find(|(r, _)| r.qubits == region.qubits) {
            Some((_, layouts)) => layouts.push(local),
            None => groups.push((region, vec![local])),
        }
    }
    groups
        .iter()
        .flat_map(|(region, layouts)| {
            synthesize(layouts, &region.graph)
                .into_iter()
                .map(|c| region.lift(c))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::{Rng, circuit_unitary, dense_equal_up_to_phase};

    const INPUT: [&str; 8] = ["h", "t", "rz", "sx", "cx", "cz", "swap", "rzz"];

    fn random_circuit(rng: &mut Rng, n: usize, length: usize) -> Vec<Instruction> {
        (0..length)
            .map(|_| {
                let name = INPUT[rng.below(INPUT.len())];
                let a = rng.below(n);
                let b = (a + 1 + rng.below(n - 1)) % n;
                match name {
                    "cx" | "cz" | "swap" => Instruction::gate(name, [a, b], []),
                    "rzz" => Instruction::gate(name, [a, b], [rng.range(-3.0, 3.0)]),
                    "rz" => Instruction::gate(name, [a], [rng.range(-3.0, 3.0)]),
                    _ => Instruction::gate(name, [a], []),
                }
            })
            .collect()
    }

    /// `circuit` followed by SWAPs that move each state from `from[x]` to `x`.
    fn moved_back(mut circuit: Vec<Instruction>, from: &[usize]) -> Vec<Instruction> {
        let mut at = from.to_vec(); // at[x]: where the state for x is now
        for x in 0..at.len() {
            let w = at[x];
            if w != x {
                circuit.push(Instruction::gate("swap", [w, x], []));
                let y = at.iter().position(|&v| v == x).expect("a permutation");
                at[y] = w;
                at[x] = x;
            }
        }
        circuit
    }

    fn check(directed: bool, native: &[&str]) {
        check_with(directed, native, &SabreOptions::default());
    }

    fn check_with(directed: bool, native: &[&str], options: &SabreOptions) {
        let n = 5;
        let edges: Vec<(usize, usize)> = (0..n - 1).map(|i| (i, i + 1)).collect();
        let device = Device {
            qubits: n,
            edges: &edges,
            directed,
        };
        let native: Vec<String> = native.iter().map(|g| g.to_string()).collect();
        let mut rng = Rng::new(31);
        for _ in 0..20 {
            let circuit = random_circuit(&mut rng, n, 30);
            let out =
                compile_for_device(circuit.clone(), native.clone(), &device, options).unwrap();
            for inst in out.instructions.iter().filter(|i| i.qubits.len() == 2) {
                let pair = (inst.qubits[0], inst.qubits[1]);
                assert!(
                    edges.contains(&pair) || (!directed && edges.contains(&(pair.1, pair.0))),
                    "{inst:?} is not on an allowed pair"
                );
                assert!(native.iter().any(|g| inst.name == *g));
            }
            for inst in &out.instructions {
                assert!(
                    native.iter().any(|g| inst.name == *g),
                    "{inst:?} is not native"
                );
            }
            // The input placed by the initial layout equals the output with
            // every state moved back from the final layout to the initial one.
            let placed: Vec<Instruction> = circuit
                .iter()
                .map(|i| i.relabel(&out.initial_layout))
                .collect();
            let mut from = vec![0; n];
            for q in 0..n {
                from[out.initial_layout[q]] = out.final_layout[q];
            }
            assert!(dense_equal_up_to_phase(
                &circuit_unitary(&moved_back(out.instructions.clone(), &from), n),
                &circuit_unitary(&placed, n),
                1e-7
            ));
        }
    }

    #[test]
    fn routed_circuits_agree_up_to_their_layouts() {
        check(false, &["rz", "sx", "x", "cx"]);
        check(false, &["rz", "sx", "x", "cz"]);
        // Phased X rotations, with and without a Z gate (IQM's {r, cz}).
        check(false, &["r", "cz"]);
        check(false, &["rz", "r", "cz"]);
        // With the device options: the wide search, and the usual routing
        // optimized beside it.
        let options = SabreOptions {
            trials: 4,
            ..routing_options()
        };
        check_with(false, &["rz", "sx", "x", "cx"], &options);
        check_with(true, &["rz", "sx", "x", "cz"], &options);
    }

    #[test]
    fn the_wide_search_is_never_worse_than_the_usual_one() {
        // The routing the usual swap trials would have kept is optimized as
        // well, so searching more widely can only make a circuit cheaper.
        let edges = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (1, 6),
            (6, 7),
            (7, 8),
            (3, 8),
        ];
        let device = Device {
            qubits: 9,
            edges: &edges,
            directed: false,
        };
        let mut rng = Rng::new(35);
        let (mut cheaper, mut dearer) = (0, 0);
        for native in [["rz", "sx", "x", "cx"], ["rz", "sx", "x", "cz"]] {
            let native: Vec<String> = native.iter().map(|g| g.to_string()).collect();
            for seed in 0..6 {
                let circuit = random_circuit(&mut rng, 9, 150);
                let wide = SabreOptions {
                    trials: 4,
                    seed,
                    ..routing_options()
                };
                let usual = SabreOptions {
                    swap_trials: USUAL_SWAP_TRIALS,
                    ..wide
                };
                let compile = |options: &SabreOptions| {
                    let out = compile_for_device(circuit.clone(), native.clone(), &device, options);
                    cost(&out.unwrap().instructions)
                };
                let (w, u) = (compile(&wide), compile(&usual));
                assert!(w <= u, "{w:?} > {u:?}");
                cheaper += usize::from(w < u);
                dearer += usize::from(w > u);
            }
        }
        assert!(cheaper > 0 && dearer == 0, "{cheaper} {dearer}");
    }

    #[test]
    fn networks_on_the_chip_are_never_worse_and_keep_the_circuit() {
        // Pauli exponentials on random qubits are the kind of circuit the
        // chip's own networks are for: most get fewer two-qubit gates.
        let cheaper = networks_on_chip_against_routing(41, &WHOLE, &ROUTED, |rng, n| {
            crate::testing::pauli_exponentials(rng, n, 3 * n)
        });
        assert!(cheaper >= 4, "{cheaper}");
    }

    #[test]
    fn small_clifford_t_circuits_get_networks_on_the_chip() {
        // Random layers of CX, H, S and T, as the benchmark's Clifford+T
        // circuits: about one CX per T, which `dense_in_cx` turns down, and
        // which routing on the chip costs about three times over.
        let cheaper = networks_on_chip_against_routing(43, &WHOLE, &ROUTED, |rng, n| {
            let circuit = clifford_t_layers(rng, n, 12);
            assert!(promising_on_chip(&circuit, n, true));
            assert!(!crate::pauli_network::dense_in_cx(&circuit));
            circuit
        });
        assert!(cheaper >= 4, "{cheaper}");
    }

    #[test]
    fn compilations_without_a_windowed_winner_are_the_same_without_windows() {
        // `compile_for_device` leaves the windows out of the aligned
        // compilation when no windowed candidate won the usual one. That is
        // a guess about the aligned compilation, but within one compilation
        // it is exact: the windowed candidates come last, ties keep the
        // first, so if none won, the same circuit wins without them. Both
        // outcomes must occur, or the test says nothing.
        let edges = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (5, 0),
            (1, 6),
            (4, 7),
        ];
        let device = Device {
            qubits: 8,
            edges: &edges,
            directed: false,
        };
        let options = SabreOptions {
            trials: 4,
            ..routing_options()
        };
        let windowed = Chip {
            networks: false,
            windows: &[6, 10],
            compact: true,
        };
        let mut rng = Rng::new(53);
        let (mut won, mut lost) = (0, 0);
        for native in [["rz", "sx", "x", "cx"], ["rz", "sx", "x", "cz"]] {
            let native: Vec<String> = native.iter().map(|g| g.to_string()).collect();
            for k in 0..6 {
                let circuit = clifford_t_layers(&mut rng, 6 + k % 3, 24);
                let compile = |chip: &Chip| {
                    compile_with(
                        &circuit,
                        &native,
                        &device,
                        &options,
                        chip,
                        &SynthesisCache::new(),
                    )
                    .unwrap()
                };
                let with = compile(&windowed);
                let without = compile(&ROUTED);
                assert!(!without.windows_won);
                if with.windows_won {
                    won += 1;
                    assert!(cost(&with.circuit.instructions) < cost(&without.circuit.instructions));
                } else {
                    lost += 1;
                    assert_eq!(with.circuit, without.circuit);
                }
            }
        }
        assert!(won > 0 && lost > 0, "{won} won, {lost} lost");
    }

    /// Only the networks of whole circuits on the chip.
    const WHOLE: Chip = Chip {
        networks: true,
        windows: &[],
        compact: true,
    };

    /// Nothing synthesized on the chip: routing alone.
    const ROUTED: Chip = Chip {
        networks: false,
        windows: &[],
        compact: true,
    };

    #[test]
    fn windowed_circuits_are_never_worse_and_keep_the_circuit() {
        // Deeper Clifford+T layers in windows of a few CXs, so that each
        // circuit has several windows on the small chip of the tests, and
        // windows routed and synthesized follow each other. On so few
        // qubits the network of the whole circuit is the one to beat, and
        // usually wins; the windows are compared with routing alone here.
        let windowed = Chip {
            networks: false,
            windows: &[6, 10],
            compact: true,
        };
        let cheaper = networks_on_chip_against_routing(47, &windowed, &ROUTED, |rng, n| {
            clifford_t_layers(rng, n, 24)
        });
        assert!(cheaper >= 4, "{cheaper}");
    }

    #[test]
    fn windows_hold_the_circuit_in_order() {
        let mut rng = Rng::new(53);
        let circuit = clifford_t_layers(&mut rng, 7, 20);
        let two_qubit = |w: &[Instruction]| w.iter().filter(|i| i.qubits.len() == 2).count();
        for width in [1, 3, 8, 1000] {
            let windows = windows(&circuit, width);
            assert_eq!(windows.concat(), circuit);
            assert!(windows.iter().all(|w| two_qubit(w) <= width));
            // Every window but the last is full, and each starts with its
            // first two-qubit gate (the single-qubit gates before it belong
            // to the window before).
            for w in &windows[..windows.len() - 1] {
                assert_eq!(two_qubit(w), width);
            }
            for w in &windows[1..] {
                assert_eq!(w[0].qubits.len(), 2);
            }
        }
    }

    /// `layers` random layers of CX, H, S and T on `n` qubits, as the
    /// benchmark's Clifford+T circuits.
    fn clifford_t_layers(rng: &mut Rng, n: usize, layers: usize) -> Vec<Instruction> {
        {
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
    }

    /// Compiles eight circuits of `circuits` (6–8 qubits, CX and CZ) onto a
    /// heavy-hex cell `with` and `without` some of what is synthesized on the
    /// chip, checks that `with` is never worse and that every output is on
    /// the chip's pairs and equals its input, and returns how many got fewer
    /// two-qubit gates `with`.
    fn networks_on_chip_against_routing(
        seed: u64,
        with: &Chip,
        without: &Chip,
        circuits: impl Fn(&mut Rng, usize) -> Vec<Instruction>,
    ) -> usize {
        // A heavy-hex cell (a ring of 6) with two tails: degree 3 at most.
        let edges = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (5, 0),
            (1, 6),
            (4, 7),
        ];
        let device = Device {
            qubits: 8,
            edges: &edges,
            directed: false,
        };
        let options = SabreOptions {
            trials: 4,
            ..routing_options()
        };
        let mut rng = Rng::new(seed);
        let mut cheaper = 0;
        for native in [["rz", "sx", "x", "cx"], ["rz", "sx", "x", "cz"]] {
            let native: Vec<String> = native.iter().map(|g| g.to_string()).collect();
            for k in 0..4 {
                let n = 6 + k % 3;
                let circuit = circuits(&mut rng, n);
                let compile = |chip: &Chip| {
                    compile_with(
                        &circuit,
                        &native,
                        &device,
                        &options,
                        chip,
                        &SynthesisCache::new(),
                    )
                    .unwrap()
                    .circuit
                };
                let (with, without) = (compile(with), compile(without));
                let (w, wo) = (cost(&with.instructions), cost(&without.instructions));
                assert!(w <= wo, "{w:?} > {wo:?}");
                cheaper += usize::from(w.0 < wo.0);
                for inst in with.instructions.iter().filter(|i| i.qubits.len() == 2) {
                    let (a, b) = (inst.qubits[0], inst.qubits[1]);
                    assert!(
                        edges.contains(&(a, b)) || edges.contains(&(b, a)),
                        "{inst:?}"
                    );
                }
                // The input placed by the initial layout equals the output
                // with every state moved back to where it started.
                let placed: Vec<Instruction> = circuit
                    .iter()
                    .map(|i| i.relabel(&with.initial_layout))
                    .collect();
                let mut from: Vec<usize> = (0..device.qubits).collect();
                let mut used = vec![false; device.qubits];
                for q in 0..n {
                    from[with.initial_layout[q]] = with.final_layout[q];
                    used[with.final_layout[q]] = true;
                }
                // Qubits the circuit does not use start in |0⟩ and may be
                // left anywhere; give them the free places in order.
                let mut free = (0..device.qubits).filter(|&p| !used[p]);
                for p in 0..device.qubits {
                    if !with.initial_layout[..n].contains(&p) {
                        from[p] = free.next().expect("a free qubit");
                    }
                }
                assert!(dense_equal_up_to_phase(
                    &circuit_unitary(&moved_back(with.instructions.clone(), &from), 8),
                    &circuit_unitary(&placed, 8),
                    1e-7
                ));
            }
        }
        cheaper
    }

    #[test]
    fn directed_devices_get_gates_their_way_round() {
        check(true, &["rz", "sx", "x", "cx"]);
        check(true, &["rz", "sx", "x", "ecr"]);
    }

    #[test]
    fn measurements_are_put_back_where_the_states_end() {
        // A line of five qubits, and a circuit of Pauli exponentials measured
        // at the end: compiled as the unmeasured circuit is, the measurements
        // on the physical qubits that hold the states.
        let edges = [(0, 1), (1, 2), (2, 3), (3, 4)];
        let device = Device {
            qubits: 5,
            edges: &edges,
            directed: false,
        };
        let native: Vec<String> = ["rz", "sx", "x", "cx"].map(String::from).to_vec();
        let mut rng = Rng::new(37);
        let n = 4;
        for _ in 0..4 {
            // Every qubit in the body, so that the layout places each.
            let mut circuit: Vec<Instruction> =
                (0..n).map(|q| Instruction::gate("h", [q], [])).collect();
            circuit.extend(crate::testing::pauli_exponentials(&mut rng, n, 5));
            let mut measured = circuit.clone();
            measured.extend((0..n).map(|q| Instruction {
                name: "measure".into(),
                qubits: [q].into(),
                params: [].into(),
                clbits: vec![n - 1 - q],
            }));
            let options = SabreOptions::default();
            let plain = compile_for_device(circuit, native.clone(), &device, &options).unwrap();
            let out = compile_for_device(measured, native.clone(), &device, &options).unwrap();
            let (gates, reads): (Vec<_>, Vec<_>) = out
                .instructions
                .iter()
                .cloned()
                .partition(|i| i.name != "measure");
            assert_eq!(gates, plain.instructions);
            assert_eq!(out.final_layout, plain.final_layout);
            for (q, m) in reads.iter().enumerate() {
                assert_eq!((m.qubits[0], m.clbits[0]), (out.final_layout[q], n - 1 - q));
            }
        }
    }

    #[test]
    fn routed_circuits_keep_their_layout() {
        let edges = [(0, 1), (1, 2)];
        let device = Device {
            qubits: 3,
            edges: &edges,
            directed: false,
        };
        let circuit = vec![
            Instruction::gate("cx", [0, 1], []),
            Instruction::gate("cx", [2, 1], []),
        ];
        let native = ["rz", "sx", "x", "cx"].map(String::from);
        let out = compile_for_device(circuit, native, &device, &SabreOptions::default()).unwrap();
        assert_eq!(
            (out.initial_layout, out.final_layout),
            (vec![0, 1, 2], vec![0, 1, 2])
        );
        assert_eq!(out.instructions.len(), 2);
    }

    /// A 12 × 12 grid: more qubits than the Pauli networks' bitsets hold
    /// ([`MAX_QUBITS`]).
    fn large_grid() -> Vec<(usize, usize)> {
        CouplingGraph::grid(12, 12).edges().to_vec()
    }

    /// Checks that `out`, on a chip's qubits, is `circuit` (on `n` logical
    /// qubits) placed by `out`'s initial layout, with each state left where
    /// its final layout says, on just the qubits either uses.
    fn agrees_on_the_qubits_it_uses(circuit: &[Instruction], n: usize, out: &DeviceCircuit) {
        let mut used: Vec<usize> = out
            .instructions
            .iter()
            .flat_map(|i| i.qubits.iter().copied())
            .chain(out.initial_layout[..n].iter().copied())
            .chain(out.final_layout[..n].iter().copied())
            .collect();
        used.sort_unstable();
        used.dedup();
        let k = used.len();
        assert!(k <= 12, "{k} qubits used");
        let size = used.last().map_or(0, |&p| p + 1);
        let mut index = vec![usize::MAX; size];
        for (r, &p) in used.iter().enumerate() {
            index[p] = r;
        }
        let instructions: Vec<Instruction> =
            out.instructions.iter().map(|i| i.relabel(&index)).collect();
        let start: Vec<usize> = out.initial_layout[..n].iter().map(|&p| index[p]).collect();
        let end: Vec<usize> = out.final_layout[..n].iter().map(|&p| index[p]).collect();
        let placed: Vec<Instruction> = circuit.iter().map(|i| i.relabel(&start)).collect();
        let mut from: Vec<usize> = (0..k).collect();
        let mut taken = vec![false; k];
        for q in 0..n {
            from[start[q]] = end[q];
            taken[end[q]] = true;
        }
        // Qubits the circuit does not use start in |0⟩ and may be left
        // anywhere, in any order: give them the free places in order, and
        // compare only the columns where they start in |0⟩.
        let mut free = (0..k).filter(|&p| !taken[p]);
        for p in 0..k {
            if !start.contains(&p) {
                from[p] = free.next().expect("a free qubit");
            }
        }
        let spare: usize = (0..k)
            .filter(|p| !start.contains(p))
            .map(|p| 1 << (k - 1 - p))
            .sum();
        let columns = |u: Vec<Vec<_>>| -> Vec<Vec<_>> {
            u.into_iter()
                .map(|row| {
                    row.into_iter()
                        .enumerate()
                        .filter(|(j, _)| j & spare == 0)
                        .map(|(_, x)| x)
                        .collect()
                })
                .collect()
        };
        assert!(dense_equal_up_to_phase(
            &columns(circuit_unitary(&moved_back(instructions, &from), k)),
            &columns(circuit_unitary(&placed, k)),
            1e-7
        ));
    }

    #[test]
    fn regions_hold_their_layout_and_are_connected() {
        let graph = CouplingGraph::grid(12, 12);
        let mut rng = Rng::new(51);
        for _ in 0..60 {
            let k = 1 + rng.below(6);
            let mut layout: Vec<usize> = Vec::new();
            // Near one another, or anywhere on the chip.
            let near = rng.below(2) == 0;
            while layout.len() < k {
                let p = if near {
                    52 + rng.below(30)
                } else {
                    rng.below(144)
                };
                if !layout.contains(&p) {
                    layout.push(p);
                }
            }
            let size = k + rng.below(6);
            let region = Region::around(&graph, &layout, size, MAX_QUBITS).unwrap();
            let r = region.qubits.len();
            assert!(r >= size && r <= MAX_QUBITS);
            assert!(region.qubits.windows(2).all(|w| w[0] < w[1]));
            for &p in &layout {
                assert_eq!(region.qubits[region.index(p)], p);
            }
            // `CouplingGraph::new` checked it connected; its couplings are
            // the chip's.
            for a in 0..r {
                for b in 0..r {
                    assert_eq!(
                        region.graph.coupled(a, b),
                        graph.coupled(region.qubits[a], region.qubits[b])
                    );
                }
            }
        }
        // Qubits next to one another get exactly `size`, the nearest first.
        let region = Region::around(&graph, &[0, 1, 13], 5, MAX_QUBITS).unwrap();
        assert_eq!(region.qubits.len(), 5);
        assert!(region.qubits.iter().all(|&p| graph.distance(p, 0) <= 2));
        // Opposite corners connect through a shortest path (23 qubits).
        let region = Region::around(&graph, &[0, 143], 2, MAX_QUBITS).unwrap();
        assert_eq!(region.qubits.len(), 23);
        assert!(Region::around(&graph, &[0, 143], 2, 22).is_none());
    }

    #[test]
    fn networks_on_a_chip_beyond_the_bitsets_are_synthesized_in_regions() {
        // Before regions, a chip of more than 128 qubits had no networks
        // at all (`synthesize_on` and `placement` need its qubits in a
        // bitset): on IBM's 156-qubit Heron, the 8-qubit benchmark
        // Hamiltonian kept 317 CZs, against 186 on a region of 16 qubits.
        let edges = large_grid();
        let graph = CouplingGraph::new(144, &edges).unwrap();
        let options = SabreOptions {
            trials: 4,
            ..routing_options()
        };
        let mut rng = Rng::new(53);
        let (mut networks, mut windows) = (0, 0);
        for native in [["rz", "sx", "x", "cx"], ["rz", "sx", "x", "cz"]] {
            let native: Vec<String> = native.iter().map(|g| g.to_string()).collect();
            for _ in 0..3 {
                let n = 5;
                let circuit = random_circuit(&mut rng, n, 24);
                let Some(lowered) = lowered_to_cx(&circuit, &native) else {
                    continue;
                };
                // Together, and apart (joined through 61, 72 and 85).
                let layouts = vec![vec![65, 66, 67, 78, 79], vec![60, 62, 84, 86, 63]];
                assert!(networks_on_chip(&lowered, n, &layouts, &graph, &options).is_empty());
                let found = on_regions(&layouts, n, &graph, |layouts, graph| {
                    networks_on_chip(&lowered, n, layouts, graph, &options)
                });
                for out in &found {
                    for inst in out.instructions.iter().filter(|i| i.qubits.len() == 2) {
                        assert!(graph.coupled(inst.qubits[0], inst.qubits[1]), "{inst:?}");
                    }
                    agrees_on_the_qubits_it_uses(&lowered, n, out);
                }
                networks += found.len();
                // A window synthesized as a network around where its
                // qubits are, on the chip's qubits.
                let at = &layouts[0];
                if let Some((_, instructions, ends)) =
                    window_network(&lowered, at, &graph, &options, None)
                {
                    let out = DeviceCircuit {
                        instructions,
                        initial_layout: at.clone(),
                        final_layout: ends,
                    };
                    agrees_on_the_qubits_it_uses(&lowered, n, &out);
                    windows += 1;
                }
            }
        }
        assert!(networks > 0 && windows > 0, "{networks} {windows}");
    }

    #[test]
    fn circuits_on_a_chip_beyond_the_bitsets_agree_up_to_their_layouts() {
        let edges = large_grid();
        let device = Device {
            qubits: 144,
            edges: &edges,
            directed: false,
        };
        let options = SabreOptions {
            trials: 4,
            ..routing_options()
        };
        let mut rng = Rng::new(55);
        for native in [["rz", "sx", "x", "cx"], ["rz", "sx", "x", "cz"]] {
            let native: Vec<String> = native.iter().map(|g| g.to_string()).collect();
            for _ in 0..3 {
                let n = 5;
                let circuit = random_circuit(&mut rng, n, 30);
                let out =
                    compile_for_device(circuit.clone(), native.clone(), &device, &options).unwrap();
                for inst in &out.instructions {
                    assert!(native.iter().any(|g| inst.name == *g), "{inst:?}");
                    if inst.qubits.len() == 2 {
                        let (a, b) = (inst.qubits[0], inst.qubits[1]);
                        assert!(
                            edges.contains(&(a, b)) || edges.contains(&(b, a)),
                            "{inst:?}"
                        );
                    }
                }
                agrees_on_the_qubits_it_uses(&circuit, n, &out);
            }
        }
    }

    #[test]
    fn compact_starts_on_a_large_chip_are_never_worse() {
        // Random starts spread a small circuit over a chip many times its
        // size; the candidates from compact starts come after the others
        // and are ranked apart, so they can only add a cheaper result. A
        // 12 × 12 grid is beyond the bitsets (every network in a region),
        // an 8 × 8 grid within them (`COMPACT_WHOLE_CHIP_UP_TO`).
        for side in [12, 8] {
            compact_starts_are_never_worse_on(side);
        }
    }

    fn compact_starts_are_never_worse_on(side: usize) {
        let qubits = side * side;
        let graph = CouplingGraph::grid(side, side);
        let edges = graph.edges().to_vec();
        let device = Device {
            qubits,
            edges: &edges,
            directed: false,
        };
        let options = SabreOptions {
            trials: 4,
            ..routing_options()
        };
        let without = Chip {
            compact: false,
            ..Chip::USUAL
        };
        let mut rng = Rng::new(61 + side as u64);
        let mut cheaper = 0;
        for native in [["rz", "sx", "x", "cx"], ["rz", "sx", "x", "cz"]] {
            let native: Vec<String> = native.iter().map(|g| g.to_string()).collect();
            for n in [6, 7, 8] {
                let circuit = random_circuit(&mut rng, n, 40);
                let compile = |chip: &Chip| {
                    compile_with(
                        &circuit,
                        &native,
                        &device,
                        &options,
                        chip,
                        &SynthesisCache::new(),
                    )
                    .unwrap()
                    .circuit
                };
                let (with, before) = (compile(&Chip::USUAL), compile(&without));
                for inst in with.instructions.iter().filter(|i| i.qubits.len() == 2) {
                    assert!(graph.coupled(inst.qubits[0], inst.qubits[1]), "{inst:?}");
                }
                agrees_on_the_qubits_it_uses(&circuit, n, &with);
                let (a, b) = (cost(&with.instructions), cost(&before.instructions));
                assert!(a <= b, "{a:?} {b:?}");
                cheaper += usize::from(a < b);
            }
        }
        assert!(cheaper > 0, "{side}");
    }
}
