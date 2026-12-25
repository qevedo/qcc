//! SWAP elision: remove SWAP gates by relabelling the qubits of everything
//! that follows them, as Qiskit's `ElidePermutations` does.
//!
//! A SWAP costs three CNOTs; relabelling costs nothing, but leaves the
//! qubits' states on other wires at the end. That cannot be observed when
//! each moved state is measured last, and is otherwise the caller's to
//! accept: `wires` says where each state ends.

use crate::ir::Instruction;

/// Remove the SWAP gates of `instructions`, on `qubits` qubits, relabelling
/// what follows each. Returns the instructions and `wires`: qubit `q`'s state
/// ends on wire `wires[q]`.
pub fn elide_swaps(
    instructions: Vec<Instruction>,
    qubits: usize,
) -> (Vec<Instruction>, Vec<usize>) {
    let qubits = instructions
        .iter()
        .flat_map(|i| i.qubits.iter().map(|&q| q + 1))
        .fold(qubits, usize::max);
    // The wire that holds each qubit's state.
    let mut wires: Vec<usize> = (0..qubits).collect();
    let mut out = Vec::with_capacity(instructions.len());
    for inst in instructions {
        match inst.qubits.as_slice() {
            &[a, b] if inst.name == "swap" && inst.is_gate() => wires.swap(a, b),
            _ => out.push(inst.relabel(&wires)),
        }
    }
    (out, wires)
}

/// Whether the relabelling `wires` cannot be observed: every wire that ends
/// up holding another qubit's state is measured last (barriers aside).
pub fn measured_out(instructions: &[Instruction], wires: &[usize]) -> bool {
    let mut last: Vec<Option<&str>> = vec![None; wires.len()];
    for inst in instructions.iter().filter(|i| i.name != "barrier") {
        for &q in &inst.qubits {
            last[q] = Some(inst.name.as_str());
        }
    }
    wires
        .iter()
        .enumerate()
        .all(|(q, &w)| w == q || last[w] == Some("measure"))
}

/// The circuit's final measurements, apart from the rest: `(body,
/// measurements)` when it has some and each comes after everything else on
/// its qubit and on its bit (barriers aside), None otherwise.
///
/// A measurement stops the passes that read the whole circuit at once: the
/// 8-qubit Hamiltonian of the compilation benchmark, measured, kept 189
/// CXs all to all, against 101 without its measurements, because a
/// measured circuit is no circuit of Pauli exponentials to
/// [`of_exponentials`](crate::pauli_network::of_exponentials). Compiled
/// without them, the body may end with its states on any wires, as it
/// would have with them; the measurements then follow the states
/// ([`measured_where_they_end`]).
///
/// Barriers after which their qubits only wait for the measurements are
/// left out of the body too: left at its end, they would keep gates from
/// it (a random circuit, measured, 28 CXs with them, 15 without, in the
/// Python pass that does the same for `keep="counts"`). A barrier that
/// spans measured qubits and later gates stays.
pub fn final_measurements(
    instructions: &[Instruction],
) -> Option<(Vec<Instruction>, Vec<Instruction>)> {
    let mut body = Vec::with_capacity(instructions.len());
    let mut measurements = Vec::new();
    let mut done_qubits: Vec<usize> = Vec::new();
    let mut done_bits: Vec<usize> = Vec::new();
    for inst in instructions {
        let after = |inst: &Instruction| {
            inst.qubits.iter().any(|q| done_qubits.contains(q))
                || inst.clbits.iter().any(|c| done_bits.contains(c))
        };
        if inst.name == "measure" {
            if inst.qubits.len() != 1 || inst.clbits.len() != 1 || after(inst) {
                return None;
            }
            done_qubits.push(inst.qubits[0]);
            done_bits.push(inst.clbits[0]);
            measurements.push(inst.clone());
            continue;
        }
        if inst.name != "barrier" && after(inst) {
            return None;
        }
        body.push(inst.clone());
    }
    if measurements.is_empty() {
        return None;
    }
    // From the end: a barrier none of whose qubits has a later gate goes.
    let mut later = vec![
        false;
        body.iter()
            .flat_map(|i| i.qubits.iter().map(|&q| q + 1))
            .max()
            .unwrap_or(0)
    ];
    let mut kept: Vec<Instruction> = Vec::with_capacity(body.len());
    for inst in body.into_iter().rev() {
        if inst.name == "barrier" && !inst.qubits.iter().any(|&q| later[q]) {
            continue;
        }
        for &q in &inst.qubits {
            later[q] = true;
        }
        kept.push(inst);
    }
    kept.reverse();
    Some((kept, measurements))
}

/// `body`, compiled apart from its final `measurements` (see
/// [`final_measurements`]) and leaving qubit `q`'s state on wire
/// `wires[q]`, with each measurement put back on the wire that holds its
/// qubit's state. Returns the whole circuit and `wires`, covering every
/// measured qubit.
pub fn measured_where_they_end(
    mut body: Vec<Instruction>,
    mut wires: Vec<usize>,
    measurements: &[Instruction],
) -> (Vec<Instruction>, Vec<usize>) {
    // A qubit that is only measured has no wire in `wires` yet: it stays.
    let qubits = measurements
        .iter()
        .chain(body.iter())
        .flat_map(|i| i.qubits.iter().map(|&q| q + 1))
        .fold(wires.len(), usize::max);
    let start = wires.len();
    wires.extend(start..qubits);
    body.extend(measurements.iter().map(|m| m.relabel(&wires)));
    (body, wires)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::{Rng, circuit_unitary, dense_equal_up_to_phase};

    fn g(name: &str, qubits: Vec<usize>) -> Instruction {
        Instruction::gate(name, qubits, [])
    }

    fn measure(q: usize) -> Instruction {
        Instruction {
            name: "measure".into(),
            qubits: [q].into(),
            params: [].into(),
            clbits: vec![q],
        }
    }

    fn barrier(qubits: Vec<usize>) -> Instruction {
        Instruction::gate("barrier", qubits, [])
    }

    #[test]
    fn final_measurements_are_split_off() {
        let circuit = vec![
            g("h", vec![0]),
            barrier(vec![0, 1]),
            g("cx", vec![0, 1]),
            barrier(vec![0, 1]),
            measure(1),
            measure(0),
        ];
        let (body, measurements) = final_measurements(&circuit).expect("final");
        // The barrier before the CX stays; the one before the measurements goes.
        assert_eq!(body, circuit[..3].to_vec());
        assert_eq!(measurements, vec![measure(1), measure(0)]);
        // A barrier over a measured qubit and a later gate's stays.
        let spanning = vec![
            g("x", vec![0]),
            barrier(vec![0, 1]),
            measure(0),
            g("h", vec![1]),
        ];
        let (body, _) = final_measurements(&spanning).expect("final");
        assert_eq!(
            body,
            vec![g("x", vec![0]), barrier(vec![0, 1]), g("h", vec![1])]
        );
        // Not final: a gate after a measurement on its qubit, a qubit
        // measured twice, a bit written twice.
        let after = vec![measure(0), g("x", vec![0])];
        let twice = vec![measure(0), measure(0)];
        let mut same_bit = measure(1);
        same_bit.clbits = vec![0];
        let bit_twice = vec![measure(0), same_bit];
        for circuit in [after, twice, bit_twice] {
            assert_eq!(final_measurements(&circuit), None, "{circuit:?}");
        }
        assert_eq!(final_measurements(&[g("x", vec![0])]), None);
    }

    #[test]
    fn measurements_follow_the_states() {
        let (out, wires) = measured_where_they_end(
            vec![g("cx", vec![0, 1])],
            vec![1, 0],
            &[measure(0), measure(1), measure(2)],
        );
        // Qubit 0's state is on wire 1: its measurement reads wire 1 into bit 0.
        let mut on_one = measure(1);
        on_one.clbits = vec![0];
        let mut on_zero = measure(0);
        on_zero.clbits = vec![1];
        assert_eq!(out, vec![g("cx", vec![0, 1]), on_one, on_zero, measure(2)]);
        assert_eq!(wires, vec![1, 0, 2]);
        assert!(measured_out(&out, &wires));
    }

    #[test]
    fn swaps_become_a_relabelling() {
        let circuit = vec![g("h", vec![0]), g("swap", vec![0, 1]), g("cx", vec![1, 2])];
        let (out, wires) = elide_swaps(circuit, 3);
        assert_eq!(out, vec![g("h", vec![0]), g("cx", vec![0, 2])]);
        assert_eq!(wires, vec![1, 0, 2]);
        assert!(!measured_out(&out, &wires));
        let mut measured = out.clone();
        measured.extend([measure(0), measure(1)]);
        assert!(measured_out(&measured, &wires));
    }

    #[test]
    fn random_circuits_agree_up_to_the_permutation() {
        let mut rng = Rng::new(5);
        let names = ["h", "t", "cx", "swap", "swap"];
        for _ in 0..100 {
            let n = 3;
            let circuit: Vec<Instruction> = (0..20)
                .map(|_| {
                    let name = names[rng.below(names.len())];
                    let a = rng.below(n);
                    let b = (a + 1 + rng.below(n - 1)) % n;
                    match name {
                        "cx" | "swap" => g(name, vec![a, b]),
                        _ => g(name, vec![a]),
                    }
                })
                .collect();
            let (mut out, mut wires) = elide_swaps(circuit.clone(), n);
            assert!(out.iter().all(|i| i.name != "swap"));
            // Moving each state back to its own wire restores the unitary.
            for q in 0..n {
                let w = wires[q];
                if w != q {
                    out.push(g("swap", vec![w, q]));
                    let p = wires.iter().position(|&x| x == q).expect("a permutation");
                    wires[p] = w;
                    wires[q] = q;
                }
            }
            assert!(dense_equal_up_to_phase(
                &circuit_unitary(&out, n),
                &circuit_unitary(&circuit, n),
                1e-9
            ));
        }
    }
}
