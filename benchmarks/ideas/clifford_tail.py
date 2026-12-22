"""Idea: the final Clifford gates of a measured circuit, absorbed into the
measurement.

    python benchmarks/ideas/clifford_tail.py

If every qubit is measured at the end, the last Clifford gates C of a
circuit (those with only Clifford gates after them) do not have to run.
Measuring Z on qubit i after C is measuring the Pauli P_i = C† Z_i C before
it, and the P_i commute. Any Clifford U that makes them all diagonal will
do in C's place: then U P_i U† = ± a product of Zs, and bit i of the
original circuit is the parity of some of the new circuit's bits, flipped
or not. That is a few XORs per shot, on the computer that reads the
counts.

A tail of CXs and Xs alone needs no U at all: its P_i are already products
of Zs. For other tails this script takes U from Qiskit's stabilizer-state
synthesis, routes nothing (all to all only), and keeps the tail when U has
no fewer CXs. It works on QCC's own outputs for the benchmark circuits,
checks the exact distribution of every result against QCC's output, and
writes results/clifford_tail.csv. A measurement of what there is to gain,
not the implementation.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.qasm2 import dumps
from qiskit.quantum_info import Clifford, Pauli, Statevector
from qiskit.synthesis import synth_circuit_from_stabilizers

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "compilation"))

from circuits import FAMILIES, build  # noqa: E402

from qevedo.compiler import devices  # noqa: E402
from qevedo.compiler.qiskit import compile as qcc_compile  # noqa: E402

BASIS = ["rz", "sx", "x", "cx"]


def is_clifford(op) -> bool:
    if op.name in ("cx", "x", "sx"):
        return True
    if op.name == "rz":
        quarter = float(op.params[0]) / (np.pi / 2)
        return abs(quarter - round(quarter)) < 1e-9
    return False


def split(circuit: QuantumCircuit) -> tuple[QuantumCircuit, QuantumCircuit]:
    """(body, tail): the tail holds the Clifford gates with only tail gates
    after them on their qubits."""
    index = {bit: i for i, bit in enumerate(circuit.qubits)}
    blocked = [False] * circuit.num_qubits
    in_tail = [False] * len(circuit.data)
    for i in range(len(circuit.data) - 1, -1, -1):
        item = circuit.data[i]
        qubits = [index[q] for q in item.qubits]
        if is_clifford(item.operation) and not any(blocked[q] for q in qubits):
            in_tail[i] = True
        else:
            for q in qubits:
                blocked[q] = True
    body, tail = QuantumCircuit(circuit.num_qubits), QuantumCircuit(circuit.num_qubits)
    for i, item in enumerate(circuit.data):
        (tail if in_tail[i] else body).append(item.operation, [index[q] for q in item.qubits])
    return body, tail


def absorb(tail: QuantumCircuit):
    """(U, rows, flips): run U in the tail's place; bit i of the original
    is then the parity of the new bits in rows[i], flipped if flips[i]."""
    n = tail.num_qubits
    clifford = Clifford(tail)
    measured = []
    for i in range(n):
        label = ["I"] * n
        label[n - 1 - i] = "Z"
        # C† Z_i C
        measured.append(Pauli("".join(label)).evolve(clifford, frame="h"))
    if all(not p.x.any() for p in measured):
        diagonalizer = QuantumCircuit(n)
    else:
        prepare = synth_circuit_from_stabilizers([p.to_label() for p in measured])
        diagonalizer = prepare.inverse()
    u = Clifford(diagonalizer)
    rows, flips = [], []
    for p in measured:
        image = p.evolve(u, frame="s")  # U P U†
        assert not image.x.any(), "the tail's Paulis were not made diagonal"
        rows.append(np.flatnonzero(image.z))
        phase = image.phase % 4
        assert phase in (0, 2)
        flips.append(phase == 2)
    return diagonalizer, rows, flips


def distribution(circuit: QuantumCircuit) -> np.ndarray:
    return Statevector(circuit).probabilities()


def absorbed_distribution(body: QuantumCircuit, u: QuantumCircuit, rows, flips) -> np.ndarray:
    """The original bits' distribution, from the new circuit's."""
    n = body.num_qubits
    new = distribution(body.compose(u))
    outcomes = np.arange(2**n)
    original = np.zeros(2**n, dtype=np.int64)
    for i in range(n):
        parity = np.zeros(2**n, dtype=np.int64)
        for j in rows[i]:
            parity ^= outcomes >> j & 1
        if flips[i]:
            parity ^= 1
        original |= parity << i
    out = np.zeros(2**n)
    np.add.at(out, original, new)
    return out


def cxs(circuit: QuantumCircuit) -> int:
    return circuit.count_ops().get("cx", 0)


def main() -> None:
    rows_out = []
    before = after = 0
    for family in FAMILIES:
        for n in (8, 16):
            circuit, _ = build(family, n)
            compiled = qcc_compile(
                QuantumCircuit.from_qasm_str(dumps(circuit)), devices.all_to_all(n, BASIS)
            )
            flat = QuantumCircuit(n)
            for item in compiled.data:
                flat.append(item.operation, [compiled.find_bit(q).index for q in item.qubits])
            body, tail = split(flat)
            u, rows, flips = absorb(tail)
            if cxs(u) >= cxs(tail) and cxs(tail) > 0:
                kept = cxs(flat)  # no gain: keep the tail
            else:
                kept = cxs(body) + cxs(u)
                got = absorbed_distribution(body, u, rows, flips)
                assert np.allclose(got, distribution(flat), atol=1e-8), (family, n)
            row = {
                "family": family,
                "qubits": n,
                "qcc_cx": cxs(flat),
                "tail_cx": cxs(tail),
                "diagonalizer_cx": cxs(u),
                "absorbed_cx": kept,
                "xors": sum(max(len(r) - 1, 0) for r in rows),
            }
            before += row["qcc_cx"]
            after += kept
            rows_out.append(row)
            print(row, flush=True)
    path = HERE / "results" / "clifford_tail.csv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows_out[0]))
        writer.writeheader()
        writer.writerows(rows_out)
    print(f"all to all: {before} -> {after} CXs ({after / before:.3f}x)")


if __name__ == "__main__":
    main()
