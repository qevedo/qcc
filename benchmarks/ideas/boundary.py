"""Idea: boundary-aware compilation. How many CXs would QCC save if it used
what it knows about a circuit's ends?

    python benchmarks/ideas/boundary.py

A compiler that keeps the whole unitary ignores two facts about almost every
circuit that runs on a machine: every qubit starts in |0>, and every qubit is
measured (or dropped) at the end. Two-qubit blocks at the ends then need
fewer CXs than a general two-qubit unitary's three:

- zero: a block both of whose qubits are still |0> prepares a state: 1 CX
  (0 if it is a product state). A block with one qubit still |0> is an
  isometry from one qubit to two: 2 CXs. A wire a block leaves in |0> for
  every input (a SWAP with an idle qubit does) stays known.
- measured: a block after which both qubits are only measured may be
  followed by any diagonal gate, and is then 2 CXs.

This script takes QCC's own output for the benchmark circuits, all to all
and on the 19-qubit heavy-hex chip, replaces the blocks at the ends by
those shorter circuits (Qiskit's state preparation, isometry and
up-to-diagonal syntheses, each kept only if it has fewer CXs), and checks
the result: "zero" must reach the same state from |0...0>, the contract
device.py already checks; "zero+measured" must give the same distribution.
It is a measurement of what there is to gain, not the implementation.
Results go to results/boundary.csv.
"""

from __future__ import annotations

import csv
import sys
import warnings
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit._accelerate.two_qubit_decompose import two_qubit_decompose_up_to_diagonal
from qiskit.circuit.library import CXGate, Isometry, StatePreparation
from qiskit.converters import circuit_to_dag, dag_to_circuit
from qiskit.dagcircuit import DAGInNode, DAGOpNode, DAGOutNode
from qiskit.qasm2 import dumps
from qiskit.quantum_info import Operator, Statevector
from qiskit.synthesis import TwoQubitBasisDecomposer
from qiskit.transpiler import CouplingMap, PassManager
from qiskit.transpiler.passes import Collect2qBlocks, ConsolidateBlocks

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "compilation"))

from circuits import FAMILIES, build  # noqa: E402

from qevedo.compiler import devices  # noqa: E402
from qevedo.compiler.qiskit import compile as qcc_compile  # noqa: E402

BASIS = ["rz", "sx", "x", "cx"]
TOL = 1e-9
DECOMPOSER = TwoQubitBasisDecomposer(CXGate())


def lowered(circuit: QuantumCircuit) -> QuantumCircuit:
    """A two-qubit circuit in CXs and single-qubit gates."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return transpile(circuit, basis_gates=["u", "cx"], optimization_level=3)


def cxs(circuit: QuantumCircuit) -> int:
    return circuit.count_ops().get("cx", 0)


def shorter(matrix: np.ndarray, zero: tuple[bool, bool], measured: bool):
    """The cheapest circuit found for a block, with its CX count, the wires
    it leaves in |0>, and whether it used the measurement."""
    general = DECOMPOSER.num_basis_gates(matrix)
    best, count, used = None, general, False
    if zero[0] and zero[1]:
        state = matrix[:, 0]
        candidate = QuantumCircuit(2)
        candidate.append(StatePreparation(state), [0, 1])
        candidate = lowered(candidate)
        if cxs(candidate) < count:
            best, count = candidate, cxs(candidate)
    elif zero[0] or zero[1]:
        free = 1 if zero[0] else 0  # the wire that carries a state in
        isometry = matrix[:, [0, 1 << free]]
        if free == 1:
            # Rows in the order (free wire, zero wire).
            isometry = isometry[[0, 2, 1, 3], :]
        candidate = QuantumCircuit(2)
        candidate.append(Isometry(isometry, 0, 0), [free, 1 - free])
        candidate = lowered(candidate)
        if cxs(candidate) < count:
            best, count = candidate, cxs(candidate)
    if measured and count > 2:
        # matrix = diagonal @ circuit
        _, data = two_qubit_decompose_up_to_diagonal(np.ascontiguousarray(matrix))
        candidate = lowered(QuantumCircuit._from_circuit_data(data))
        if cxs(candidate) < count:
            best, count, used = candidate, cxs(candidate), True
    return best, general, count, used


def leaves_zero(matrix: np.ndarray, zero: tuple[bool, bool]) -> tuple[bool, bool]:
    """Which wires a block leaves in |0> whatever comes in on the others."""
    columns = [c for c in range(4) if not (zero[0] and c & 1) and not (zero[1] and c & 2)]
    sub = matrix[:, columns]
    return tuple(bool(np.all(np.abs(sub[[r for r in range(4) if r >> w & 1], :]) < TOL)) for w in (0, 1))


def rewrite(circuit: QuantumCircuit, use_measured: bool):
    """`circuit` with its end blocks replaced, and (general, new) CX counts."""
    blocks = PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(circuit)
    dag = circuit_to_dag(blocks)
    known = {q: True for q in dag.qubits}  # still |0>
    out = QuantumCircuit(*blocks.qregs)
    before = after = 0
    for node in dag.topological_op_nodes():
        if len(node.qargs) != 2:
            if node.op.name not in ("barrier",):
                for q in node.qargs:
                    known[q] = False
            out.append(node.op, node.qargs)
            continue
        matrix = Operator(node.op).data
        zero = (known[node.qargs[0]], known[node.qargs[1]])
        last = all(
            isinstance(s, DAGOutNode) for s in dag.successors(node) if not isinstance(s, DAGOpNode)
        ) and not any(isinstance(s, DAGOpNode) for s in dag.successors(node))
        best, general, count, _ = shorter(matrix, zero, use_measured and last)
        before += general
        after += count
        stays = leaves_zero(matrix, zero)
        for q, z in zip(node.qargs, stays):
            known[q] = z
        if best is None:
            out.append(node.op, node.qargs)
        else:
            out.compose(best, node.qargs, inplace=True)
    return out, before, after


def check(reference: QuantumCircuit, candidate: QuantumCircuit, distribution: bool) -> bool:
    a, b = Statevector(reference).data, Statevector(candidate).data
    if distribution:
        return bool(np.allclose(np.abs(a) ** 2, np.abs(b) ** 2, atol=1e-7))
    return abs(np.vdot(a, b)) > 1 - 1e-7


def main() -> None:
    chip = devices.DeviceSpec(
        name="heavy_hex_19",
        topology="coupling_graph",
        qubits=19,
        edges=sorted({tuple(sorted(e)) for e in CouplingMap.from_heavy_hex(3).get_edges()}),
        native_gates=set(BASIS),
    )
    rows = []
    totals: dict[str, list[int]] = {}
    for target_name, sizes in (("all to all", (8, 16)), ("chip", (8, 16))):
        for family in FAMILIES:
            for n in sizes:
                circuit, _ = build(family, n)
                target = devices.all_to_all(n, BASIS) if target_name == "all to all" else chip
                compiled = qcc_compile(QuantumCircuit.from_qasm_str(dumps(circuit)), target)
                compiled = compiled.copy()
                compiled._layout = None
                base = cxs(compiled)
                row = {"target": target_name, "family": family, "qubits": n, "qcc_cx": base}
                for label, measured in (("zero", False), ("zero_measured", True)):
                    new, before, after = rewrite(compiled, measured)
                    ok = check(compiled, new, distribution=measured)
                    assert ok, (target_name, family, n, label)
                    # Qiskit's blocks can be a few CXs cheaper than QCC's
                    # gates as they stand; that is not this idea's gain.
                    row["blocks_cx"] = before
                    row[f"{label}_cx"] = after
                    totals.setdefault(f"{target_name}|{label}", [0, 0])
                    totals[f"{target_name}|{label}"][0] += before
                    totals[f"{target_name}|{label}"][1] += after
                rows.append(row)
                print(row, flush=True)
    path = HERE / "results" / "boundary.csv"
    path.parent.mkdir(exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for key, (before, after) in totals.items():
        print(f"{key}: {before} -> {after} CXs ({after / before:.3f}x)")


if __name__ == "__main__":
    main()
