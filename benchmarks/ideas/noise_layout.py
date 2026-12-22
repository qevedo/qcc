"""Idea: after compiling, move the circuit to the machine's best qubits.

    python benchmarks/ideas/noise_layout.py

QCC places and routes by the coupling graph alone. A machine's calibration
says which qubits, couplers and readouts are good today, and a compiled
circuit can be moved, gate for gate, to any other set of qubits wired the
same way (mapomatic; Qiskit's VF2PostLayout, part of its level 3). The gate
count does not change; the expected success does.

This script compiles the benchmark circuits (8 and 16 qubits, all measured)
with QCC for three IBM snapshots that ship with qiskit-ibm-runtime, then
lets Qiskit's VF2PostLayout choose the qubits, and reports the estimated
success probability: the product of (1 - error) over every gate and
readout in the calibration snapshot. Idle errors are left out. Qiskit's own
level 3 (seed 0) is shown beside it for scale. Results go to
results/noise_layout.csv. A measurement of what there is to gain, not the
implementation.
"""

from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

from qiskit import QuantumCircuit, transpile
from qiskit.qasm2 import dumps
from qiskit.quantum_info import Statevector
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import VF2PostLayout
from qiskit_ibm_runtime import fake_provider

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "compilation"))

from circuits import FAMILIES, build  # noqa: E402

from qevedo.compiler.qiskit import compile as qcc_compile  # noqa: E402

BACKENDS = ["FakeFez", "FakeTorino", "FakeMarrakesh"]


def flat(circuit: QuantumCircuit) -> list[tuple[str, tuple[int, ...], object]]:
    return [
        (item.operation.name, tuple(circuit.find_bit(q).index for q in item.qubits), item)
        for item in circuit.data
    ]


def log_success(circuit: QuantumCircuit, target, mapping=None) -> tuple[float, int]:
    """(log10 of the estimated success, gates with no usable calibration)."""
    total, unusable = 0.0, 0
    for name, qubits, _ in flat(circuit):
        if name == "barrier":
            continue
        if mapping is not None:
            qubits = tuple(mapping[q] for q in qubits)
        props = target[name].get(qubits)
        if props is None and len(qubits) == 2:
            props = target[name].get(qubits[::-1])
        error = None if props is None else props.error
        if error is None:
            continue
        if error >= 1.0:
            unusable += 1
            continue
        total += math.log10(1.0 - error)
    return total, unusable


def remap(circuit: QuantumCircuit, mapping: dict[int, int]) -> QuantumCircuit:
    out = QuantumCircuit(circuit.num_qubits, circuit.num_clbits)
    for _, qubits, item in flat(circuit):
        out.append(
            item.operation,
            [mapping[q] for q in qubits],
            [circuit.find_bit(c).index for c in item.clbits],
        )
    return out


def counts_of(circuit: QuantumCircuit) -> dict:
    """Exact distribution of the classical bits (final measurements only)."""
    used = sorted({q for _, qs, _ in flat(circuit) for q in qs})
    small = {q: i for i, q in enumerate(used)}
    body = QuantumCircuit(len(used))
    measured = {}
    for name, qubits, item in flat(circuit):
        if name == "measure":
            measured[circuit.find_bit(item.clbits[0]).index] = small[qubits[0]]
        elif name != "barrier":
            body.append(item.operation, [small[q] for q in qubits])
    probabilities = Statevector(body).probabilities_dict()
    out: dict[str, float] = {}
    for bits, p in probabilities.items():
        key = "".join(bits[len(used) - 1 - measured[c]] for c in sorted(measured))
        out[key] = out.get(key, 0.0) + p
    return out


def main() -> None:
    rows = []
    for backend_name in BACKENDS:
        backend = getattr(fake_provider, backend_name)()
        target = backend.target
        for family in FAMILIES:
            for n in (8, 16):
                circuit, _ = build(family, n)
                circuit = QuantumCircuit.from_qasm_str(dumps(circuit))
                circuit.measure_all()
                compiled = qcc_compile(circuit, backend)
                before, bad_before = log_success(compiled, target)

                manager = PassManager(
                    [VF2PostLayout(target=target, seed=0, strict_direction=False)]
                )
                manager.run(compiled)
                layout = manager.property_set["post_layout"]
                if layout is None:
                    mapping = {q: q for q in range(compiled.num_qubits)}
                else:
                    mapping = {
                        compiled.find_bit(q).index: p
                        for q, p in layout.get_virtual_bits().items()
                    }
                moved = remap(compiled, mapping)
                after, bad_after = log_success(moved, target)
                twoq = [qs for name, qs, _ in flat(moved) if len(qs) == 2 and name != "barrier"]
                assert all(target.instruction_supported("cz", qs) for qs in twoq)
                used = {q for _, qs, _ in flat(moved) for q in qs}
                if len(used) <= 20:
                    a, b = counts_of(compiled), counts_of(moved)
                    assert all(abs(a.get(k, 0) - b.get(k, 0)) < 1e-9 for k in a | b)

                qiskit = transpile(circuit, backend, optimization_level=3, seed_transpiler=0)
                theirs, bad_theirs = log_success(qiskit, target)
                row = {
                    "backend": backend_name,
                    "family": family,
                    "qubits": n,
                    "cz": compiled.count_ops().get("cz", 0),
                    "qcc_log10_success": round(before, 4),
                    "qcc_unusable_gates": bad_before,
                    "moved_log10_success": round(after, 4),
                    "moved_unusable_gates": bad_after,
                    "qiskit_cz": qiskit.count_ops().get("cz", 0),
                    "qiskit_log10_success": round(theirs, 4),
                    "qiskit_unusable_gates": bad_theirs,
                }
                rows.append(row)
                print(row, flush=True)
    with (HERE / "results" / "noise_layout.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for backend_name in BACKENDS:
        mine = [r for r in rows if r["backend"] == backend_name]
        k = len(mine)
        print(
            backend_name,
            "geometric mean success: QCC %.4f, moved %.4f, Qiskit %.4f; unusable gates %d, %d, %d"
            % (
                10 ** (sum(r["qcc_log10_success"] for r in mine) / k),
                10 ** (sum(r["moved_log10_success"] for r in mine) / k),
                10 ** (sum(r["qiskit_log10_success"] for r in mine) / k),
                sum(r["qcc_unusable_gates"] for r in mine),
                sum(r["moved_unusable_gates"] for r in mine),
                sum(r["qiskit_unusable_gates"] for r in mine),
            ),
        )


if __name__ == "__main__":
    main()
