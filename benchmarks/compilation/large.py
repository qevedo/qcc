"""Compiling for a large machine: IBM's 156-qubit Heron layout, QCC and Qiskit.

    pip install qiskit       # besides qevedo-compiler
    python benchmarks/compilation/large.py [--out PATH]

The circuits of circuits.py (8 and 16 qubits) are compiled onto
``heavy_hex(8, 16)``, the couplings of IBM's 156-qubit Heron r2 machines
(Fez, Marrakesh, Kingston; ``qevedo.compiler.devices``), for {rz, sx, x, cx}
and {rz, sx, x, cz}, without calibration:

- qcc: QCC alone (``compile_circuit`` with the machine's couplings);
- qiskit: ``transpile`` at optimization level 3, ``seed_transpiler=1``.

device.py compiles the same circuits for a 19-qubit chip. On a machine of
more than 128 qubits QCC synthesizes its Pauli networks on a region around
each layout (``Region`` in ``core/src/device.rs``); before 0.4.34 it had none
there. Every output is checked as device.py checks it (from |0…0⟩ it must
reach the input's state, with each circuit qubit where the output says),
simulated on the qubits it uses. Times are one compilation each, on this
machine, comparable only within one run. Results go to results/large.csv
(or ``--out``).
"""

from __future__ import annotations

import argparse
import csv
import statistics
import sys
import time
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector
from qiskit.transpiler import CouplingMap

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

from circuits import FAMILIES, build  # noqa: E402
from device import BASES, qcc, qiskit  # noqa: E402

from qevedo.compiler import devices  # noqa: E402

COMPILERS = ("qcc", "qiskit")


def same_state(qc: QuantumCircuit, out: QuantumCircuit, final: list[int]) -> bool:
    """device.py's check, on only the physical qubits ``out`` acts on or
    leaves a circuit qubit on (the others stay in |0⟩)."""
    used = sorted(
        {out.find_bit(q).index for item in out.data for q in item.qubits} | set(final)
    )
    index = {p: k for k, p in enumerate(used)}
    small = QuantumCircuit(len(used))
    for item in out.data:
        if item.operation.name in ("barrier", "measure"):
            continue
        small.append(item.operation, [index[out.find_bit(q).index] for q in item.qubits])
    psi = Statevector(qc).data
    expected = np.zeros(2 ** len(used), dtype=complex)
    for i, amplitude in enumerate(psi):
        physical = sum(1 << index[final[v]] for v in range(qc.num_qubits) if i >> v & 1)
        expected[physical] = amplitude
    return abs(np.vdot(expected, Statevector(small).data)) > 1 - 1e-8


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--out", type=Path, default=HERE / "results" / "large.csv")
    args = parser.parse_args()
    machine = devices.heavy_hex(8, 16)
    coupling = CouplingMap(machine.edges)
    coupling.make_symmetric()
    rows = []
    for basis_name, basis in BASES.items():
        for family in FAMILIES:
            for n in (8, 16):
                qc, qasm = build(family, n)
                for compiler in COMPILERS:
                    if compiler == "qcc":
                        out, final, seconds = qcc(qasm, basis, coupling)
                    else:
                        out, final, seconds = qiskit(qc, basis, coupling, None)
                    ops = [i.operation for i in out.data if i.operation.name not in ("barrier", "measure")]
                    row = {
                        "basis": basis_name,
                        "family": family,
                        "qubits": n,
                        "compiler": compiler,
                        "two_qubit_gates": sum(1 for op in ops if op.num_qubits == 2),
                        "gates": len(ops),
                        "seconds": round(seconds, 4),
                        "verified": same_state(qc, out, final),
                    }
                    rows.append(row)
                    print(
                        f"{basis_name} {family:15} {n:3} {compiler:7} {row['two_qubit_gates']:6} 2q "
                        f"{row['gates']:7} gates {seconds:7.3f} s {row['verified']}",
                        flush=True,
                    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    by = {(r["basis"], r["family"], r["qubits"], r["compiler"]): r for r in rows}
    print("\n| gates | compiler | two-qubit gates (sum) | / Qiskit (geo) | gates / Qiskit (geo) | median time |")
    print("|---|---|---|---|---|---|")
    for basis_name in BASES:
        points = sorted({k[1:3] for k in by if k[0] == basis_name})
        for compiler in COMPILERS:
            ratio = lambda key: statistics.geometric_mean(  # noqa: E731
                max(by[(basis_name, *p, compiler)][key], 1) / max(by[(basis_name, *p, "qiskit")][key], 1)
                for p in points
            )
            total = sum(by[(basis_name, *p, compiler)]["two_qubit_gates"] for p in points)
            time_ = statistics.median(by[(basis_name, *p, compiler)]["seconds"] for p in points)
            print(
                f"| {basis_name} | {compiler} | {total} | {ratio('two_qubit_gates'):.3f}× "
                f"| {ratio('gates'):.3f}× | {time_ * 1000:.0f} ms |"
            )
    wrong = [r for r in rows if not r["verified"]]
    print(f"\n{len(wrong)} outputs failed the check" + "".join(f"\n  {r}" for r in wrong))
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
