"""The benchmark's circuits measured at the end, as circuits run on a machine are.

    pip install qiskit       # besides qevedo-compiler
    python benchmarks/compilation/measured.py [--out PATH]

The other scripts compile the circuits of circuits.py without measurements.
Every circuit that runs on a machine ends with them, and a measurement
stops the passes that read the whole circuit at once: before 2026-12-25 the
8-qubit Hamiltonian kept 189 CXs measured all to all, against 113
unmeasured (101 when its qubits may end on other wires). Since then the core
compiles a circuit's final measurements apart from the rest
(``core/src/permutation.rs``, ``final_measurements``) and puts them back
where the states end. This script compiles each circuit (8 and 16 qubits),
all to all and on the 19-qubit heavy-hex chip of device.py, for {rz, sx, x,
cx} and {rz, sx, x, cz}, with the default contract (``keep="unitary"``,
``relabel_outputs=False``):

- qcc: the circuit without measurements;
- qcc measured: the same circuit after ``measure_all``;
- qiskit measured: ``transpile`` at optimization level 3 (seed 1) of the
  measured circuit;
- qiskit+qcc measured: the same with QCC as Qiskit's optimization stage
  (``optimization_method="qcc"``), on the chip only (all to all, Qiskit
  runs no routing and the plugin sees what QCC alone does).

Every output is checked by simulation: the unmeasured ones reach the
input's state from |0...0> (on the physical qubits where each circuit qubit
ends), the measured ones give the input's distribution of classical bits,
read through each output's own measurements. Times are one compilation
each, on this machine, and only comparable within one run. Results go to
results/measured.csv (or ``--out``): run it with two builds to compare them.
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit, qasm2, transpile
from qiskit.transpiler import CouplingMap

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

from circuits import FAMILIES, build  # noqa: E402
from ends import BASES, TARGETS, device_for, distribution, same_state  # noqa: E402

METHODS = ("qcc", "qcc measured", "qiskit measured", "qiskit+qcc measured")


def qcc(qc: QuantumCircuit, basis, target, coupling):
    """QCC's output as a Qiskit circuit, where each circuit qubit ends, and
    the time."""
    from qevedo.compiler import CompileOptions, compile_circuit, emit_qasm
    from qevedo.compiler.frontend.qasm import parse_qasm

    device = device_for(target, qc.num_qubits, basis, coupling)
    circuit = parse_qasm(source=qasm2.dumps(qc))
    start = time.perf_counter()
    out = compile_circuit(circuit, CompileOptions(device=device))
    seconds = time.perf_counter() - start
    final = list(range(qc.num_qubits))
    for q, p in out.output_permutation.items():
        final[q.index] = p.index
    return QuantumCircuit.from_qasm_str(emit_qasm(out)), final, seconds


def qiskit(qc: QuantumCircuit, basis, target, coupling, method):
    start = time.perf_counter()
    out = transpile(
        qc, coupling_map=None if target == "all to all" else coupling, basis_gates=basis,
        optimization_level=3, seed_transpiler=1, optimization_method=method,
    )
    seconds = time.perf_counter() - start
    final = out.layout.final_index_layout() if out.layout else list(range(qc.num_qubits))
    return out, final, seconds


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=HERE / "results" / "measured.csv")
    args = parser.parse_args()
    coupling = CouplingMap.from_heavy_hex(3)
    rows = []
    for target in TARGETS:
        for basis_name, basis in BASES.items():
            for family in FAMILIES:
                for n in (8, 16):
                    qc, _ = build(family, n)
                    measured = qc.copy()
                    measured.measure_all()
                    for method in METHODS:
                        if method == "qiskit+qcc measured" and target == "all to all":
                            continue
                        source = measured if method.endswith("measured") else qc
                        if method.startswith("qcc"):
                            out, final, seconds = qcc(source, basis, target, coupling)
                        else:
                            plugin = "qcc" if "+qcc" in method else None
                            out, final, seconds = qiskit(source, basis, target, coupling, plugin)
                        if source is measured:
                            verified = bool(
                                np.allclose(distribution(out), distribution(measured), atol=1e-7)
                            )
                        else:
                            verified = same_state(qc, out, final)
                        ops = [
                            i.operation for i in out.data
                            if i.operation.name not in ("barrier", "measure")
                        ]
                        row = {
                            "target": target,
                            "basis": basis_name,
                            "family": family,
                            "qubits": qc.num_qubits,
                            "compiler": method,
                            "two_qubit_gates": sum(1 for op in ops if op.num_qubits == 2),
                            "gates": len(ops),
                            "seconds": round(seconds, 4),
                            "verified": verified,
                        }
                        rows.append(row)
                        print(
                            f"{target:10} {basis_name} {family:15} {n:3} {method:20} "
                            f"{row['two_qubit_gates']:6} 2q {row['gates']:7} gates "
                            f"{seconds:7.3f} s {verified}",
                            flush=True,
                        )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print("\n| target | gates | compiler | two-qubit gates | gates |")
    print("|---|---|---|---|---|")
    for target in TARGETS:
        for basis_name in BASES:
            for method in METHODS:
                chosen = [
                    r for r in rows
                    if (r["target"], r["basis"], r["compiler"]) == (target, basis_name, method)
                ]
                if chosen:
                    two = sum(r["two_qubit_gates"] for r in chosen)
                    total = sum(r["gates"] for r in chosen)
                    print(f"| {target} | {basis_name} | {method} | {two} | {total} |")
    wrong = [r for r in rows if not r["verified"]]
    print(f"\n{len(wrong)} outputs failed the check" + "".join(f"\n  {r}" for r in wrong))
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
