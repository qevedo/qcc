"""Small circuits, 3 to 6 qubits: QCC against Qiskit, all-to-all and on the chip.

    pip install qiskit       # besides qevedo-compiler
    python benchmarks/compilation/small.py [--target a2a|chip] [--basis cx|cz]

Since 0.4.20 QCC tries its Pauli network on every circuit acting on up to
6 qubits that has a non-Clifford rotation (`promising` in
core/src/pauli_network.rs), whatever its CXs per rotation; that limit was
tuned on another grid (seeds 7001-7003, depths 20, 40 and 80, 3 to 10
qubits). These are the held-out circuits it is judged on, 3 to 6 qubits:

- the benchmark's families of circuits.py at those sizes: QFT, QAOA,
  Quantum Volume, the Heisenberg chain and Cuccaro's adder (QAOA, Quantum
  Volume and the adder at 4 and 6 qubits only);
- random Clifford+T layers as circuits.clifford_t (depth 40) and random
  Hamiltonians as circuits.hamiltonian, two of each per size, with seeds
  6000 + 100n + 7 and 6000 + 100n + 8.

Each is compiled by QCC alone and by Qiskit's transpile at optimization
level 3, for {rz, sx, x, cx} or {rz, sx, x, cz}: with every qubit coupled
(`a2a`, the default, relabelling outputs as run.py does) or onto device.py's
19-qubit heavy-hex chip (`chip`). Every output is checked: all-to-all
against the input's unitary, on the chip from |0…0⟩ against the input's
state, as device.py does. It prints two-qubit gates and gates in all per
circuit and the totals.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import Operator
from qiskit.transpiler import CouplingMap

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

from circuits import build  # noqa: E402
from device import BASES, same_state  # noqa: E402
from device import qcc as qcc_on_chip  # noqa: E402
from heldout import clifford_t, hamiltonian  # noqa: E402

FAMILIES = ("qft", "qaoa", "quantum_volume", "heisenberg", "adder")
SIZES = range(3, 7)
# A 3-regular graph, SU(4) blocks on pairs, and the adder's two registers.
EVEN_ONLY = ("qaoa", "quantum_volume", "adder")


def cases() -> list[tuple[str, QuantumCircuit, str]]:
    out = []
    for n in SIZES:
        for family in FAMILIES:
            if family in EVEN_ONLY and n % 2:
                continue
            qc, qasm = build(family, n)
            out.append((f"{family} {n}", qc, qasm))
        for k in (7, 8):
            seed = 6000 + 100 * n + k
            qc, qasm = clifford_t(n, seed)
            out.append((f"clifford_t {n} seed {seed}", qc, qasm))
            qc, qasm = hamiltonian(n, seed)
            out.append((f"hamiltonian {n} seed {seed}", qc, qasm))
    return out


def qcc_all_to_all(qasm: str, n: int, basis: list[str]):
    from qevedo.compiler import CompileOptions, compile_circuit, emit_qasm
    from qevedo.compiler.device import DeviceSpec
    from qevedo.compiler.frontend.qasm import parse_qasm

    device = DeviceSpec(name="small", topology="all_to_all", qubits=n, native_gates=set(basis))
    circuit = parse_qasm(source=qasm)
    start = time.perf_counter()
    out = compile_circuit(circuit, CompileOptions(device=device, relabel_outputs=True))
    seconds = time.perf_counter() - start
    qc = QuantumCircuit(n)
    qc.compose(QuantumCircuit.from_qasm_str(emit_qasm(out)), inplace=True)
    moved = {q.index: w.index for q, w in out.output_permutation.items()}
    return qc, [moved.get(q, q) for q in range(n)], seconds


def restored(out: QuantumCircuit, final: list[int]) -> Operator:
    """``out`` followed by the SWAPs that bring qubit q's state from wire
    ``final[q]`` back to wire q."""
    qc = out.copy()
    where = list(final)
    for q in range(len(where)):
        w = where[q]
        if w != q:
            qc.swap(w, q)
            other = where.index(q)
            where[q], where[other] = q, w
    return Operator(qc)


def counts(qc: QuantumCircuit) -> tuple[int, int]:
    ops = [i.operation for i in qc.data if i.operation.name not in ("barrier", "measure")]
    return sum(1 for op in ops if op.num_qubits == 2), len(ops)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--target", choices=("a2a", "chip"), default="a2a")
    parser.add_argument("--basis", choices=sorted(BASES), default="cx")
    args = parser.parse_args()
    basis = BASES[args.basis]
    coupling = CouplingMap.from_heavy_hex(3)
    totals = {"qcc": [0, 0, 0.0], "qiskit": [0, 0, 0.0]}
    failed = 0
    print(f"{args.target} {args.basis}: circuit, QCC 2q / gates, Qiskit 2q / gates")
    for name, qc, qasm in cases():
        n = qc.num_qubits
        if args.target == "a2a":
            out, final, seconds = qcc_all_to_all(qasm, n, basis)
            ok = Operator(qc).equiv(restored(out, final))
            start = time.perf_counter()
            theirs = transpile(qc, basis_gates=basis, optimization_level=3, seed_transpiler=0)
        else:
            out, final, seconds = qcc_on_chip(qasm, basis, coupling)
            ok = same_state(qc, out, final)
            start = time.perf_counter()
            theirs = transpile(qc, basis_gates=basis, coupling_map=coupling,
                               optimization_level=3, seed_transpiler=0)
        their_seconds = time.perf_counter() - start
        failed += not ok
        mine, other = counts(out), counts(theirs)
        for key, (two, total), s in (("qcc", mine, seconds), ("qiskit", other, their_seconds)):
            totals[key][0] += two
            totals[key][1] += total
            totals[key][2] += s
        print(f"{name:28} {mine[0]:4} / {mine[1]:4}   {other[0]:4} / {other[1]:4}"
              f"{'' if ok else '   NOT EQUIVALENT'}", flush=True)
    for key, (two, total, s) in totals.items():
        print(f"total {key}: {two} two-qubit gates, {total} gates, {s:.2f} s")
    print(f"{failed} failed the check")
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    main()
