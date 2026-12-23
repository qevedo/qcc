"""Compiling with the circuit's ends known: ``keep="state"`` and ``keep="counts"``.

    pip install qiskit       # besides qevedo-compiler
    python benchmarks/compilation/ends.py

Every qubit of a circuit that runs on a machine starts in |0>, and is
measured at the end. QCC's ``keep`` option lets it use that (see
``core/src/boundary.rs``); this script measures what it saves on the
circuits of circuits.py (8 and 16 qubits), all to all and on the 19-qubit
heavy-hex chip of device.py, for {rz, sx, x, cx} and {rz, sx, x, cz}:

- qcc: QCC as usual (``keep="unitary"``), on the circuit without measurements;
- qcc state: ``keep="state"``, same circuit: the output must reach the
  input's state from |0...0>;
- qcc counts: ``keep="counts"``, on the circuit with every qubit measured at
  the end (``measure_all``): the output must give the same distribution;
- qiskit: ``transpile`` at optimization level 3 (seed 1) of the circuit
  without measurements, which keeps the unitary;
- qiskit counts: the same, of the measured circuit: Qiskit's level 3 then
  runs its own passes that use measurements (``OptimizeSwapBeforeMeasure``,
  ``RemoveDiagonalGatesBeforeMeasure``). It has no option that assumes the
  |0> start beyond removing resets there.

Most of these circuits start from |0...0> with nothing to prepare, and
from there some do little: the QFT of |0...0> is a product state, and the
Heisenberg chain (no Neel state here) leaves |0...0> as it is, so with
``keep="state"`` they need no CX at all. Each circuit is therefore also
compiled after a layer of seeded random single-qubit gates (``u``, one per
qubit, as a data-loading or product initial state would be): the
"product" rows, which are the fair measure of the option. QCC sees that
layer too, as known gates on |0>.

So the contracts differ: "qcc" and "qiskit" keep the whole unitary, "qcc
state" the state from |0...0>, "qcc counts" and "qiskit counts" the
distribution of the measured circuit. Compare rows of the same contract.

Every output is checked by simulation (states on the physical qubits where
each circuit qubit ends; distributions read through each output's own
measurements). Times are one compilation each, on this machine, and only
comparable within one run. Results go to results/ends.csv.
"""

from __future__ import annotations

import csv
import statistics
import sys
import time
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import Statevector
from qiskit.transpiler import CouplingMap

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

from circuits import FAMILIES, build  # noqa: E402

BASES = {"cx": ["rz", "sx", "x", "cx"], "cz": ["rz", "sx", "x", "cz"]}
TARGETS = ("all to all", "chip")
METHODS = ("qcc", "qcc state", "qcc counts", "qiskit", "qiskit counts")
INPUTS = ("as built", "product")


def with_product_input(qc: QuantumCircuit, seed: int) -> QuantumCircuit:
    """``qc`` after a seeded random single-qubit gate on every qubit."""
    rng = np.random.default_rng(seed)
    out = QuantumCircuit(qc.num_qubits)
    for q in range(qc.num_qubits):
        out.u(*rng.uniform(0, 2 * np.pi, 3), q)
    out.compose(qc, inplace=True)
    return out


def device_for(target: str, n: int, basis: list[str], coupling: CouplingMap):
    from qevedo.compiler.device import DeviceSpec
    from qevedo.compiler.devices import all_to_all

    if target == "all to all":
        return all_to_all(n, basis)
    edges = sorted({tuple(sorted(e)) for e in coupling.get_edges()})
    return DeviceSpec(
        name="heavy-hex", topology="heavy_hex", qubits=coupling.size(), edges=edges,
        native_gates=set(basis),
    )


def qcc(qc: QuantumCircuit, basis, target, coupling, keep):
    """QCC's output as a Qiskit circuit, where each circuit qubit ends, and
    the time."""
    from qevedo.compiler import CompileOptions, compile_circuit, emit_qasm
    from qevedo.compiler.frontend.qasm import parse_qasm
    from qiskit import qasm2

    device = device_for(target, qc.num_qubits, basis, coupling)
    circuit = parse_qasm(source=qasm2.dumps(qc))
    start = time.perf_counter()
    out = compile_circuit(circuit, CompileOptions(device=device, keep=keep))
    seconds = time.perf_counter() - start
    final = list(range(qc.num_qubits))
    for q, p in out.output_permutation.items():
        final[q.index] = p.index
    return QuantumCircuit.from_qasm_str(emit_qasm(out)), final, seconds


def qiskit(qc: QuantumCircuit, basis, target, coupling):
    start = time.perf_counter()
    out = transpile(
        qc, coupling_map=None if target == "all to all" else coupling, basis_gates=basis,
        optimization_level=3, seed_transpiler=1,
    )
    seconds = time.perf_counter() - start
    final = out.layout.final_index_layout() if out.layout else list(range(qc.num_qubits))
    return out, final, seconds


def same_state(qc: QuantumCircuit, out: QuantumCircuit, final: list[int]) -> bool:
    """Whether ``out`` maps |0...0> to ``qc``'s state, up to a global phase,
    with circuit qubit v ending on physical qubit ``final[v]``."""
    psi = Statevector(qc).data
    expected = np.zeros(2**out.num_qubits, dtype=complex)
    for index, amplitude in enumerate(psi):
        expected[sum(1 << final[v] for v in range(qc.num_qubits) if index >> v & 1)] = amplitude
    return abs(np.vdot(expected, Statevector(out).data)) > 1 - 1e-8


def distribution(circuit: QuantumCircuit) -> np.ndarray:
    """The distribution of a circuit's classical bits, for a circuit whose
    measurements come after all its gates on their qubits: the state's
    probabilities, read through the measurements' qubit-to-bit map."""
    unmeasured = circuit.copy_empty_like()
    reads: dict[int, int] = {}
    for inst in circuit.data:
        if inst.operation.name == "measure":
            reads[circuit.find_bit(inst.qubits[0]).index] = circuit.find_bit(inst.clbits[0]).index
        elif inst.operation.name != "barrier":
            assert not any(circuit.find_bit(q).index in reads for q in inst.qubits)
            unmeasured.append(inst)
    probabilities = np.abs(Statevector(unmeasured).data) ** 2
    out = np.zeros(2**circuit.num_clbits)
    for index, p in enumerate(probabilities):
        out[sum(1 << c for q, c in reads.items() if index >> q & 1)] += p
    return out


def main() -> None:
    coupling = CouplingMap.from_heavy_hex(3)
    rows = []
    for inputs in INPUTS:
        for target in TARGETS:
            for basis_name, basis in BASES.items():
                for family in FAMILIES:
                    for n in (8, 16):
                        qc, _ = build(family, n)
                        if inputs == "product":
                            qc = with_product_input(qc, seed=1000 + n)
                        measured = qc.copy()
                        measured.measure_all()
                        for method in METHODS:
                            counts = method.endswith("counts")
                            source = measured if counts else qc
                            if method.startswith("qcc"):
                                keep = {"qcc": "unitary", "qcc state": "state"}.get(method, "counts")
                                out, final, seconds = qcc(source, basis, target, coupling, keep)
                            else:
                                out, final, seconds = qiskit(source, basis, target, coupling)
                            if counts:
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
                                "inputs": inputs,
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
                                f"{inputs:8} {target:10} {basis_name} {family:15} {n:3} {method:13} "
                                f"{row['two_qubit_gates']:6} 2q {row['gates']:7} gates "
                                f"{seconds:7.3f} s {verified}",
                                flush=True,
                            )
    path = HERE / "results" / "ends.csv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    by = {
        (r["inputs"], r["target"], r["basis"], r["family"], r["qubits"], r["compiler"]): r
        for r in rows
    }
    print(
        "\n| inputs | target | gates | compiler | two-qubit gates / qcc "
        "| two-qubit gates / Qiskit (same contract) | gates / qcc | median time |"
    )
    print("|---|---|---|---|---|---|---|---|")
    for inputs, target in ((i, t) for i in INPUTS for t in TARGETS):
        for basis_name in BASES:
            points = sorted({k[3:5] for k in by if k[:3] == (inputs, target, basis_name)})
            for method in METHODS:
                def ratio(key, against):  # noqa: E306
                    return statistics.geometric_mean(
                        max(by[(inputs, target, basis_name, *p, method)][key], 1)
                        / max(by[(inputs, target, basis_name, *p, against)][key], 1)
                        for p in points
                    )
                qiskit_side = "qiskit counts" if method.endswith("counts") else "qiskit"
                time_ = statistics.median(by[(inputs, target, basis_name, *p, method)]["seconds"] for p in points)
                print(
                    f"| {inputs} | {target} | {basis_name} | {method} | {ratio('two_qubit_gates', 'qcc'):.3f}× "
                    f"| {ratio('two_qubit_gates', qiskit_side):.3f}× | {ratio('gates', 'qcc'):.3f}× "
                    f"| {time_ * 1000:.0f} ms |"
                )
    wrong = [r for r in rows if not r["verified"]]
    print(f"\n{len(wrong)} outputs failed the check" + "".join(f"\n  {r}" for r in wrong))
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
