"""Compiling for a machine's calibration: the estimated success on IBM snapshots.

    pip install qiskit qiskit-ibm-runtime   # besides qevedo-compiler
    python benchmarks/compilation/calibrated.py [--out PATH]

``qevedo.compiler.qiskit.compile(circuit, backend)`` places and routes by the
machine's couplings, then (since 0.4.32, ``noise_aware=True``) moves the
compiled circuit, gate for gate, to the qubits wired the same way where its
estimated success is highest (``qevedo/compiler/calibration.py``); since
0.4.33 it also compiles the circuit for a few regions of the machine with
good qubits and couplers and keeps the most likely to succeed. This
script compiles the benchmark circuits of circuits.py (8 and 16 qubits, with
``measure_all``) for five calibration snapshots of IBM machines that ship
with qiskit-ibm-runtime (FakeFez, FakeTorino, FakeMarrakesh, FakeKingston:
Heron, CZ; FakeSherbrooke: Eagle, directed ECR) and reports, for each
output, the log10 of its estimated success: the sum of log10(1 - error) over
every gate and readout in the snapshot (idle errors left out, as in
Qiskit's own placement score). Compilers:

- qcc in place: ``compile(circuit, backend, noise_aware=False)``, where
  QCC's layout and routing leave it (the behaviour before 0.4.32);
- qcc moved: ``compile(circuit, backend, regions=0)``, the in-place output
  moved to its best qubits, gate for gate (the default of 0.4.32);
- qcc: ``compile(circuit, backend)``, the default: the whole machine and
  its regions, each moved, the best kept;
- qcc+vf2post: the in-place output moved by Qiskit's ``VF2PostLayout``
  (``strict_direction=True``, seed 0), the pass Qiskit's level 3 runs for
  the same purpose;
- qiskit: ``transpile(circuit, backend, optimization_level=3,
  seed_transpiler=1)``, which chooses its layout with the calibration
  (VF2Layout, then VF2PostLayout).

Every output is checked: each gate is one the backend offers on those
qubits with an error below 1, and the distribution of classical bits of
the qcc moved and qcc outputs, simulated on the qubits they use, equals
the input's. Times
are one compilation each, on this machine, comparable only within one run;
``place_seconds`` is the part of qcc's time spent choosing the qubits.
Results go to results/calibrated.csv (or ``--out``).
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
import time
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit, qasm2, transpile
from qiskit.quantum_info import Statevector
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import VF2PostLayout
from qiskit_ibm_runtime import fake_provider

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

from circuits import FAMILIES, build  # noqa: E402

import qevedo.compiler.qiskit as bridge  # noqa: E402

BACKENDS = ("FakeFez", "FakeTorino", "FakeMarrakesh", "FakeKingston", "FakeSherbrooke")
COMPILERS = ("qcc in place", "qcc moved", "qcc", "qcc+vf2post", "qiskit")
#: Largest number of used qubits the check simulates.
SIMULATED = 22


def wires(circuit: QuantumCircuit, item) -> tuple[int, ...]:
    return tuple(circuit.find_bit(q).index for q in item.qubits)


def log10_success(circuit: QuantumCircuit, target) -> float:
    """log10 of the product of (1 - error) over the circuit's gates and
    readouts; raises if a gate cannot run where it is."""
    total = 0.0
    for item in circuit.data:
        name, qubits = item.operation.name, wires(circuit, item)
        if name == "barrier":
            continue
        if not target.instruction_supported(name, qubits):
            raise AssertionError(f"{name} on {qubits} is not offered")
        props = target[name].get(qubits)
        error = None if props is None else props.error
        if error:
            if error >= 1.0:
                raise AssertionError(f"{name} on {qubits} is reported broken")
            total += math.log10(1.0 - error)
    return total


def distribution(circuit: QuantumCircuit) -> dict[str, float] | None:
    """The exact distribution of the classical bits (final measurements),
    simulated on the qubits the circuit uses; None if they are too many."""
    used = sorted({q for item in circuit.data for q in wires(circuit, item)})
    if len(used) > SIMULATED:
        return None
    small = {q: i for i, q in enumerate(used)}
    body = QuantumCircuit(len(used))
    measured = {}
    for item in circuit.data:
        name = item.operation.name
        if name == "measure":
            measured[circuit.find_bit(item.clbits[0]).index] = small[wires(circuit, item)[0]]
        elif name != "barrier":
            body.append(item.operation, [small[q] for q in wires(circuit, item)])
    out: dict[str, float] = {}
    for bits, p in Statevector(body).probabilities_dict().items():
        key = "".join(bits[len(used) - 1 - measured[c]] for c in sorted(measured))
        out[key] = out.get(key, 0.0) + p
    return out


def same(a: dict[str, float], b: dict[str, float]) -> bool:
    return all(abs(a.get(k, 0.0) - b.get(k, 0.0)) < 1e-7 for k in set(a) | set(b))


def moved_by_vf2post(compiled: QuantumCircuit, target) -> QuantumCircuit:
    manager = PassManager([VF2PostLayout(target=target, seed=0, strict_direction=True)])
    manager.run(compiled)
    layout = manager.property_set["post_layout"]
    if layout is None:
        return compiled
    mapping = {compiled.find_bit(q).index: p for q, p in layout.get_virtual_bits().items()}
    out = QuantumCircuit(compiled.num_qubits, compiled.num_clbits)
    for item in compiled.data:
        out.append(
            item.operation,
            [mapping[q] for q in wires(compiled, item)],
            [compiled.find_bit(c).index for c in item.clbits],
        )
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=HERE / "results" / "calibrated.csv")
    args = parser.parse_args()

    # Time spent in the placement search, read from inside compile().
    placing = [0.0]
    search = bridge.best_placement

    def timed(*a, **k):
        start = time.perf_counter()
        try:
            return search(*a, **k)
        finally:
            placing[0] += time.perf_counter() - start

    bridge.best_placement = timed

    rows = []
    for backend_name in BACKENDS:
        backend = getattr(fake_provider, backend_name)()
        target = backend.target
        two = "cz" if "cz" in target.operation_names else "ecr"
        for family in FAMILIES:
            for n in (8, 16):
                qc, _ = build(family, n)
                qc = QuantumCircuit.from_qasm_str(qasm2.dumps(qc))
                qc.measure_all()
                want = distribution(qc)
                outputs = {}
                for compiler in COMPILERS:
                    placing[0] = 0.0
                    start = time.perf_counter()
                    if compiler == "qcc in place":
                        out = bridge.compile(qc, backend, noise_aware=False)
                    elif compiler == "qcc moved":
                        out = bridge.compile(qc, backend, regions=0)
                    elif compiler == "qcc":
                        out = bridge.compile(qc, backend)
                    elif compiler == "qcc+vf2post":
                        out = moved_by_vf2post(outputs["qcc in place"], target)
                    else:
                        out = transpile(qc, backend, optimization_level=3, seed_transpiler=1)
                    seconds = time.perf_counter() - start
                    outputs[compiler] = out
                    verified = ""
                    if compiler in ("qcc moved", "qcc"):
                        got = distribution(out)
                        verified = "too wide" if got is None else same(got, want)
                    if compiler == "qcc moved":
                        # Moved gate for gate: the same gates as in place.
                        assert out.count_ops() == outputs["qcc in place"].count_ops()
                    row = {
                        "backend": backend_name,
                        "family": family,
                        "qubits": n,
                        "compiler": compiler,
                        "two_qubit_gates": out.count_ops().get(two, 0),
                        "log10_success": round(log10_success(out, target), 4),
                        "seconds": round(seconds, 4) if compiler != "qcc+vf2post" else "",
                        "place_seconds": round(placing[0], 4) if compiler in ("qcc moved", "qcc") else "",
                        "verified": verified,
                    }
                    rows.append(row)
                    print(
                        f"{backend_name:15} {family:15} {n:3} {compiler:13} "
                        f"{row['two_qubit_gates']:5} 2q  log10 {row['log10_success']:8.4f}  "
                        f"{seconds:7.3f} s {verified}",
                        flush=True,
                    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    print("\nGeometric mean of the estimated success over the 16 circuits")
    print("| backend | " + " | ".join(COMPILERS) + " | qcc rows better / worse than qcc moved |")
    print("|---|" + "---|" * (len(COMPILERS) + 1))
    for backend_name in BACKENDS:
        mine = [r for r in rows if r["backend"] == backend_name]
        means = []
        for compiler in COMPILERS:
            chosen = [r["log10_success"] for r in mine if r["compiler"] == compiler]
            means.append(f"{10 ** (sum(chosen) / len(chosen)):.3f}")
        place = {(r["family"], r["qubits"]): r["log10_success"] for r in mine if r["compiler"] == "qcc moved"}
        better = worse = 0
        for r in mine:
            if r["compiler"] == "qcc":
                before = place[(r["family"], r["qubits"])]
                better += r["log10_success"] > before
                worse += r["log10_success"] < before
        print(f"| {backend_name} | " + " | ".join(means) + f" | {better} / {worse} |")
        theirs = {(r["family"], r["qubits"]): r["log10_success"] for r in mine if r["compiler"] == "qiskit"}
        ahead = sum(
            1 for r in mine if r["compiler"] == "qcc" and r["log10_success"] > theirs[(r["family"], r["qubits"])]
        )
        print(f"  {backend_name}: qcc above qiskit on {ahead} of 16 circuits")
    for compiler in ("qcc moved", "qcc", "qcc+vf2post", "qiskit"):
        wins = sum(
            1
            for r in rows
            if r["compiler"] == compiler
            and r["log10_success"]
            < next(
                s["log10_success"] for s in rows
                if s["compiler"] == "qcc in place"
                and (s["backend"], s["family"], s["qubits"]) == (r["backend"], r["family"], r["qubits"])
            )
        )
        print(f"{compiler}: {wins} of {len(rows) // len(COMPILERS)} rows below qcc in place")
    for backend_name in BACKENDS:
        seconds = {
            c: sum(r["seconds"] for r in rows if r["backend"] == backend_name and r["compiler"] == c)
            for c in ("qcc moved", "qcc", "qiskit")
        }
        print(
            f"{backend_name}: compile time summed over the 16 circuits: qcc moved "
            f"{seconds['qcc moved']:.2f} s, qcc {seconds['qcc']:.2f} s, qiskit {seconds['qiskit']:.2f} s"
        )
    qcc_rows = [r for r in rows if r["compiler"] in ("qcc moved", "qcc")]
    print(
        "qcc's placement searches: median %.4f s, max %.4f s"
        % (float(np.median([r["place_seconds"] for r in qcc_rows])), max(r["place_seconds"] for r in qcc_rows))
    )
    wrong = [r for r in qcc_rows if r["verified"] is False]
    wide = sum(1 for r in qcc_rows if r["verified"] == "too wide")
    print(f"{len(wrong)} qcc outputs failed the check, {wide} too wide to simulate")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
