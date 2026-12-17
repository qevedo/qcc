"""Two builds of QCC side by side: the same outputs, and how long each takes.

    python benchmarks/compilation/paired.py OLD_PYTHON NEW_PYTHON [--reps 5] [--only PREFIX,...]

OLD_PYTHON and NEW_PYTHON are the interpreters of two virtual environments,
each with a build of qevedo-compiler installed (a wheel in each, from
`maturin build --release` or PyPI: an editable `maturin develop` build times
differently from a wheel). This interpreter needs Qiskit and either build.

Every compilation of the benchmarks is a job: the circuits of circuits.py
all to all (8, 16 and 32 qubits, relabelling outputs, as run.py) and on
the heavy-hex chip of device.py (8 and 16), with CX and with CZ; the
held-out Hamiltonians and Clifford+T circuits of heldout.py on the chip;
the circuits of small.py all to all and on the chip; and what Qiskit hands
QCC's optimization stage in plugin.py (captured once, with this
interpreter's build, and replayed through `_core.compile`). Two worker
processes, one per build, compile each job once (a warm-up, whose outputs
are hashed and compared), then REPS more times, interleaved and in
alternating order; the times are the medians. Outputs are not checked
against their circuits here: the other scripts do that.

Prints, per group of jobs, the geometric mean of the new build's time over
the old one's and the summed medians, and every job whose output differs.
With --out, writes every job's hashes, counts and times as JSON.
"""

from __future__ import annotations

import argparse
import collections
import hashlib
import json
import math
import pickle
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def make_jobs() -> dict:
    sys.path.insert(0, str(HERE))
    import heldout
    import small
    from circuits import FAMILIES, build
    from qiskit import transpile
    from qiskit.transpiler import CouplingMap

    coupling = CouplingMap.from_heavy_hex(3)
    edges = sorted({tuple(sorted(e)) for e in coupling.get_edges()})
    jobs = []
    for basis in ("cx", "cz"):
        for family in FAMILIES:
            for n in (8, 16, 32):
                _, qasm = build(family, n)
                jobs.append((f"all-to-all {basis} {family} {n}", "all-to-all", basis, qasm, n))
                if n < 32:
                    jobs.append((f"chip {basis} {family} {n}", "chip", basis, qasm, n))
    for basis in ("cx", "cz"):
        for n, seed in [(n, 100 * n + k) for n in range(6, 17) for k in (7, 8)]:
            _, qasm = heldout.hamiltonian(n, seed)
            jobs.append((f"held-out hamiltonian {basis} {n} {seed}", "chip", basis, qasm, n))
        for n, seed in [(n, 5000 + 100 * n + k) for n in range(6, 17, 2) for k in (7, 8)]:
            _, qasm = heldout.clifford_t(n, seed)
            jobs.append((f"held-out clifford_t {basis} {n} {seed}", "chip", basis, qasm, n))
    for name, qc, qasm in small.cases():
        for basis in ("cx", "cz"):
            jobs.append((f"small all-to-all {basis} {name}", "all-to-all", basis, qasm, qc.num_qubits))
            jobs.append((f"small chip {basis} {name}", "chip", basis, qasm, qc.num_qubits))
    # What the Qiskit plugin's stage is given (plugin.py's transpile calls).
    import qevedo.compiler.qiskit_plugin  # noqa: F401
    from qevedo.compiler import _core

    captured = []
    real = _core.compile

    def spy(raw, basis):
        captured.append((list(raw), list(basis)))
        return real(raw, basis)

    _core.compile = spy
    try:
        for basis in ("cx", "cz"):
            for family in FAMILIES:
                for n in (8, 16):
                    qc, _ = build(family, n)
                    captured.clear()
                    transpile(
                        qc, coupling_map=coupling, basis_gates=["rz", "sx", "x", basis],
                        optimization_level=3, optimization_method="qcc", seed_transpiler=1,
                    )
                    for k, (raw, native) in enumerate(captured):
                        jobs.append((f"plugin {basis} {family} {n} #{k}", "core", native, raw, None))
    finally:
        _core.compile = real
    return {"jobs": jobs, "edges": edges, "qubits": coupling.size()}


def worker(path: str) -> None:
    """Compile the jobs whose indices come on stdin, one JSON line each."""
    from qevedo.compiler import CompileOptions, _core, compile_circuit, emit_qasm
    from qevedo.compiler.device import DeviceSpec
    from qevedo.compiler.frontend.qasm import parse_qasm

    data = pickle.loads(Path(path).read_bytes())
    jobs, edges, qubits = data["jobs"], data["edges"], data["qubits"]
    for line in sys.stdin:
        _, kind, basis, source, n = jobs[int(line)]
        if kind == "core":
            start = time.perf_counter()
            out = _core.compile(source, basis)
            seconds = time.perf_counter() - start
            text = repr(out)
            cost = [sum(len(o[1]) == 2 for o in out), sum(o[0] not in ("barrier", "measure") for o in out)]
        else:
            native = {"rz", "sx", "x", basis}
            if kind == "all-to-all":
                device = DeviceSpec(name="a", topology="all_to_all", qubits=n, native_gates=native)
                options = CompileOptions(device=device, relabel_outputs=True)
            else:
                device = DeviceSpec(name="hh", topology="heavy_hex", qubits=qubits, edges=edges, native_gates=native)
                options = CompileOptions(device=device)
            circuit = parse_qasm(source=source)
            start = time.perf_counter()
            out = compile_circuit(circuit, options)
            seconds = time.perf_counter() - start
            moved = sorted((q.index, w.index) for q, w in out.output_permutation.items())
            text = emit_qasm(out) + repr(moved)
            counts = out.gate_counts()
            cost = [
                sum(v for k, v in counts.items() if k in ("cx", "cz")),
                sum(v for k, v in counts.items() if k not in ("barrier", "measure")),
            ]
        digest = hashlib.sha256(text.encode()).hexdigest()[:16]
        print(json.dumps({"hash": digest, "cost": cost, "seconds": seconds}), flush=True)


def group(name: str) -> str:
    words = name.split()
    return " ".join(words[:3] if words[0] in ("held-out", "small") else words[:2])


def main() -> None:
    if sys.argv[1:2] == ["--worker"]:
        worker(sys.argv[2])
        return
    parser = argparse.ArgumentParser()
    parser.add_argument("old")
    parser.add_argument("new")
    parser.add_argument("--reps", type=int, default=5)
    parser.add_argument("--only", default="", help="comma-separated prefixes of job names")
    parser.add_argument("--out")
    args = parser.parse_args()
    data = make_jobs()
    jobs = data["jobs"]
    prefixes = [p for p in args.only.split(",") if p]
    chosen = [j for j, job in enumerate(jobs) if not prefixes or any(job[0].startswith(p) for p in prefixes)]
    with tempfile.TemporaryDirectory() as scratch:
        path = Path(scratch) / "jobs.pkl"
        path.write_bytes(pickle.dumps(data))
        # -I: neither worker imports from this directory or the current one.
        workers = {
            build: subprocess.Popen(
                [python, "-I", str(HERE / "paired.py"), "--worker", str(path)],
                stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, cwd=scratch,
            )
            for build, python in (("old", args.old), ("new", args.new))
        }

        def ask(build: str, j: int) -> dict:
            workers[build].stdin.write(f"{j}\n")
            workers[build].stdin.flush()
            return json.loads(workers[build].stdout.readline())

        first = {(build, j): ask(build, j) for j in chosen for build in ("old", "new")}
        times = collections.defaultdict(list)
        for rep in range(args.reps):
            for j in chosen:
                order = ("old", "new") if (rep + j) % 2 == 0 else ("new", "old")
                for build in order:
                    times[(build, j)].append(ask(build, j)["seconds"])
        for process in workers.values():
            process.stdin.close()
            process.wait()
    rows = [
        {
            "job": jobs[j][0],
            "old": {**first[("old", j)], "times": times[("old", j)]},
            "new": {**first[("new", j)], "times": times[("new", j)]},
        }
        for j in chosen
    ]
    differ = [r["job"] for r in rows if r["old"]["hash"] != r["new"]["hash"]]
    print(f"{len(rows)} jobs, {len(differ)} with different outputs")
    for name in differ:
        row = next(r for r in rows if r["job"] == name)
        print(f"  {name}: {row['old']['cost']} -> {row['new']['cost']}")
    print("\n| jobs | count | new / old time (geo) | old s | new s |")
    print("|---|---|---|---|---|")
    groups = collections.defaultdict(list)
    for r in rows:
        groups[group(r["job"])].append(r)
    for name, members in groups.items():
        old = [statistics.median(r["old"]["times"]) for r in members]
        new = [statistics.median(r["new"]["times"]) for r in members]
        geo = math.exp(sum(math.log(n / o) for o, n in zip(old, new)) / len(members))
        print(f"| {name} | {len(members)} | {geo:.3f}× | {sum(old):.2f} | {sum(new):.2f} |")
    if args.out:
        Path(args.out).write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()
