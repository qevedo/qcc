# QCC

[![Python tests][qcc-ti]][qcc-tu]

Quantum Compiler Collection — a technology-agnostic quantum circuit compiler.
The Python package is published as `qevedo-compiler` and imports as
`qevedo.compiler`; the command is `qcc`.

Try it in the browser: the [gate decomposition](https://qevedo.com/decompose/)
and [multi-core mapping](https://qevedo.com/multicore/) playgrounds run the
Rust core compiled to WebAssembly.

## Status

`qevedo-compiler` on PyPI:

- QCC IR (`Circuit`, `Instruction`, `DeviceSpec`)
- OpenQASM 2 and 3 frontend and emitter, built on [`openqasm`](https://pypi.org/project/openqasm) 3.x ([repository](https://github.com/qevedo/openqasm))
- Lowering to any device's native gates with the fewest gates (Euler and KAK synthesis, optimal two-qubit gate counts) and peephole optimization, phased X rotations included (IQM's `{r, cz}`: 0.946× Qiskit's two-qubit gates and 0.545× its gates in all on the benchmark, [results](benchmarks/compilation/README.md#phased-x-rotations-iqms-gate-set))
- Real machines by name (`qcc devices`: IBM Heron, Nighthawk and Eagle processors, IonQ Forte, Quantinuum H2 and Helios), layouts of any size (line, ring, grid, heavy-hex), and any Qiskit backend: `qevedo.compiler.qiskit.compile(circuit, backend)` returns a circuit ready to run on it ([python/README.md](python/README.md#compiling-for-a-real-machine))
- Compiling with the circuit's ends known (`keep="state"` or `keep="counts"`, opt-in): every qubit starts in |0> and is measured at the end, so blocks there need fewer CXs (3–8% fewer two-qubit gates with `"counts"` on the benchmark with random product inputs, [results](benchmarks/compilation/README.md#with-the-ends-known))
- Measured circuits compile as well as unmeasured ones: final measurements are compiled apart and put back where the states end (all to all 0.920× the CXs of the measured benchmark before, 0.909× Qiskit's on the same measured circuits in geometric mean, [results](benchmarks/compilation/README.md#measured-circuits))
- Compiling for a backend's calibration: `qevedo.compiler.qiskit.compile(circuit, backend)` compiles the circuit for the whole machine and for its best regions of good qubits and couplers, moves each result to the qubits wired the same way where its estimated success (product of 1 − error over its gates and readouts) is highest, found by an exact search, and keeps the best (geometric mean on the benchmark's measured circuits, QCC in place → 0.4.32's move → 0.4.33: FakeFez 0.138 → 0.318 → 0.377, Qiskit level 3 0.276; directed-ECR FakeSherbrooke 0.054 → 0.060 → 0.115, Qiskit 0.072; about 5× the compile time on Heron, [results](benchmarks/compilation/README.md#a-machines-calibration))
- Machines of more than 128 qubits (IBM's 156-qubit Heron) get QCC's Pauli networks too, synthesized on a region around the layout, and SABRE's layout search also starts from compact layouts there: on the 156-qubit layout without calibration, the benchmark's 32 circuits take 4285 CXs (0.4.33 4982, 0.4.34 4341; Qiskit level 3 5246) and 4166 CZs (4742, 4226; Qiskit 5306), with no circuit above Qiskit in two-qubit gates, for about 1.5× 0.4.34's compile time ([results](benchmarks/compilation/README.md#a-large-machine))
- CLI: `qcc compile input.qasm -o out.qasm --device ibm_fez [--qasm-version 3]` (a device's name or a profile YAML)
- Multi-core (modular) quantum computers ([docs/MULTICORE.md](docs/MULTICORE.md)): mapping with Hungarian Qubit Assignment (HQA), a latency-aware HQA, FGP-rOEE and a naive mapper on any connected links between cores; routing inside each core with SABRE, optionally through fixed communication qubits; a timing model of links with a limited supply of EPR pairs; and benchmarks reproducing the published comparison and comparing with TeleSABRE
- A preprint draft on the multi-core work, generated from the benchmark results ([paper/](paper/))

The lowering and optimization passes run in a **Rust core** (`core/`, the
`qcc` crate), loaded by the Python package as `qevedo.compiler._core` through
PyO3 bindings (`python/src/`). The Python passes stay as the reference
implementation, and the tests check one against the other.

## Quick start

```bash
cd python
pip install -e ".[dev]"            # add -e ../../openqasm to use the sibling checkout
pytest
qcc compile examples/bell.qasm -o /tmp/bell_out.qasm --stats
```

See [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) and [python/README.md](python/README.md).

## Releases

A new version in `python/pyproject.toml` (and `python/Cargo.toml`) on
master, or a pushed tag `vX.Y.Z` that matches them, runs the tests, builds
the package, publishes it to PyPI through trusted publishing and creates the
tag and GitHub release (`.github/workflows/release.yml`). A run that fails
is retried up to three times (`retry-release.yml`).

## License

MIT. Copyright [Qevedo](https://qevedo.com)

[qcc-ti]: https://github.com/qevedo/qcc/actions/workflows/python.yml/badge.svg?branch=master
[qcc-tu]: https://github.com/qevedo/qcc/actions/workflows/python.yml
