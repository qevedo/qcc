# QCC: the Quantum Compiler Collection

A technology-agnostic quantum circuit compiler, part of the Qevedo packages:
it installs as `qevedo-compiler` and imports as `qevedo.compiler`.

## Install

```bash
pip install qevedo-compiler
```

For development, from a checkout (this builds the Rust core, so it needs a
Rust toolchain, from https://rustup.rs):

```bash
cd qcc/python
pip install -e ".[dev]"            # or: maturin develop --release
```

The Rust core lives in `../core` (`cargo test --release` there runs its own
tests); `src/` holds its Python bindings.

`openqasm` 3.x is installed from PyPI. To develop both together, also install
the sibling checkout: `pip install -e ../../openqasm`.

## Usage

```bash
qcc compile examples/bell.qasm -o /tmp/out.qasm --device qevedo/compiler/profiles/all_to_all.yaml
qcc compile program.qasm -o /tmp/out.qasm --qasm-version 3 -I lib/
```

From Python:

```python
from qevedo.compiler import compile_source, emit_qasm

circuit = compile_source(open("examples/bell.qasm").read())
print(emit_qasm(circuit))
```

The reference device profiles ship with the package, in
`qevedo/compiler/profiles/`.

Input can be OpenQASM 2 or 3. Programs are checked by `openqasm.analyze`
before lowering, so errors are reported with their location. The frontend
supports qubit and bit registers, gate calls with constant parameters
(broadcast over registers), measurements, resets, barriers, `let` aliases of
qubits and `const` values. Control flow, gate modifiers, classical variables,
timing and hardware qubits are rejected with an error until the IR supports
them. Gates defined by the program (or its own include files) are expanded
into their bodies; gates from `qelib1.inc` and `stdgates.inc` stay named so
the compiler can lower them optimally.

## Lowering to native gates

`compile_source` and `compile_file` rewrite every gate into the device
profile's `native_gates`, with the fewest gates:

- single-qubit gates through an Euler decomposition into the device's
  single-qubit basis (`rz`+`sx`, `rz`+`rx`, `rz`+`ry`, `rx`+`ry`, `u3`, or
  the phased X rotation `r(θ, φ)`, with `rz` or alone, as on IQM's
  machines: one `r` and at most one `rz`, or at most two `r`);
- two-qubit gates through a KAK decomposition into the device's two-qubit
  gate (`cx`, `cz`, `cy`, `ch`, `ecr`, `rxx`, `ryy`, `rzz` or `rzx`), using
  the minimal number of two-qubit gates (at most 3; on a `cx` device, 1 for
  `cz`, 2 for `crz` and 3 for `swap`);
- standard gates with a shorter textbook definition, and gates on three or
  more qubits, through their definitions.

After lowering, the circuit is optimized: rotations acting on the same
Pauli string are merged however far apart they are (rotation merging and
phase folding),
single-qubit runs are merged, gates cancel or merge across gates they
commute with, and every run of gates on one pair of qubits is resynthesized
as a single two-qubit unitary when that is cheaper, choosing among equally
short syntheses the one with the fewest gates inside the block. Two-qubit
interactions whose removal costs less than 10⁻⁹ in average gate infidelity
are dropped, as Qiskit's default does. Circuits made mostly of CX ladders
around few rotations, as Pauli exponentials are, are also synthesized again
from scratch as a Pauli network, which shares CNOTs between commuting
rotations, and kept if cheaper. On a benchmark of 24 circuits (QFT, QAOA,
Quantum Volume, GHZ, Heisenberg, adders, Clifford+T, random Hamiltonians)
this uses 0.932× the two-qubit gates of Qiskit's `optimization_level=3` and
0.874× its gates in all, and no more two-qubit gates on any circuit
([benchmarks/compilation](https://github.com/qevedo/qcc/tree/master/benchmarks/compilation)).

SWAP gates are removed by relabelling the qubits after them, and blocks that
are a SWAP away from fewer CX are synthesized that way, whenever the moved
qubits are measured last, so that the output is equivalent. With
`CompileOptions(relabel_outputs=True)` (`qcc compile --relabel-outputs`)
QCC does so for any circuit, as Qiskit does, and the result's
`output_permutation` says on which wire each qubit's state ends. On a device
that is not all-to-all, see below.

```python
from qevedo.compiler import CompileOptions, compile_source, get_device
from qevedo.compiler.device import DeviceSpec

ion_trap = DeviceSpec(name="ions", topology="all_to_all", qubits=4,
                      native_gates={"rx", "ry", "rxx"})
circuit = compile_source(open("program.qasm").read(), CompileOptions(device=ion_trap))
print(circuit.gate_counts())
```

## Compiling for a device

For a device whose qubits are not all coupled, give its couplings: QCC
optimizes the circuit, places it (with no SWAP at all when the circuit's
pairs fit the chip), routes it with SABRE, counting each SWAP for what it
costs once merged with the gates next to it, and optimizes it again on the
physical qubits, turning gates around on devices whose couplings have a
direction.

```python
from qevedo.compiler import CompileOptions, compile_source, get_device
from qevedo.compiler.device import DeviceSpec

chip = DeviceSpec(name="line", topology="linear_chain", qubits=5,
                  edges=[(0, 1), (1, 2), (2, 3), (3, 4)],
                  native_gates={"rz", "sx", "x", "cz"})
circuit = compile_source(open("program.qasm").read(), CompileOptions(device=chip))
print(circuit.initial_layout, circuit.output_permutation)  # where each qubit starts and ends
```

The result is on the device's physical qubits (a register `q`), and
`qcc compile --device profile.yaml` prints both layouts. On a 19-qubit
heavy-hex chip, QCC alone uses 13–15% fewer two-qubit gates than Qiskit's
`optimization_level=3` and 20–21% fewer gates in all
([benchmarks/compilation](https://github.com/qevedo/qcc/tree/master/benchmarks/compilation)).

## Compiling for a real machine

QCC ships the couplings and gates of real machines. `qcc devices` lists
them, and so does `list_devices()`:

```python
from qevedo.compiler import CompileOptions, compile_source, get_device, list_devices

print(list_devices())  # ibm_fez, ibm_torino, ionq_forte, quantinuum_helios, ...
circuit = compile_source(open("program.qasm").read(), CompileOptions(device=get_device("ibm_fez")))
```

```bash
qcc compile program.qasm -o out.qasm --device ibm_fez --stats
```

The IBM profiles (Heron r1, r2 and r3, Nighthawk, Eagle) are snapshots of each
machine's couplings, taken from the fake backends of `qiskit-ibm-runtime` by
`tools/make_ibm_profiles.py`. IonQ Forte and Quantinuum H2 and Helios couple
every pair of qubits; their profiles use the names QCC has for their gates
(each profile says which gate is which). `qevedo.compiler.devices` also builds
layouts of any size: `line`, `ring`, `grid`, `heavy_hex` and `all_to_all`.
`heavy_hex(8, 16)` is the layout of IBM's 156-qubit Heron processors, qubit
for qubit, and `grid(12, 10)` that of Nighthawk.

With Qiskit installed (`pip install qevedo-compiler[qiskit]`), QCC compiles a
Qiskit circuit for a backend of any provider, reading the machine's couplings
and gates as they are now:

```python
from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
from qevedo.compiler.qiskit import compile

backend = QiskitRuntimeService().backend("ibm_fez")
isa = compile(circuit, backend)                  # or compile(circuit, "ibm_fez"), with no account
counts = SamplerV2(mode=backend).run([isa]).result()[0].data.c.get_counts()
```

Here QCC does everything: lowering to the machine's gates, layout, routing
and optimization. The result is on the machine's physical qubits and keeps
the circuit's classical bits and registers, so counts read as they would for
the circuit you wrote. `isa.layout` says where each qubit starts and ends, as
Qiskit's own `transpile` reports it, so
`observable.apply_layout(isa.layout)` prepares an observable for an
Estimator. Couplers the backend reports as failed (an error of 1) are not used.
When the backend reports gate errors, the compiled circuit is then moved,
gate for gate, to the qubits wired the same way where its estimated
success (the product of 1 − error over its gates and readouts; idle errors
are not in it) is highest, by an exact search (`qevedo.compiler.calibration`,
since 0.4.32). Since 0.4.33 the circuit is also compiled for the machine's
best regions (connected sets of good qubits and couplers with as many
qubits as the circuit, and 2 and 4 more), each result moved the same way,
and the one most likely to succeed is kept; this takes about five times
as long on IBM's Heron snapshots. `regions=0` compiles for the whole
machine only (the counts then do not change with the move), and
`noise_aware=False` keeps the circuit where QCC's layout put it. `device_from_backend` gives the backend as a `DeviceSpec`, and
`from_qiskit` and `to_qiskit` convert circuits.

Machines whose only single-qubit gate is a phased X rotation, `r(θ, φ)`
(IQM's `{r, cz}`), compile the same way since 0.4.29. Not yet: control
flow, unbound parameters and delays (bind parameters first).

## Using the circuit's ends

A circuit that runs on a machine starts with every qubit in |0> and ends
with every qubit measured, and a compiler that keeps the whole unitary
uses neither. Since 0.4.30, `keep` says what the result must keep:

```python
from qevedo.compiler import CompileOptions, compile_source, get_device

options = CompileOptions(device=get_device("ibm_fez"), keep="counts")  # or "state"
circuit = compile_source(open("program.qasm").read(), options)
```

- `"unitary"` (the default): the whole unitary, as every compiler keeps it.
- `"state"`: only the state reached from |0...0> (up to a global phase).
  A two-qubit block on two qubits still in |0> only prepares a state (one
  CX), a block with one such qubit is an isometry (two CXs), diagonal
  gates on |0> go, and a qubit a block leaves in |0> (a SWAP with an idle
  qubit) stays known.
- `"counts"`: only the distribution of the measurements (of every qubit,
  for a circuit without any), from |0...0>. Besides the above, a block
  just before its qubits are measured may be off by a diagonal (two CXs),
  diagonal gates there go, and measured qubits may end on any wire, the
  measurements following them.

`qcc compile --keep counts` and `qevedo.compiler.qiskit.compile(circuit,
backend, keep="counts")` take it too; it needs the Rust core. On the
benchmark circuits after a layer of random single-qubit gates, it saves
2.5–2.8% of the two-qubit gates with `"state"` and 3–8% with `"counts"`
(the 16-qubit Heisenberg chain 180 → 157 CXs, Quantum Volume 16 on the
heavy-hex chip 735 → 701), never adds one, and takes 1.2–1.9× the time (medians)
with `"state"` and 3–7× with `"counts"`, which compiles the circuit with
and without its measurements
([benchmarks/compilation](https://github.com/qevedo/qcc/tree/master/benchmarks/compilation#with-the-ends-known)).
The result is checked against the contract it keeps, not the unitary: do
not use it for a circuit that will be composed with others, run backwards,
or started from another state.

## Inside Qiskit

From version 0.2.1, with Qiskit installed (`pip install qevedo-compiler[qiskit]`), QCC is also
an optimization stage for Qiskit's transpiler: Qiskit lays out, routes and
translates the circuit, and QCC optimizes it.

```python
from qiskit import transpile

compiled = transpile(circuit, backend, optimization_method="qcc")
```

On a 19-qubit heavy-hex chip with CX gates, this uses 3% fewer two-qubit
gates than Qiskit's level 3 and 16% fewer gates in all (61% on a QFT); with
CZ gates, 7% fewer two-qubit gates and 17% fewer gates in all; see
[benchmarks/compilation](https://github.com/qevedo/qcc/tree/master/benchmarks/compilation).

## Multi-core architectures

`qevedo.compiler.multicore` compiles circuits for modular quantum computers
made of several cores joined by quantum links, in Rust:

- **mapping**: before each timeslice, which core every qubit is in, with as
  few teleportations as possible: Hungarian Qubit Assignment (HQA, Escofet
  et al.), FGP-rOEE and a naive mapper, on cores linked all to all, in a
  line, a ring, a grid or any connected way;
- **routing inside the cores** (`map_and_route`): each core routed on its own
  coupling graph with SABRE, giving a circuit on physical qubits with SWAPs
  and teleportations, optionally through fixed communication qubits (ports);
- **timing**: how long the circuit takes when links make EPR pairs a few at
  a time, and `"hqa-latency"`, an HQA that plans for it.

```python
from qevedo.compiler.multicore import Timing, map_and_route, map_to_cores

mapping = map_to_cores(open("circuit.qasm").read(), cores=4, qubits_per_core=10)
print(mapping.communications)            # teleportations

result = map_and_route(open("circuit.qasm").read(), cores=4, qubits_per_core=9,
                       chip="grid:3x3", topology="line", ports="central",
                       method="hqa-latency", timing=Timing(link_capacity=2))
print(result.teleportations, result.swaps, result.schedule().duration)
```

It reproduces Escofet et al.'s comparison (HQA needs 1.24× fewer
teleportations than FGP-rOEE), and on TeleSABRE's own device and circuits,
HQA with ports uses 0.26× its EPR pairs and 0.51× its SWAPs. See
[docs/MULTICORE.md](https://github.com/qevedo/qcc/blob/master/docs/MULTICORE.md)
for the model, the methods and every benchmark.

## Tests

```bash
pytest
```
