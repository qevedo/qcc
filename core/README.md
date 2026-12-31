# qcc: the Rust core of qevedo-compiler

This crate does the compiler's heavy lifting. The Python package
(`../python`) parses OpenQASM, describes devices and calls into it through
PyO3 (`../python/src/lib.rs`); `../wasm` compiles it for the browser
(the decomposition playground on qevedo.com).

```bash
cargo test --release                              # all tests
cargo run --release --example multicore -- 100 10 # compare multi-core mappers
```

## Map of the code

| module | what it does |
|---|---|
| `ir.rs` | the instruction list every pass works on; an instruction owns no heap memory in the usual case (known names are `&'static str`, up to three qubits and parameters inline) |
| `device.rs` | compiling for a device whose qubits are not all coupled: optimize, lay out, route, optimize again; Pauli networks on the chip's pairs, of the whole circuit or window by window, on a region around the layout for chips beyond 128 qubits |
| `passes.rs` | the default pipeline: lowering, phase folding, single-qubit merging, commutative cancellation, two-qubit block resynthesis |
| `commuting_blocks.rs` | gathering two-qubit blocks on the same pair through gates that commute out of the way (before block resynthesis; `gather_blocks_counting` with a compilation's remembered CX counts); carrying the end of a block forward, or the start of one back, through single-qubit gates and commuting gates into the next block on its pair (`carry_through`, after resynthesis, on final results) |
| `phase_folding.rs` | merging rotations that act on the same parity, however far apart |
| `pauli_network.rs` | circuits read as Pauli rotations and synthesized again, greedily (for Pauli exponentials), all-to-all or on a chip's coupled pairs, with the Clifford left at the end synthesized on them too (Steiner trees) |
| `symmetric_blocks.rs` | moving single-qubit gates through blocks whose Weyl point is symmetric (XX + YY + ZZ, and a lone CX: a Z rotation on its control, an X rotation on its target) |
| `pauli_pairs.rs` | pairs of Paulis around two-qubit gates they commute with (X on a CX's target, Z on its control or a CZ), chosen per wire by dynamic programming to make the single-qubit runs cheapest (on final results); and, once at the very end (`insert_rotation_pairs`), pairs of rotations about those axes, at angles that remove outer rotations of nearby runs |
| `boundary.rs` | compiling with the circuit's ends known (`keep="state"` or `"counts"`, opt-in): every qubit starts in \|0> and is measured at the end, so blocks at the start prepare states (1 CX) or isometries (2 CXs), blocks before measurement may be off by a diagonal (2 CXs), and diagonal gates there go; runs on a compilation's output, then the pipeline again |
| `permutation.rs` | SWAP elision: removing SWAP gates by relabelling the qubits after them (block resynthesis in `passes.rs` can also elide the SWAP inside a block); final measurements split off a circuit and put back where the states end (`final_measurements`, `measured_where_they_end`) |
| `lower.rs` | lowering one gate to the device's native gates (definitions or synthesis, whichever is cheaper), and the two-qubit syntheses one compilation shares across its pipelines (`SynthesisCache`), or a second, aligned set of them (`SynthesisCache::aligned`, `aligned_beside`), with the CX counts gathering asks for (`CxCounts`) |
| `gates.rs` | matrices of the standard gates |
| `linalg.rs` | small fixed-size complex matrices (2×2, 4×4) |
| `one_qubit.rs` | optimal single-qubit synthesis (Euler angles) per native basis, phased X rotations (`r`) included |
| `two_qubit.rs` | two-qubit synthesis: KAK decomposition, templates (three-CX ones also with every CX on the same control: `TwoQubitSynth::aligned`), moving rotations across gates (for phased X bases also π rotations about any axis, `move_flips`) |
| `numeric.rs` | numerically found decompositions for iSWAP-like native gates |
| `decompose.rs` | decompose one gate or unitary and check it (used by the playground) |
| `routing/` | routing on a chip whose qubits are not all coupled: coupling graphs, perfect layouts and SABRE (see `routing/mod.rs`) |
| `multicore/` | mapping circuits onto multi-core architectures: HQA and baselines, then routing inside each core (see `multicore/mod.rs` and `../docs/MULTICORE.md`) |
| `parallel.rs` | independent candidates side by side on all cores, with results in the order of the work (the same output whatever the threads do); `map_distinct` computes each distinct item once and shares the result with its copies |
| `rng.rs` | a small seeded random generator |
| `hashing.rs` | a fast deterministic hasher (FxHash) for the passes' internal maps |
| `testing.rs` | helpers for the unit tests |

The Python passes in `../python/qevedo/compiler/passes/` are a readable
reference implementation of the same pipeline; `../docs/ARCHITECTURE.md`
describes both.
