# Compilation benchmark

QCC against Qiskit, pytket and UCC on the same circuits, compiled for an
IBM-style gate set, {rz, sx, x, cx}, with every qubit coupled to every other
(no routing).

```bash
pip install qiskit pytket ucc     # besides qevedo-compiler; UCC needs Python 3.12–3.13
python benchmarks/compilation/run.py [--sizes 8 16 32]
```

- `circuits.py` builds seven families with Qiskit, seeded: QFT, QAOA (MaxCut
  on a random 3-regular graph, two layers), Quantum Volume, GHZ, a
  Trotterized Heisenberg chain, Cuccaro's adder and random Clifford+T
  layers. Each goes to every compiler as the same OpenQASM 2.
- `run.py` compiles them with QCC's default pipeline (relabelling outputs,
  as Qiskit and pytket do), Qiskit's `transpile` at optimization level 3,
  pytket's `FullPeepholeOptimise` plus a rebase, and UCC's `compile`, and
  writes `results/compilation.csv`. Times leave out
  reading the input. Outputs of up to 10 qubits are checked against the
  input's unitary (up to a global phase); all pass.

`check.py` runs in CI on every pull request and push
(`.github/workflows/benchmarks.yml`): it compiles every circuit with QCC,
checks the small ones, and fails if any uses more gates than recorded in
`results/compilation.csv`, with Qiskit 2.6.0, which built the recorded
circuits. When QCC improves, rerun `run.py` to record it.

`plugin.py` compares Qiskit with and without QCC as its optimization stage
(below). `measured.py` compiles the same circuits measured at the end, as
they run on a machine (Measured circuits, below). `ends.py` compiles with the circuit's ends known (`keep="state"` and
`keep="counts"`, below). `calibrated.py` compiles the measured circuits for
five IBM calibration snapshots and scores each output's estimated success
(A machine's calibration, below). `large.py` compiles them for IBM's
156-qubit layout (A large machine, below). `heldout.py` compiles the 22 held-out random Hamiltonians (6–16
qubits, seeds 100n + 7 and 100n + 8) onto the chip of `device.py` and checks
them; the held-out totals of the chip network changes below come from it
(0.4.17: 10068 CNOTs with CX, 9963 CZs with CZ). With `--family clifford_t`
it compiles 12 held-out random Clifford+T circuits (6–16 qubits) instead
(0.4.19: 4645 CNOTs, 4378 CZs; 0.4.20: 4631, 4372; 0.4.22: 4356, 4167; 0.4.24: 4356 CNOTs and 8859 gates in all, from 8873). `small.py` compiles 30
held-out circuits of 3 to 6 qubits, all-to-all or on the chip, with QCC and
Qiskit (see Small circuits, below). `paired.py OLD_PYTHON NEW_PYTHON`
compiles every job of these scripts (300: the benchmark all-to-all and on
the chip, the plugin's inputs, the held-out and small circuits, CX and CZ)
with two builds of QCC installed in two environments, side by side:
it reports the jobs whose outputs differ and, per group, the new build's
time over the old one's (interleaved, one warm-up, medians of `--reps`).

The suite follows the kinds of circuits of
[ucc-bench](https://github.com/unitaryfoundation/ucc-bench), but its code and
circuits are written here: ucc-bench is AGPL-licensed, this repository MIT.

## Results

Two-qubit gates / all gates (a 4-vCPU Intel Xeon VM at 2.8 GHz, Qiskit 2.6.0,
pytket 2.18.5, UCC 0.4.12):

| circuit | qubits | QCC | Qiskit | pytket | UCC |
|---|---|---|---|---|---|
| QFT | 8 | 56 / 108 | 56 / 129 | 56 / 129 | 68 / 357 |
|  | 16 | 238 / 405 | 238 / 510 | 240 / 513 | 262 / 1285 |
|  | 32 | 686 / 1125 | 686 / 1454 | 962 / 1994 | 734 / 3593 |
| QAOA | 8 | 48 / 156 | 48 / 174 | 48 / 174 | 48 / 306 |
|  | 16 | 96 / 310 | 96 / 346 | 96 / 342 | 96 / 618 |
|  | 32 | 192 / 612 | 192 / 684 | 192 / 686 | 192 / 1239 |
| Quantum Volume | 8 | 72 / 472 | 72 / 472 | 72 / 731 | 72 / 753 |
|  | 16 | 369 / 2294 | 369 / 2294 | 369 / 3961 | 369 / 3708 |
|  | 32 | 1479 / 9034 | 1479 / 9034 | 1479 / 15749 | 1479 / 14822 |
| GHZ | 8 | 7 / 10 | 7 / 10 | 7 / 10 | 7 / 21 |
|  | 16 | 15 / 18 | 15 / 18 | 15 / 18 | 15 / 29 |
|  | 32 | 31 / 34 | 31 / 34 | 31 / 34 | 31 / 45 |
| Heisenberg | 8 | 84 / 267 | 84 / 356 | 84 / 434 | 84 / 674 |
|  | 16 | 180 / 559 | 180 / 760 | 180 / 914 | 180 / 1450 |
|  | 32 | 372 / 1143 | 372 / 1568 | 372 / 1874 | 372 / 3002 |
| Adder | 8 | 37 / 104 | 49 / 117 | 46 / 129 | 49 / 424 |
|  | 16 | 85 / 244 | 113 / 273 | 106 / 301 | 113 / 988 |
|  | 32 | 181 / 524 | 241 / 585 | 226 / 645 | 241 / 2116 |
| Clifford+T | 8 | 73 / 271 | 77 / 308 | 73 / 280 | 77 / 871 |
|  | 16 | 148 / 476 | 155 / 550 | 148 / 495 | 155 / 1743 |
|  | 32 | 308 / 988 | 316 / 1104 | 310 / 1039 | 316 / 3450 |
| Hamiltonian | 8 | 101 / 284 | 191 / 474 | 178 / 403 | 191 / 1986 |
|  | 16 | 313 / 781 | 393 / 972 | 390 / 887 | 393 / 4186 |
|  | 32 | 687 / 1499 | 740 / 1789 | 737 / 1681 | 740 / 7739 |

Geometric means over the 21 circuits, relative to Qiskit, and median time:

| compiler | two-qubit gates | all gates | median time |
|---|---|---|---|
| QCC | 0.923× | 0.863× | 5 ms |
| Qiskit | 1.000× | 1.000× | 10 ms |
| pytket | 0.998× | 1.093× | 1497 ms |
| UCC | 1.015× | 2.400× | 29 ms |

- QCC uses the fewest gates of the four compilers: 7.7% fewer two-qubit gates
  than Qiskit (0.923×) and 13.7% fewer gates in all, and no more two-qubit
  gates than Qiskit on any circuit. Phase folding
  (`core/src/phase_folding.rs`) does most of it on the arithmetic: on the
  adder it and gathering (below) remove 25% of the two-qubit gates (181
  against Qiskit's 241 and pytket's 226 at 32 qubits), and on the QFT, QAOA and Heisenberg chain QCC
  leaves 7–25% fewer gates in all than Qiskit.
- On one Trotter step of a random Hamiltonian (`hamiltonian` in
  `circuits.py`: Pauli strings of weight 2–6, with Qiskit's CX ladders), the
  Pauli network (`core/src/pauli_network.rs`) builds the circuit again with
  shared CNOTs: 101 against Qiskit's 191 at 8 qubits, 313 against 393 at
  16 and 687 against 740 at 32, with fewer gates in all too (286 against
  474, 790 against 972 and 1511 against 1789; pytket leaves 887 at 16 and
  737 / 1681 at 32). Single-qubit gates used to be its weakness (1285
  in all at 16 qubits, more than Qiskit): the local Cliffords that set up
  each CX are no longer undone after it, each CX is placed whichever way
  round needs fewer of them, basis changes use √X rather than H, and eight
  syntheses with differently seeded tie-breaking (as pytket's
  GreedyPauliSimp offers with `trials`) run side by side (twelve since
  0.4.7, below). On 15 other random
  Hamiltonians of 6 to 24 qubits this left a geometric mean of 0.934× the
  CNOTs and 0.779× the gates of 0.4.0, and more of neither on any.
- QCC keeps a network only when it needs no more two-qubit gates and no
  more gates in all than the direct compilation, and judges each trial on
  its own (0.4.7): at 32 qubits the trial with the fewest CNOTs (663) needs
  1581 gates in all, more than the direct compilation's 1555, and before
  0.4.7 that trial was the only one judged, so the direct compilation was
  kept (740 / 1555). The greedy synthesis also charges each local Clifford
  a candidate CX needs; with the usual charge, a hundredth of a weight, it
  only breaks ties. Four more trials (seeds 0–3) charge a tenth of a
  weight, giving up a few CNOTs for fewer single-qubit gates: at 32 qubits
  one of them gives 687 / 1511, which is kept; at 8 qubits 101 / 286
  (against 107 / 293); at 16 the usual trials stay best (the larger charge
  finds 335 CNOTs there). The eight usual trials still run, so a circuit
  can only get cheaper. On 15 random Hamiltonians of 6–24 qubits not used
  for tuning (seeds other than the benchmark's), this left 0.981× the
  CNOTs and 0.980× the gates of 0.4.6, and more of neither on any; it costs
  1.3–1.5× the time on the Hamiltonians (32 qubits: 0.33 → 0.40–0.45 s,
  medians of five, side by side), and nothing on the other circuits, where
  no network is tried.
- Qiskit, pytket and QCC all remove the QFT's final SWAPs by relabelling the
  output qubits (3 CX per SWAP: 12, 24 and 48); `run.py` asks QCC to with
  `relabel_outputs=True` and checks its outputs with the permutation it
  reports. By default QCC only does so when the moved qubits are measured
  last, as an OpenQASM file cannot say that its qubits were relabelled.
- Where it may relabel, QCC's block resynthesis is also permutation-aware:
  a block U that is a SWAP away from needing fewer CX (a CX each way is a
  SWAP and one CX) is synthesized as SWAP·U, and the SWAP elided.
- Blocks on the same pair that a gate on one of their qubits and a third
  keeps apart are gathered when that gate commutes out of the way
  (`core/src/commuting_blocks.rs`, as tket's Clifford simplification does
  for CXs), and single-qubit gates are traded through each lone CX, a Z
  rotation on its control and an X rotation on its target, to make the
  runs around it cheapest (`core/src/symmetric_blocks.rs`). On Clifford+T
  that took the 16-qubit circuit from 154 / 525 to 150 / 505 and the
  32-qubit one from 313 / 1074 to 310 / 1034. Since 0.4.11 the end of a
  block can also be carried into the next block on its pair through the
  gates between (`carry_through`, see "On a chip" below): 148 / 499 at 16
  qubits, as many CNOTs as pytket (148 / 495), and 308 / 1030 at 32. Since
  0.4.13 Pauli pairs (below) took them to 148 / 484 and 308 / 1009, 11
  and 30 gates fewer than pytket (148 / 495, 310 / 1039). The Hamiltonian lost 2–13 gates (792 → 790 at
  16 qubits, 1568 → 1555 at 32).
- Pauli pairs (`core/src/pauli_pairs.rs`, 0.4.13): where a Pauli on one
  qubit commutes with a two-qubit gate (X with a CX's target, Z with its
  control), the gate equals that Pauli, the gate and the Pauli again, and
  each Pauli merges into the run on its side. Done along a wire through
  several gates, this carries an X that a block's synthesis left alone
  between two CXs to a run further on that absorbs it for free, or to
  another X. Each wire is solved exactly, by a dynamic programme over its
  runs (Qiskit's `Optimize1qGatesSimpleCommutation` moves gates one
  commutation at a time, into runs that exist). Two-qubit gates are
  untouched; gates in all: QAOA 634 → 615 at 32 qubits, the Heisenberg
  chain 1173 → 1143, Clifford+T 1030 → 1009, the Hamiltonian 1511 → 1504;
  1% fewer gates over the benchmark in geometric mean, and 2% fewer with
  CX on the chip's Heisenberg chains. No circuit got costlier, nor any of
  132 other compilations (other sizes and seeds, all-to-all and on the
  chip, CX and CZ: 65 have fewer gates).
- Rotation pairs (0.4.14, the same file): a whole axis commutes with a
  CX's target (X), its control and a CZ (Z), so any rotation D about it
  can be paired around the gate (G = D† G D), not only its Pauli. The
  last pass of a compilation offers, at each gate, the rotations that
  would remove an outer rotation of one of the nearest runs it reaches
  along the wire (and the identity and the Pauli, so it is never worse
  than Pauli pairs), and solves each wire exactly over those choices with
  the same dynamic programme. It runs once on the final result, after
  every choice between circuits is made, so no two-qubit gate count moves
  and no circuit gets more gates: Clifford+T 274 → 271, 484 → 476 and
  1009 → 988 gates (pytket 280, 495, 1039), QAOA 312 → 310 and 615 →
  612, the Hamiltonian 286 → 284, 786 → 781 and 1504 → 1499; all gates
  0.866× → 0.863× of Qiskit in geometric mean. Run inside the pipeline
  instead it made the adder's circuit without gathering cheaper in all
  gates, and gathering's keep rule went back to 40 / 92 / 196 CNOTs.
- On the adder, gathering leaves 37, 85 and 181 CNOTs instead of 40, 92
  and 196. Until 0.4.13 it also left 108, 252 and 540 gates in all instead
  of 105, 245 and 525, and QCC keeps a gathered circuit only when it needs
  no more two-qubit gates and no more gates in all, so it was refused. The
  excess was exactly the gathered circuits' X gates (3, 7 and 15), left by
  the SWAPs elided from the gathered blocks; Pauli pairs absorb them, and
  the gathered circuits are now kept: 37 / 104, 85 / 244 and 181 / 524,
  7.5–7.7% fewer CNOTs and a gate fewer in all. On the 6 other adders of
  the held-out set (6–24 qubits) the same: 7–8% fewer CNOTs.
- On Quantum Volume, QCC and Qiskit leave the same gates. Synthesizing each
  two-qubit block for its place in the circuit (`Objective::InCircuit` in
  `core/src/two_qubit.rs`: fewest gates between its first and last two-qubit
  gates, as the outer ones merge with their neighbours') saves 1% there over
  synthesizing it alone.
- On the Heisenberg chain, moving single-qubit gates through its symmetric
  XX + YY + ZZ blocks (`core/src/symmetric_blocks.rs`) saves another 8–9%
  of the gates: 1173 at 32 qubits (1143 with Pauli pairs), against
  Qiskit's 1568.
- QCC is faster than Qiskit on most circuits (19 of 24 in the 0.4.14 run;
  a median of 5 ms, against 10), but slower on the Hamiltonian at 8 and 32
  qubits (126 against 18 ms at 32), where it also tries the
  Pauli networks (twelve of them, side by side) and runs the whole
  pipeline on each; on Quantum Volume at 16 and 32 qubits (114 against 60 ms at 32),
  where most of the work is resynthesizing generic two-qubit blocks (on
  all cores, of which this machine has four); and on Clifford+T at 32
  qubits (19 against 14 ms), where carrying gates
  between blocks (0.4.11, see "On a chip") finds moves and the blocks it
  changes are synthesized and finished again. Pauli pairs cost 1–6% of
  the time where they act (paired against 0.4.12: Clifford+T 32 17.9 →
  19.0 ms, the Hamiltonian 32 132 → 134 ms, the adder 32 6.3 → 6.5 ms). Rotation pairs (0.4.14) cost 1.03× the time in geometric mean all-to-all (paired against 0.4.13, medians of 11; up to about a tenth on the 32-qubit QFT, whose runs mostly border CX targets, the slower case) and nothing measurable on the chip (1.00×, medians of five). Times are single compilations and vary between
  runs on this VM by up to a fifth on circuits of a few milliseconds.
- 0.4.3 made every circuit faster without changing a gate (the outputs are
  identical): a median of 11 compilations of each circuit, 0.4.2 and 0.4.3
  side by side on this machine, gave 0.73× the time in geometric mean, and
  0.56–0.92× on each; Quantum Volume at 32 qubits went from 230 to 155 ms,
  the Rust core's share from about 165 to 95 ms. Counting single-qubit gates
  (what two-qubit synthesis does most, for every way of moving a rotation
  across a gate) now reads the Euler angles' tests off the unitary's entries
  instead of computing the angles with `atan2` (`Shape` in
  `core/src/one_qubit.rs`); phase folding keeps parities as short lists of
  variables rather than bitsets over thousands of them; rotation merging
  updates its Clifford's images on the qubits a gate touches only; and block
  resynthesis works out each block's unitary and CX counts once instead of
  three times. Of the rest, about a third of the time at 32 qubits is the
  Python wrapper around the core (converting and copying the instructions).
- 0.4.9 is faster again with the same outputs (160 compilations, every
  circuit all-to-all, on the chip and inside Qiskit, with CX and CZ,
  compared byte for byte). An instruction in the Rust core no longer owns
  heap memory: its name is a `&'static str` for every gate name the compiler
  knows and its qubits and parameters are stored inline up to three
  (`core/src/ir.rs`), where a `String` and two `Vec`s made each copy,
  relabelling or rebuilt gate two or three allocations: allocating and
  freeing were 27% of the core's instructions on the 32-qubit Quantum Volume
  circuit, and are 10% now. Its internal maps hash with FxHash instead of
  SipHash (`core/src/hashing.rs`), and the Python wrapper pauses the cyclic
  garbage collector while instructions cross to and from the core
  (`paused_gc` in `python/qevedo/compiler/passes/native.py`): the crossing's
  tens of thousands of short-lived objects set off collections that walked
  every object in the process, 15–20 ms of the 32-qubit Quantum Volume
  circuit (measured with and without). Against 0.4.8 side by side (best of
  two medians of 11, all-to-all with CX): 0.85× the time in geometric mean,
  Quantum Volume at 32 qubits 149 → 92 ms (callgrind: 1.09 → 0.91 billion
  instructions in the core alone), at 16 30 → 23 ms, the 32-qubit Clifford+T
  16.6 → 12.9 ms; GHZ, under half a millisecond, unchanged. On the chip
  (best of two medians of five) 0.93× with CX and 0.83× with CZ; the
  16-qubit Hamiltonian with CZ 1.79 → 1.42 s.
- 0.4.10 makes the Hamiltonians 2–3× faster to compile, again with the
  same outputs (142 compilations compared byte for byte: every circuit
  all-to-all, on the chip and inside Qiskit, with CX and CZ, and 15 random
  Hamiltonians of 6–24 qubits not in the benchmark). The Pauli network's
  greedy synthesis scores nine candidate gates on up to 64 pairs of qubits
  for every gate it places, and applied each candidate's gates to the 16
  pairs of letters it could meet every time: what a candidate does to the
  letters of its two qubits does not depend on which two they are, so it
  is now a table worked out once (`candidate_tables` in
  `core/src/pauli_network.rs`), and the nine scores are summed in one pass
  over the rotations ahead, each in the same order as before, so each
  score is the same number. √X is conjugated in one step instead of as
  H·S·H. Moving gates through blocks (`core/src/symmetric_blocks.rs`) keeps
  each pass's KAK decompositions by the block's matrix (on the 32-qubit
  Hamiltonian, 1 108 decompositions instead of 15 003: most blocks are a
  lone CX), and skips a CX's side whose runs cost nothing already.
  Instructions in the Rust core alone, on the 32-qubit Hamiltonian
  (callgrind): 14.4 → 3.4 billion, of which the network synthesis 12.0 →
  1.4 billion. Against 0.4.9 side by side (best of two medians of 11), the
  Hamiltonian took 0.59× / 0.37× / 0.32× the time at 8 / 16 / 32 qubits
  with CX (32 qubits: 340 → 110 ms) and 0.71× / 0.52× / 0.42× with CZ;
  0.94× over the other circuits (noise: a few that read up to 1.16× were
  0.9–1.0× in 101-run medians). On the chip, where the routing and the
  repeated CZ rounds dominate, 0.96× with CX and with CZ in geometric mean
  (the 16-qubit Hamiltonian 438 → 376 ms with CX, 1.45 → 1.37 s with CZ).
- Like Qiskit's default, QCC drops two-qubit interactions whose removal
  costs less than 10⁻⁹ in average gate infidelity (the QFT's tiniest
  controlled phases); see `core/src/two_qubit.rs`.

## Phased X rotations (IQM's gate set)

`python benchmarks/compilation/run.py --gates r cz` compiles the same 24
circuits for `{r, cz}`, all to all, where `r(θ, φ) = Rz(φ) Rx(θ) Rz(-φ)` is
the only single-qubit gate (IQM's `prx`), and writes
`results/compilation_r_cz.csv` (same VM, Qiskit 2.6.0 with
`basis_gates=["r", "cz"]` at optimization level 3, pytket 2.18.6 with
`FullPeepholeOptimise` and `AutoRebase({PhasedX, CZ})`, UCC 0.4.12 with
`target_gateset={"r", "cz"}`). All 32 outputs of up to 8 qubits match their
input's unitary. Two-qubit gates / all gates:

| circuit | qubits | QCC | Qiskit | pytket | UCC |
|---|---|---|---|---|---|
| QFT | 8 | 56 / 107 | 56 / 247 | 56 / 394 | 68 / 426 |
|  | 16 | 238 / 404 | 238 / 1015 | 240 / 1682 | 262 / 1678 |
|  | 32 | 686 / 1124 | 686 / 2887 | 962 / 6746 | 734 / 4923 |
| QAOA | 8 | 48 / 108 | 48 / 209 | 48 / 332 | 48 / 285 |
|  | 16 | 96 / 206 | 96 / 426 | 96 / 652 | 96 / 563 |
|  | 32 | 192 / 411 | 192 / 853 | 192 / 1308 | 192 / 1120 |
| Quantum Volume | 8 | 72 / 280 | 72 / 352 | 72 / 657 | 72 / 418 |
|  | 16 | 369 / 1385 | 369 / 1754 | 369 / 3348 | 369 / 2132 |
|  | 32 | 1479 / 5487 | 1479 / 6966 | 1479 / 13358 | 1479 / 8490 |
| GHZ | 8 | 7 / 23 | 7 / 37 | 7 / 37 | 7 / 50 |
|  | 16 | 15 / 47 | 15 / 77 | 15 / 77 | 15 / 106 |
|  | 32 | 31 / 95 | 31 / 157 | 31 / 157 | 31 / 218 |
| Heisenberg | 8 | 84 / 249 | 84 / 381 | 84 / 748 | 84 / 477 |
|  | 16 | 180 / 541 | 180 / 813 | 180 / 1616 | 180 / 1025 |
|  | 32 | 372 / 1125 | 372 / 1677 | 372 / 3352 | 372 / 2121 |
| Adder | 8 | 46 / 118 | 49 / 223 | 46 / 333 | 49 / 274 |
|  | 16 | 106 / 270 | 113 / 507 | 106 / 773 | 113 / 630 |
|  | 32 | 226 / 574 | 241 / 1075 | 226 / 1653 | 241 / 1342 |
| Clifford+T | 8 | 73 / 199 | 77 / 352 | 73 / 562 | 77 / 443 |
|  | 16 | 148 / 379 | 155 / 680 | 148 / 1096 | 155 / 838 |
|  | 32 | 307 / 795 | 316 / 1380 | 310 / 2290 | 314 / 1667 |
| Hamiltonian | 8 | 101 / 261 | 191 / 759 | 178 / 1142 | 191 / 1148 |
|  | 16 | 307 / 660 | 393 / 1551 | 390 / 2494 | 393 / 2345 |
|  | 32 | 657 / 1281 | 740 / 2935 | 737 / 4655 | 740 / 4367 |

| compiler | two-qubit gates | all gates | median time |
|---|---|---|---|
| QCC | 0.946× | 0.545× | 16 ms |
| Qiskit | 1.000× | 1.000× | 9 ms |
| pytket | 0.998× | 1.592× | 1020 ms |
| UCC | 1.015× | 1.347× | 12 ms |

- QCC writes a unitary as one `r` and no Z rotation when it can, and at
  most two `r` (`Basis1q::Rr` in `core/src/one_qubit.rs`; with `rz` too,
  one `r` and at most one `rz`): 0.545× Qiskit's gates in all, with as
  many or fewer two-qubit gates on every circuit. A lone CX is `r`, CZ,
  `r` (`move_flips` in `core/src/two_qubit.rs`).
- The Pauli network reads the circuit in `{rz, sx, x, cx}` for these
  machines (`lowered_to_cx` in `core/src/passes.rs`), as phased X
  rotations hide the Z rotations it looks for: the Hamiltonians keep the
  CNOT counts they have with CZ (101, 307, 657).
- Weakness: without a Z gate, phase folding finds no Z rotations, so the
  adder keeps 46 / 106 / 226 CZs here against 37 / 85 / 181 with
  `{rz, sx, x, cx}` (still no more than pytket, and fewer than Qiskit's
  49 / 113 / 241).
- This compares the compilers through Qiskit's documented `basis_gates`
  path; IQM's own Qiskit provider and its passes were not measured.

## Small circuits

`small.py` compiles 30 circuits of 3 to 6 qubits: QFT, QAOA, Quantum
Volume, the Heisenberg chain and the adder of `circuits.py` at those sizes,
and two random Clifford+T circuits and two random Hamiltonians per size
(seeds 6000 + 100n + 7 and + 8), with QCC alone and Qiskit's level 3,
checking every output (all-to-all against the unitary, on the chip against
the state). Totals, two-qubit gates / all gates (0.4.20 and, on the chip,
0.4.22; 0.4.25; 4-vCPU Xeon VM, Qiskit 2.6.0):

| target | gates | QCC 0.4.19 | QCC 0.4.20 | QCC 0.4.22 | QCC 0.4.25 | Qiskit |
|---|---|---|---|---|---|---|
| all-to-all | {rz, sx, x, cx} | 884 / 3176 | 834 / 2983 | 834 / 2983 | 834 / 2983 | 1121 / 4397 |
|  | {rz, sx, x, cz} | 874 / 4311 | 830 / 4121 | 830 / 4121 | 830 / 4111 | 1121 / 5783 |
| heavy-hex chip | {rz, sx, x, cx} | 1139 / 3596 | 1126 / 3574 | 1068 / 3401 | 1067 / 3382 | 2031 / 6174 |
|  | {rz, sx, x, cz} | 1132 / 5474 | 1122 / 5429 | 1102 / 5396 | 1102 / 5382 | 2067 / 9456 |

0.4.24 settled the chip CX results (1067 / 3386); 0.4.25's aligned
three-CX syntheses (see "Inside Qiskit") took 4, 10 and 14 more gates off
the chip CX, all-to-all CZ and chip CZ totals, no two-qubit gate count
changed.

The windowed candidates of 0.4.22 (see "On a chip") reach these circuits
too: on the chip 11 got fewer CNOTs with CX and 7 fewer CZs with CZ, none
more (a 4-qubit Clifford+T circuit 34 / 122 → 24 / 88, a 6-qubit
Hamiltonian 100 / 272 → 87 / 239); one with CZ has 1 CZ fewer and 3 more
gates in all (13 / 71 → 12 / 74). All-to-all nothing changes.

0.4.20 tries the Pauli network on every circuit acting on up to 6 qubits
that has a non-Clifford rotation (`promising` in
`core/src/pauli_network.rs`), not only on circuits with three or more CXs
per rotation, and keeps it, as before, only where it needs no more of
either count. On so few qubits the rotations' Pauli strings are short and
overlap, and the network's shared CXs pay even at about one CX per
rotation. All-to-all with CX, 11 of the 30 got cheaper and none costlier:
the 3-qubit Heisenberg chain 24 / 79 → 10 / 43, QAOA-4 24 / 76 → 18 / 68,
a 4-qubit Clifford+T circuit 36 / 130 → 21 / 86; with CZ, 9 cheaper, none
costlier. On the chip, where the network's routings also seed the chip's
own networks (in a group ranked apart, so the old candidates all stay), 4
got cheaper with CX and 3 with CZ; one with CX has 2 fewer CNOTs and 6 more
gates in all (36 / 116 → 34 / 122), as QCC's cost ordering puts two-qubit
gates first. On the held-out Clifford+T circuits of `heldout.py`, only
the two of 6 qubits changed: 89 → 79 and 77 → 73 CNOTs, 80 → 79 and
78 → 73 CZs (one of those 313 → 329 gates in all).

The limit of 6 comes from a tuning grid of 131 circuits of 3 to 10 qubits
(the same families, random Clifford+T at depths 20, 40 and 80 and random
Hamiltonians on other seeds), with the network tried on all: all-to-all
with CX it was kept on 42 of the 65 of 3 to 6 qubits (2203 → 1920 CXs) and
on 2 of the 66 of 7 to 10 (5578 → 5573). It costs time on the small
circuits it is tried on: paired against 0.4.19 (wheels, interleaved,
medians of 9, 5 on the chip), the 120 compilations above took 1.67× as long
in geometric mean: 2.64× all-to-all with CX (102 → 240 ms summed over the
30), 1.46× with CZ (308 → 442 ms), 1.53×
on the chip with CX (607 → 827 ms) and 1.31× with CZ (1637 → 1981 ms). The
largest ratios are on circuits of a few milliseconds all-to-all with CX
(QAOA-6 1.4 → 9.1 ms, the 5-qubit Heisenberg chain 2.2 → 14.6 ms); the
slowest compilation is still a 6-qubit Hamiltonian on the chip with CZ
(about 0.2 s, unchanged). The benchmark's rows (8 qubits and up) are byte
for byte the same, in the same time (1.03× all-to-all, 1.00× on the chip,
geometric means of the paired run).

Since 0.4.21 a trial whose network repeats another trial's exactly is
optimized once for both (`Shared` in `core/src/parallel.rs`): 86 of the
360 network trials of these 30 circuits (all-to-all, CX) repeat one, and
349 of the 1260 chip networks. The outputs are byte for byte the same (all
268 compilations of the paired run: the benchmark's rows, these 120 and the
held-out ones). Paired against 0.4.20 (wheels, interleaved, medians of 7,
3 on the chip), these 30 took 0.907× as long all-to-all with CX in
geometric mean (262 → 244 ms summed) and 0.939× with CZ (500 → 471 ms),
but 1.002× on the chip with CX and 0.982× with CZ: there the time is
mostly the chip networks' synthesis and the rounds, not the repeated work.
The rest of the network's cost on small circuits remains.

## Inside Qiskit

With `qevedo-compiler` installed, Qiskit can use QCC as its optimization
stage: `transpile(circuit, backend, optimization_method="qcc")` keeps
Qiskit's layout, routing and translation and replaces its optimizations with
QCC's (`python/qevedo/compiler/qiskit_plugin.py`). `plugin.py` transpiles the
8- and 16-qubit circuits at optimization level 3 onto a 19-qubit heavy-hex
chip, with and without it, and checks every output's state
(`results/plugin.csv`). Geometric means of Qiskit + QCC over Qiskit alone:

| gates | two-qubit gates | all gates |
|---|---|---|
| {rz, sx, x, cx} | 0.969× | 0.819× |
| {rz, sx, x, cz} | 0.927× | 0.825× |

- 0.4.25 also synthesizes three-CX blocks with their CXs all the same way
  round. QCC's usual form for a generic two-qubit unitary (Vatan and
  Williams, arXiv:quant-ph/0308006) turns its middle CX around; Qiskit's
  `TwoQubitBasisDecomposer` keeps all three on the same control. On its
  own neither needs more gates, but in a circuit Z rotations pass every CX
  on the same control and X rotations every CX on the same target, so the
  later passes find more with aligned CXs, and a SWAP routed next to a
  block can cancel against it. Neither form wins everywhere (as the only
  one, aligned syntheses took Quantum Volume here from 3164 to 3002 gates
  and the QFT at 16 qubits from 516 to 572), so the whole compilation is
  done again with them and kept only if no costlier in either count
  (`beside_aligned` in `core/src/passes.rs`, `TwoQubitSynth::aligned` in
  `core/src/two_qubit.rs`), and only when the usual compilation
  synthesized a three-gate block at all (otherwise both would be the same).
  With CX: Quantum Volume 3164 → 3002 and 554 → 542 gates (Qiskit alone
  3182 and 575), the Heisenberg chain 613 → 537 and 293 → 261 (Qiskit 760
  and 356). With CZ: Quantum Volume 4259 → 4198 and 698 → 683, the adder
  56 / 231 → 54 / 224, the QFT 1244 → 1242. No row got costlier. It costs
  the second compilation where one runs: 1.39× the plugin's time with CX
  and 1.67× with CZ in geometric mean (paired with 0.4.24's wheel,
  interleaved, medians of 5; 0.65 → 1.00 s and 2.65 → 5.06 s summed over
  the 16 rows).
- With CX, QCC removes 18% of the gates and 3% of the two-qubit gates (the
  16-qubit QFT: 1324 → 516 gates; the adder: 180 → 157 two-qubit gates).
  Until 0.4.23 Quantum Volume at 16 qubits got more gates than with
  Qiskit's own optimization (3203 against 3182). QCC's pipeline is not a
  fixed point of itself: its last passes (single-qubit gates moved through
  CXs, gates carried between blocks, Pauli and rotation pairs) leave runs
  and blocks that a second run finds. Since 0.4.24 a result for CX is
  optimized again while that makes it strictly cheaper, at most four times
  (`settled` in `core/src/passes.rs`): Quantum Volume 3203 → 3164 gates
  (Qiskit 3182) and 560 → 554 at 8 qubits, the Heisenberg chain 625 → 613
  and 297 → 293, the 8-qubit Hamiltonian 425 → 424 CXs; 8 of the 16 rows
  got cheaper, none costlier. It costs one or two more runs of the
  pipeline: 1.25× and 1.27× the plugin's time with CX in two paired runs
  (old against new wheel, interleaved, medians of 5; 0.46 → 0.63 s summed
  over the 16 rows). For CZ, whose results already go through rounds of
  the pipeline until it stops shrinking (below), settling found 1 gate
  over the 16 rows for 1.17× the time, and is not done.
- With CZ, QCC removes 17% of the gates and 7% of the two-qubit gates
  (the 16-qubit QFT: 380 → 348 CZs, 2022 → 1244 gates; the 16-qubit
  Hamiltonian: 1477 → 1294 CZs), and 15–16% of the gates on the Heisenberg
  chain (16 qubits: 992 → 844). Its XX + YY + ZZ blocks have a symmetric Weyl
  point, where the outer single-qubit gates of the KAK decomposition are
  not unique; QCC now picks them for each block and its neighbours
  (`symmetric_variants` in `core/src/two_qubit.rs` and
  `core/src/symmetric_blocks.rs`). Before, it gave this circuit a fifth more
  gates than Qiskit.

## On a chip

`device.py` compiles the 8- and 16-qubit circuits onto the 19-qubit
heavy-hex chip with QCC alone (`compile_circuit` with the chip's couplings:
it optimizes, lays out, routes and optimizes again; see
`docs/ARCHITECTURE.md`), with Qiskit at level 3, and with Qiskit using QCC as
its optimization stage, and checks every output's state
(`results/device.csv`; last run for 0.4.26, on a 4-vCPU Xeon VM). Geometric means over
Qiskit's level 3:

| gates | compiler | two-qubit gates | all gates | median time |
|---|---|---|---|---|
| {rz, sx, x, cx} | QCC | 0.842× | 0.781× | 118 ms |
|  | Qiskit + QCC | 0.969× | 0.819× | 53 ms |
| {rz, sx, x, cz} | QCC | 0.827× | 0.786× | 264 ms |
|  | Qiskit + QCC | 0.927× | 0.825× | 175 ms |

Qiskit's own median in the same run: 30 ms with CX, 33 ms with CZ (38 and
31 ms in the 0.4.25 run, 34 and
35 ms in the 0.4.24 run, 28 and
21 ms in the 0.4.23 run, 29 and 30 ms in the 0.4.22 run, 20 and 30 ms in the 0.4.19 run: medians of single
compilations move this much between runs on this VM). QCC's medians rose
with 0.4.19, which tries a network on the small rows too, and again with
0.4.22, which tries windows on every row with a rotation that needs SWAPs
(below), and fell a little with 0.4.23, which synthesizes the windows'
networks faster with the same outputs. 0.4.24 optimizes the cheapest
result for CX again while that makes it cheaper (`settled`, see "Inside
Qiskit"): 8 of the 16 CX rows have 1–6 gates fewer (the Heisenberg chain
267 → 263 and 559 → 555, the 16-qubit Hamiltonian 1959 → 1953), none
more, for 1.09× and 1.18× the time with CX in two paired runs (geometric
means, medians of 5; the Heisenberg chains, routed without SWAPs, 6 → 9
ms); on the 34 held-out CX compilations of `heldout.py` 19 got cheaper
(Hamiltonians 10036 / 20313 → 10031 / 20284, Clifford+T 4356 / 8873 →
4356 / 8859), none costlier, for 1.03× the time. CZ rows are as before.
0.4.25 compiles again with aligned three-CX syntheses (see "Inside
Qiskit") where the circuit on logical qubits needed a three-CX synthesis
(here Quantum Volume, the Heisenberg chain and the QFT), and keeps that
if no costlier: Quantum Volume at 16 qubits with CX 783 / 2781 → 735 /
2666 (6% fewer CXs; Qiskit 828), at 8 qubits 515 → 511 gates; with CZ
Quantum Volume 4044 → 4036 and the Heisenberg chain 877 → 868 at 16
qubits. No row got costlier, and the held-out circuits of `heldout.py`
are unchanged (it never runs there). Time, paired with 0.4.24's wheel
(interleaved, medians of 5): 1.29× on the chip rows in geometric mean
with CX (3.95 → 4.62 s summed) and 1.30× with CZ (8.20 → 9.67 s); the
rows it runs on take about twice as long (the QFT at 16 qubits with CZ
278 → 626 ms), the others as before. The 16-qubit Hamiltonian, the
slowest row, took 1.72 s with CX and 4.07 s with CZ in the 0.4.25 run
(Qiskit 0.10 and 0.13 s).
0.4.26 optimizes a CZ result once more, from its gates placed as late as
possible and with aligned syntheses, and keeps that if cheaper
(`read_again_late` and `as_late_as_possible` in `core/src/passes.rs`).
The rounds of the pipeline stop at a fixed point that depends on the
order the gates are read in: the 16-qubit QFT with CZ, at 1421 gates
after its rounds, came out at 1351 read again in its own order with
aligned syntheses, 1366 with its gates as early as possible and 1340 as
late as possible (1421 with the usual syntheses in either order). With
CZ: the QFT 1421 → 1340 gates (Qiskit 2022), Clifford+T 2699 → 2685 and
the Hamiltonian 3833 → 3830 at 16 qubits, the Hamiltonian 730 → 726 and
the Heisenberg chain 398 → 397 at 8; inside Qiskit (the plugin, which
runs the same step) the 8-qubit Hamiltonian 354 / 1283 → 351 / 1261, the
16-qubit Heisenberg chain 844 → 838, Clifford+T 2437 → 2434, the QFT 346
→ 345 and Quantum Volume 4198 → 4197. On the held-out circuits of
`heldout.py` with CZ, Hamiltonians 9937 / 38481 → 9935 / 38399 and
Clifford+T 4167 / 16972 → 4162 / 16907. No circuit got costlier; CX
results and `small.py` are unchanged (with CX it is not done: the late
order found 5 gates on one row, the 8-qubit QAOA). Time, paired with
0.4.25's wheel (interleaved, one warm-up, medians of 5): 1.10× on the
chip rows with CZ in geometric mean (11.00 → 11.58 s summed), 1.17×
inside Qiskit with CZ (5.06 → 5.99 s); CX outputs byte-identical (0.96×
and 0.97×, noise).

0.4.27 is faster with the same outputs: every one of the 300 compilations
of `paired.py` (the benchmark all-to-all and on the chip, the plugin's
inputs, `heldout.py` and `small.py`, with CX and CZ) is byte-identical to
0.4.26's. Gathering blocks through commuting gates prices every cut it
could make by the CX counts of the blocks it would leave, a KAK
decomposition each, on every candidate, in both pipelines, round after
round: on the 8-qubit Hamiltonian on the chip with CZ, 195 000 counts, a
fifth of the compilation's instructions, of which all but 18 000 had been
made before in the same compilation. A compilation now keeps them
(`CxCounts` in `core/src/lower.rs`, shared by its threads and by its
aligned second compilation and late reading), and within one gathering
remembers its commutation checks and multiplies out the joined blocks
from one cut to the others in one pass, in the same order, so the same
bits (`core/src/commuting_blocks.rs`). That row went from 24.5 to 16.9
billion instructions (callgrind, one core). Paired with 0.4.26's wheel
from PyPI (`paired.py`, interleaved, one warm-up, medians of 5), new time
over old in geometric mean: chip 0.993× with CX and 0.961× with CZ (11.54
→ 11.05 s summed), inside Qiskit 0.933× and 0.966×, all to all 0.981× and
0.925×; held-out Hamiltonians 0.968× with CX and 0.920× with CZ (45.2 →
40.9 s), held-out Clifford+T 0.994× and 0.933×; `small.py` 0.86–0.97×;
over all 300, 0.942× (108.0 → 100.7 s summed). The largest gains are on
the CZ rounds: a held-out 13-qubit Hamiltonian 3.27 → 2.32 s, the chip's
8-qubit Hamiltonian with CZ 0.81 → 0.65 s. Single rows read up to 1.18×
slower (the chip's 16-qubit Clifford+T with CX, 0.81 → 0.96 s), but
rerun with 11 repetitions it read 0.967× (0.80 → 0.77 s): noise of
4-thread wall times on this VM. The 16-qubit Hamiltonian with CZ, the
slowest row, still takes 4.4 s on the chip.

Two-qubit gates / all gates with CX:

| circuit | qubits | QCC | Qiskit | Qiskit + QCC |
|---|---|---|---|---|
| QFT | 8 | 80 / 132 | 102 / 188 | 92 / 144 |
|  | 16 | 353 / 520 | 356 / 1324 | 348 / 516 |
| QAOA | 8 | 86 / 231 | 97 / 232 | 95 / 207 |
|  | 16 | 178 / 397 | 187 / 445 | 183 / 402 |
| Quantum Volume | 8 | 111 / 511 | 108 / 575 | 108 / 542 |
|  | 16 | 735 / 2666 | 828 / 3182 | 828 / 3002 |
| GHZ | 8 | 7 / 10 | 7 / 10 | 7 / 10 |
|  | 16 | 15 / 18 | 15 / 18 | 15 / 18 |
| Heisenberg | 8 | 84 / 263 | 84 / 356 | 84 / 261 |
|  | 16 | 180 / 555 | 180 / 760 | 180 / 537 |
| Adder | 8 | 55 / 153 | 72 / 184 | 59 / 157 |
|  | 16 | 133 / 347 | 180 / 452 | 157 / 397 |
| Clifford+T | 8 | 175 / 456 | 249 / 546 | 249 / 475 |
|  | 16 | 693 / 1241 | 774 / 1394 | 772 / 1198 |
| Hamiltonian | 8 | 186 / 429 | 425 / 867 | 424 / 682 |
|  | 16 | 1006 / 1953 | 1463 / 2348 | 1463 / 1980 |

- QCC's own layout and routing do better than Qiskit's on the adder (133
  CNOTs against 180) and Clifford+T, and as well on the rest, give or take a
  few gates. GHZ and the Heisenberg chain fit the chip, and both find the
  layout that needs no SWAP.
- Its SABRE counts a SWAP right after a block on the same pair for the
  CNOTs it costs once merged into the block, as NASSC does (Liu, Li and
  Zhou, HPCA 2022). That, and 32 layout trials instead of 8, took 8% of the
  two-qubit gates off: on the 16-qubit QFT, 479 CNOTs became 357.
- Gathering blocks through commuting gates (`core/src/commuting_blocks.rs`)
  matters more after routing, where SWAPs sit next to blocks on other
  pairs: with CX it took the 16-qubit QFT from 357 to 353 CNOTs (Qiskit
  356), QAOA from 188 to 180 (Qiskit 187), the 16-qubit Hamiltonian from
  1403 to 1368, and with CZ the 16-qubit Clifford+T circuit from 765 to 722
  CZs (2.4–7% of the two-qubit gates on each). Inside Qiskit it took the
  QFT at 16 qubits from 380 to 348 CZs. Four rows got worse in one count or
  both, as the circuits that reach routing differ: with CX, Clifford+T at
  16 qubits (752 / 1251 against 751 / 1279); with CZ, the adder at 16 (150 /
  616 against 148 / 586), the Hamiltonian at 8 (336 / 1378 against 337 /
  1339) and the QFT at 16 (353 / 1422 against 357 / 1408). Since the
  repeated rounds above, the Hamiltonian at 8 is better on both (331 /
  1333, and 310 / 1119 since 0.4.7); the adder (149 / 615) still has more gates in all than before
  gathering, and the QFT had (353 / 1421) until 0.4.26 (353 / 1340).
- 0.4.11 carries gates between blocks on the same pair
  (`carry_through` in `core/src/commuting_blocks.rs`), where gathering
  cannot because the gates between do not commute with the blocks. Part
  of a block may commute with them once moved through the single-qubit
  gates between: `cx a,b; h b; cx b,c; cx a,b` is `h b; cx b,c` and then
  `cz a,b · cx a,b`, one CX on `{a, b}`, as `h b · cx a,b = cz a,b · h b`
  and the CZ commutes with the control of `cx b,c`. The pass carries the
  end of a block (from one of its last three two-qubit gates) forward into
  the next block on its pair, or the start of a block back into the
  previous one, crossing each single-qubit gate g as g D g† and each other
  gate only if it commutes with D as it stands there, and only where the
  two blocks then need fewer CX-like gates. It is coupling-safe, as gates
  stay on their pairs. It runs on results that will not be optimized
  again (after routing), after block resynthesis, and the carried circuit
  is kept only when it needs no more two-qubit gates and no more gates in
  all; for CZ the rounds below run without it until they stop shrinking,
  then with it, so no circuit can get costlier. On the chip with CX:
  QAOA 8 94 → 92 CNOTs, the adder 16 148 / 405 → 146 / 402, the
  Hamiltonian 345 / 648 → 335 / 639 at 8 qubits and 1336 / 2100 → 1321 /
  2099 at 16; with CZ, Clifford+T 16 692 → 691, the Hamiltonian 310 /
  1119 → 307 / 1103 at 8 and 1256 / 4454 → 1231 / 4208 at 16. Inside
  Qiskit: the adder 159 → 157 with CX; with CZ, Clifford+T 242 / 848 →
  240 / 840 and 741 / 2455 → 735 / 2439, the Hamiltonian 388 / 1318 →
  354 / 1288 at 8 and 1312 / 4416 → 1294 / 4434 at 16 (18 fewer CZs and
  18 more gates in all, as the CZ rounds keep a round with fewer
  two-qubit gates). No other row changed. On 82 other compilations
  (Hamiltonians, Clifford+T, QAOA, adders, QFTs and Heisenberg chains of
  6–24 qubits, all-to-all and on the chip, CX and CZ) 22 got fewer
  two-qubit gates and none more; two of them (CZ, on the chip) have 4–6
  fewer CZs and 2–12 more gates in all, as above. It costs time where
  moves are found: against 0.4.10 side by side (medians of nine
  all-to-all, five on the chip), 1.05× all-to-all and 1.07× on the chip in
  geometric mean; Clifford+T at 32 qubits all-to-all 14 → 27 ms, the
  16-qubit Hamiltonian on the chip with CZ 1.46 → 2.44 s, where the
  carrying rounds keep finding CZs to remove for four rounds.
- 0.4.13 adds Pauli pairs (`core/src/pauli_pairs.rs`; see the first
  section) at the end of each pipeline whose result is final, and for CZ
  once after the repeated rounds below: inside the rounds they changed
  which fixed point the rounds reached (the 16-qubit Hamiltonian with CZ
  ended at 1226 / 4229 instead of 1231 / 4208), and before routing they
  changed the routing (the adder at 16 qubits with CX: 146 / 402 →
  151 / 456). On the chip with CX: the Heisenberg chain 571 → 559 gates
  at 16 qubits, Clifford+T 512 → 507 at 8, the Hamiltonian 2099 → 2091 at
  16; with CZ: Clifford+T 2677 → 2668 and the Hamiltonian 4208 → 4203 at
  16. Inside Qiskit with CZ: the adder 613 → 597 and the QFT 356 → 346
  gates. No two-qubit gate count changed on the chip and no row got
  costlier.
- 0.4.14 adds rotation pairs (see the first section) once, on each
  candidate's final result, after the CZ rounds, so the rounds and the
  choice between candidates are as before. On the chip with CX: the adder
  151 → 148 and 402 → 395 gates, QAOA-16 403 → 401, the Hamiltonian
  636 → 634 and 2091 → 2089, Clifford+T 507 → 506 and 1207 → 1206; with
  CZ: Clifford+T-16 2668 → 2664, the Hamiltonian 1103 → 1099 and 4203 →
  4201, the adder-16 614 → 612, Quantum Volume 8 690 → 689. Inside Qiskit
  with CX: the adder 160 → 157 and 405 → 398, Clifford+T 478 → 475 and
  1202 → 1200, QAOA-16 404 → 402; with CZ: the Hamiltonian 1286 → 1283 and
  4421 → 4415, Quantum Volume 16 4266 → 4259. No two-qubit gate count
  changed and no row got costlier.
- 0.4.15 synthesizes Pauli networks on the chip's own pairs. Until then
  a network was synthesized on logical qubits, as if all were coupled, and
  routed after; its CXs land on pairs far apart, and on the 16-qubit
  Hamiltonian the network that needs 313 CNOTs all-to-all needed far more
  routed than the direct compilation's 1321, which was kept. Now, from
  each initial layout the routings found, the rotations are placed on the
  physical qubits and synthesized again by the same greedy method, with
  every CX that sets up a rotation on a coupled pair, chosen by what it
  does to each rotation's spanning tree on the chip (the minimum spanning
  tree of its qubits under the chip's distances) rather than to its
  weight, and with the Clifford left at the end routed after
  (`synthesize_on` in `core/src/pauli_network.rs`, `networks_on_chip` in
  `core/src/device.rs`); after a light cleanup, the trial needing fewest
  CXs and SWAPs is optimized as one more routed candidate, and kept only
  if cheapest. Architecture-aware synthesis of Pauli rotations is
  published work: Paulihedral (Li et al., ASPLOS 2022, arXiv:2109.03371)
  and Tetris (Jin et al., ISCA 2024, arXiv:2309.01905) synthesize each
  block along trees on the device; here the network's CXs are shared
  between rotations as in Rustiq, with the trees only scoring them. With
  CX the Hamiltonian goes 335 / 634 → 189 / 465 at 8 qubits and 1321 /
  2089 → 1078 / 1903 at 16 (Qiskit 425 / 867 and 1463 / 2348); with CZ
  307 / 1099 → 184 / 742 and 1231 / 4201 → 1095 / 4198 (Qiskit 427 /
  1720 and 1477 / 5357). No other row changed (only circuits of Pauli
  rotations are tried, as all-to-all). On 24 random Hamiltonians not used
  for tuning (6–16 qubits, two seeds each, on the chip with CX and CZ),
  every one got 15–35% fewer two-qubit gates (CX 8145 → 6004 CNOTs in all,
  CZ 7471 → 5799 CZs) and 22 of the 24 fewer gates in all (13551 → 12032
  and 26601 → 22044); one has 1015 / 1957 against 1273 / 1943, 14 gates
  more in all for 258 fewer CNOTs, as QCC's cost ordering puts two-qubit
  gates first. It costs time on those circuits: paired against 0.4.14
  (medians of five), the 16-qubit Hamiltonian 0.49 → 1.39 s with CX and
  2.05 → 3.00 s with CZ (Qiskit 0.1 s), the 8-qubit one 1.20× and 1.16×;
  48 syntheses (12 trials from each of four layouts) on 19 qubits, each
  with a spanning tree per Pauli and candidate pair. Trials from the first
  layout alone saved a fifth of that time but left 6562 CNOTs on the 24
  held-out circuits against 6004.
- 0.4.16 synthesizes the Clifford those networks leave at the end on the
  chip too. In 0.4.15 it was synthesized as if all qubits were coupled
  and routed: with it dropped altogether (not equivalent, a bound), 22
  random Hamiltonians of 6–16 qubits on the chip needed 9601 CNOTs
  instead of 10874, so it cost about a tenth. Now each row of the
  Clifford's tableau is decoupled in turn with CXs on coupled pairs only,
  its two images gathered onto one qubit along a Steiner tree of the
  qubits still free (the X image first or the Z image first, whichever
  needs fewer CXs), on the row and qubit needing fewest CXs, never a qubit
  whose removal would split the free ones (after Winderl et al.,
  "Architecture-Aware Synthesis of Stabilizer Circuits from Clifford
  Tableaus", arXiv:2309.08972; `clifford_on` in
  `core/src/pauli_network.rs`). Both endings are kept per trial and the
  best of each is optimized, so no circuit can get costlier. With CX the
  Hamiltonian goes 189 / 465 → 187 / 443 at 8 qubits and 1078 / 1903 →
  1063 / 1894 at 16; with CZ 184 / 742 → 181 / 730 and 1095 / 4198 →
  1030 / 3952. No other row changed. On the 22 held-out Hamiltonians
  (seeds 100n + 7 and 100n + 8, n = 6–16, not used for tuning): CX 10874
  / 21675 → 10463 / 21300, CZ 10589 / 40489 → 10214 / 39643 (−3.8% and
  −3.5% two-qubit gates); none got more two-qubit gates, 21 of 22 fewer
  with CX and 19 of 22 with CZ, while 5 with CX and 5 with CZ got more
  gates in all (at most 56 more, 1373 → 1429 for 29 fewer CNOTs, as QCC's
  cost ordering puts two-qubit gates first). It costs time on those
  circuits, a second Clifford synthesis and routing per trial and one more
  candidate optimized: paired against 0.4.15 (medians of five), the
  Hamiltonian 170 → 235 ms at 8 qubits and 1.45 → 1.67 s at 16 with CX,
  476 → 640 ms and 3.60 → 3.96 s with CZ; other rows within this VM's
  noise (0.84–1.14×), geometric means over the chip rows 1.07× with CX
  and 1.03× with CZ.
- 0.4.17 also places the network's rotations on the chip for the
  network itself. The trials of 0.4.15–0.4.16 started only from the
  layouts SABRE found for the circuit as written, CX ladders and all
  (from the first of them alone, 6562 CNOTs on 24 held-out Hamiltonians
  against 6004 from all, so the layout matters). `placement` in
  `core/src/pauli_network.rs` lowers the sum, over the rotations, of each
  one's spanning-tree cost on the chip once placed (what the synthesis
  scores), by exchanging two physical qubits while that lowers it: from
  each of SABRE's layouts, and from a greedy growth (the logical qubit in
  most rotations on the most central qubit, then next to the placed ones
  the qubit sharing most rotations with a placed neighbour, the placement
  of Vuorenkoski and Meijer-van de Griend, "Shortest Path in Pauli
  Forest", arXiv:2605.03545). The trials run from every layout, old and
  new, and the best of each ending from SABRE's layouts and from the new
  ones are all optimized, so no circuit can get costlier. With CX the
  Hamiltonian goes 187 / 443 → 186 / 430 at 8 qubits and 1063 / 1894 →
  1035 / 1957 at 16 (28 fewer CNOTs, 63 more gates in all, as QCC's cost
  ordering puts two-qubit gates first); with CZ 181 / 730 unchanged and
  1030 / 3952 → 1010 / 3833. No other row changed. On the 22 held-out
  Hamiltonians (seeds 100n + 7 and 100n + 8, n = 6–16): CX 10463 / 21300
  → 10068 / 20220 (−3.8% CNOTs), CZ 10214 / 39643 → 9963 / 38571
  (−2.5%); none got more two-qubit gates, and 3 with CX more gates in all
  (at most 46, 876 / 1580 → 825 / 1626). Without SABRE's layouts (the
  new placements alone) the held-out CX total was 10265, worse at 8 and
  16 qubits; the greedy placement alone 10936. It costs time on those
  circuits, about twice the layouts: paired against 0.4.16 (medians of
  five), the Hamiltonian 189 → 279 ms at 8 qubits and 1.31 → 2.30 s at 16
  with CX, 504 → 577 ms and 2.89 → 4.31 s with CZ (Qiskit 0.1 s); other
  rows within noise (0.88–1.08×).
- 0.4.18 gives the same outputs in about half the time on those
  Hamiltonians. Profiled (callgrind, the 16-qubit Hamiltonian with CX:
  82.9 G instructions), 79% was the on-chip synthesis, and most of that
  its spanning-tree costs: each of the 108 trials kept its own hash map
  of them, worked out 9 million trees again and made four lookups for
  every Pauli and pair it scored. Now one table, indexed by the support
  itself and filled as trials need it, serves every trial of a
  compilation (`TreeCosts` in `core/src/pauli_network.rs`, for chips of
  up to 20 qubits; larger ones keep the maps); and the chip's Clifford
  tail prices its rows in the order of a lower bound on their CXs (the
  qubits besides the target that the cheaper image touches) and stops
  once no row left can win, with ties broken in the old order, so it
  prices 60 394 rows instead of 146 458 there. 51.5 G instructions in
  all (43.0 G with the table made whole, see below). Every output of the 112 compilations below and of `heldout.py`
  (CX and CZ) is byte for byte the same. Paired against 0.4.17 (wheels,
  medians of 9; held-out medians of 3): the Hamiltonian 286 → 184 ms at
  8 qubits and 2.50 → 1.16 s at 16 with CX, 622 → 577 ms and 4.42 →
  2.93 s with CZ; the held-out set 14.9
  → 8.6 s with CX (0.58× in geometric mean) and 35.1 → 28.4 s with CZ
  (0.82×); chip rows 0.89× with CX and 0.98× with CZ in geometric mean.
  Single rows of a few milliseconds move by up to a tenth either way
  between runs, also on paths this does not touch (all-to-all 0.995× and
  0.979×); the chip Heisenberg chain read 1.04–1.06× (0.4 ms). A first
  version made the whole table (1 MB) for every compilation, which cost
  that chain 1.4× (6.6 → 9.3 ms); the table is now made in 2 KB chunks.
  With CZ most of the time is still the rounds after routing.
- 0.4.19 tries the chip network on small circuits whatever their gates.
  Off a device the network only pays where a rotation's CX ladders cost
  three or more CXs (`promising`); Clifford+T layers need about one per T
  gate and the network lost there (16 qubits: 255 CNOTs against 155).
  Routed on the chip, the same layers cost three to five CXs per T, and
  the network, built on the chip's pairs, needs no routing. So any
  circuit with a non-Clifford rotation, of up to 10 qubits, that every
  routing needed SWAPs for, is now synthesized on the chip too
  (`promising_on_chip` in `core/src/pauli_network.rs`), as one more
  candidate, kept only if cheapest, so no circuit can get costlier. The
  limit comes from 54 random Clifford+T circuits (6–16 qubits, depths 20,
  40 and 80, three seeds each): the network won on all 18 of 6 and 8
  qubits (10–40% fewer CNOTs), on 7 of 9 of 10 qubits and on 2 of 27 from
  12 up, at any depth, as its Pauli strings and final Clifford spread
  over more of the chip. With CX, Clifford+T at 8 qubits goes 236 / 506
  → 198 / 486 and the adder 57 / 148 → 55 / 153 (2 fewer CNOTs, 5 more
  gates in all, as QCC's cost ordering puts two-qubit gates first); with
  CZ Clifford+T 227 / 826 → 199 / 825. No other row changed, and the 44
  held-out Hamiltonian compilations are byte for byte the same. On the 12
  held-out Clifford+T circuits (`heldout.py --family clifford_t`, seeds
  5000 + 100n + 7 and + 8): CX 4929 / 9190 → 4645 / 8990, CZ 4612 /
  17991 → 4378 / 17345; at 6–10 qubits 1340 → 1056 CNOTs (−21%) and 1278
  → 1044 CZs (−18%), 11 of 12 fewer, none more; one (10 qubits, CX) has
  292 / 672 against 306 / 597; 12–16 qubits unchanged. It costs time on
  the small rows the network is now tried on: paired against 0.4.18
  (wheels, medians of 7), Clifford+T-8 32 → 83 ms with CX and 97 → 215 ms
  with CZ, and QFT-8, QAOA-8 and the adder-8, which gain nothing, 1.9–3.4×
  (6–36 ms → 19–99 ms); rows of 12 qubits and up, and the Heisenberg
  chain and GHZ, which route without SWAPs, as before.
- 0.4.22 cuts circuits into windows (`windowed_on_chip` in
  `core/src/device.rs`). From 12 qubits up the network of the whole
  circuit lost to routing (above): each rotation's Pauli string is
  conjugated by every Clifford before it and spreads over the chip, and
  so does the Clifford left at the end. The logically optimized circuit
  is now also cut into windows of 32, 48, 64 or 96 two-qubit gates, and
  from each of SABRE's initial layouts each window in turn is routed
  (the best of 16 SABRE routings from where the last window left the
  qubits, looking ahead at the next window's gates) or synthesized as a
  network on the chip from that same placement, whichever needs fewer
  CXs and SWAPs after a light cleanup; a network ends with its qubits
  wherever its final Clifford left them, and the next window starts from
  there. The two windowed candidates with the lowest estimates are
  optimized beside the others and kept only if cheapest, so no circuit
  can get costlier in two-qubit gates. It is tried on every circuit with
  a non-Clifford rotation that every routing needed SWAPs for. With CX:
  Clifford+T 198 / 486 → 175 / 457 at 8 qubits and 733 / 1206 → 693 /
  1242 at 16, the adder at 16 146 / 395 → 133 / 348, the Hamiltonian at
  16 1035 / 1957 → 1006 / 1959, QAOA 92 / 205 → 86 / 233 at 8 and 179 /
  401 → 178 / 397 at 16; with CZ: the adder 149 / 612 → 119 / 530 at 16
  and 54 / 230 → 52 / 233 at 8, Clifford+T 199 / 825 → 170 / 743 and
  691 / 2664 → 679 / 2699, the QFT at 8 80 / 333 → 80 / 319. Five rows
  have fewer two-qubit gates and more gates in all (with CX QAOA-8 28
  more, Clifford+T-16 36, the Hamiltonian-16 2; with CZ Clifford+T-16 35,
  the adder-8 3), as QCC's cost ordering puts two-qubit gates first. Geometric means over Qiskit:
  0.865× → 0.845× the two-qubit gates with CX, 0.850× → 0.827× with CZ.
  On the held-out circuits of `heldout.py`, every one of the 12 Clifford+T
  circuits got fewer CNOTs (4631 / 8963 → 4356 / 8873, −5.9%; at 12–16
  qubits, where the whole network lost, 3589 → 3444) and 10 of 12 fewer
  CZs (4372 / 17340 → 4167 / 16972, −4.7%); of the 44 held-out
  Hamiltonian compilations, two changed (16 qubits with CX 1000 / 1889 →
  968 / 1982, 15 qubits with CZ 805 / 3067 → 779 / 2977): CX 10068 →
  10036, CZ 9963 → 9937. None of the 68 has more two-qubit gates; some
  have more gates in all, most of all Clifford+T-14 (seed 6407) with CX,
  596 / 1041 → 554 / 1245.
  The widths were chosen on a tuning grid of 9 random Clifford+T circuits
  (12, 14 and 16 qubits, seeds 9000 + 100n + 1 to 3), where they took the
  CNOTs from 5200 to 5008; no single width was best on every circuit.
  It costs time wherever it is tried: paired against 0.4.21 (wheels,
  interleaved, medians of 5), the chip rows took 1.95× as long with CX and
  1.63× with CZ in geometric mean; Clifford+T-16 97 → 793 ms with CX and
  384 → 1001 ms with CZ, the Hamiltonian-16 1.36 → 1.90 s and 2.98 →
  4.26 s, and Quantum Volume 16, which gains nothing, 151 → 670 ms with CX.
  The held-out Clifford+T circuits 3.18× with CX (1.35 → 5.24 s summed)
  and 1.81× with CZ, the Hamiltonians 1.54× and 1.22×. GHZ and the
  Heisenberg chain, which route without SWAPs, are unchanged. Every output
  where no window won is byte for byte the same.
- 0.4.23 makes the windows' networks cheaper to synthesize, with the same
  outputs (`pauli_network.rs`): the Clifford left at the end of a network
  on the chip is priced by counting gates instead of making the gate
  lists of the pairs it then throws away, without heap allocations in its
  Steiner trees and local Cliffords, and with a tighter lower bound per
  image (a gathering tree reaches the image's farthest qubit), so fewer
  pairs are priced; the rotations' commuting layers are worked out only
  when a rotation leaves, as a Clifford changes no commutation. All 100
  compilations of the paired run (the 32 chip rows and the 68 held-out
  ones, CX and CZ) are byte for byte the same. Paired against 0.4.22
  (wheels, interleaved, medians of 5): chip rows 0.938× the time with CX
  and 0.956× with CZ (geometric means; Clifford+T-16 681 → 607 ms, the
  Hamiltonian-16 1.76 → 1.48 s with CX and 4.01 → 3.63 s with CZ),
  held-out Hamiltonians 0.908× / 0.974×, held-out Clifford+T 0.893× /
  0.959× (16 qubits with CX 905 → 711 ms). Quantum Volume 16, which the
  windows never win, is about as slow as before (524 → 516 ms with CX):
  its windows' time is mostly the rotations' greedy scoring, which this
  does not change. Most of 0.4.22's cost remains.
- For CZ the pipeline is not a fixed point, as it nearly is for CX: it
  reads the circuit through CX (each CZ as H·CX·H) so that phase folding
  sees parities, then translates it back, and each translation leaves the
  single-qubit gates where the next reading finds parities and blocks the
  last did not. QCC therefore runs the pipeline again on its own result,
  on the physical qubits and inside Qiskit, while that gets cheaper, up to
  eight times (`until_fixed_point` in `core/src/passes.rs`), as Qiskit's
  level 3 repeats its optimization loop. With CZ, every circuit got cheaper
  or stayed the same, none got worse: QCC alone 0.917× → 0.908× the
  two-qubit gates of Qiskit and 0.868× → 0.848× the gates; the 16-qubit
  Hamiltonian 1379 / 5372 → 1292 / 4572 (Qiskit 1477 / 5357), Clifford+T
  at 16 qubits 722 / 2880 → 708 / 2790, so QCC no longer uses more gates
  in all than Qiskit there (2844). Inside Qiskit: 0.947× / 0.861× →
  0.936× / 0.837×; Clifford+T at 16 qubits 756 / 2579 → 741 / 2455. It
  costs time with CZ only: on this machine, against the previous version
  side by side (median of five), QCC alone took 1.65× as long in geometric
  mean over the CZ circuits (the 16-qubit Hamiltonian 1.7 s → 4.4 s, where
  Qiskit takes 0.13 s), and the pipeline inside Qiskit 2.5× (tens of
  milliseconds). With CX nothing changes. 0.4.5 won back most of that
  (below).
- 0.4.5 runs work that reads only the same input side by side, on all
  cores (`core/src/parallel.rs`): SABRE's 32 layout trials, the direct
  and through-CX compilations for CZ (in every round above), the Pauli
  networks beside them, and the routing of the logical circuit with and
  without a network, which before compiled the direct candidates twice.
  Results come back in the order a loop would give them and the first of
  the cheapest is kept, so the outputs are byte-identical: all 112
  compilations of the benchmark circuits (all-to-all, on the chip and
  inside Qiskit, with CX and CZ) give the same QASM as 0.4.4. Time on this
  4-core machine, 0.4.4 and 0.4.5 side by side (best of two medians of
  five): on the chip 0.51× with CX and 0.62× with CZ in geometric mean
  (the 16-qubit Hamiltonian 1.38 s → 0.57 s with CX, 5.58 s → 2.21 s with
  CZ; Quantum Volume 16 0.46 s → 0.18 s with CX); inside Qiskit with CZ
  0.82×, all-to-all with CZ 0.85×. Where nothing new runs side by side
  (CX all-to-all and inside Qiskit) the geometric means were 1.04× and
  1.00× (0.98× in an earlier run): noise, between 0.8× and 1.4× on
  circuits of a few milliseconds. Circuits under 64 instructions are
  compiled on one thread, as a thread costs as much as their compilation.
  QCC is still slower than Qiskit on the CZ chip's largest circuits (the
  16-qubit Hamiltonian 2.2 s against 0.15 s), where the rounds remain.
- 0.4.6 makes each round cheaper, again with byte-identical outputs (the
  same 112 compilations). All the pipelines of one compilation share
  their two-qubit syntheses (`SynthesisCache` in `core/src/lower.rs`): on
  the 16-qubit Hamiltonian on the chip with CZ, 17 374 of the 26 156
  synthesis requests (66%) had been synthesized before by another
  pipeline or round of the same compilation, 4 341 of 6 251 on
  Clifford+T. And gathering blocks (`core/src/commuting_blocks.rs`) no
  longer copies the whole region between two blocks for every cut it
  tries, nor works out the same range's CX count again for each cut:
  17–145 ms → 4–45 ms per pipeline there. Against 0.4.5 side by side
  (best of two medians of five): on the chip with CZ 0.83× in geometric
  mean (the 16-qubit Hamiltonian 2.14 s → 1.60 s, Clifford+T 16 0.72 s →
  0.46 s), inside Qiskit with CZ 0.82× (the Hamiltonian 1.38 s →
  0.97 s), all-to-all with CZ 0.94×; with CX 0.96×, 1.00× and 1.02× (noise,
  0.8–1.4× on circuits of a few milliseconds). The 16-qubit Hamiltonian
  with CZ still takes 1.6 s against Qiskit's 0.15 s.
- QCC now uses more two-qubit gates than Qiskit on one circuit: Quantum
  Volume at 8 qubits (111 against 108, with CX or CZ). That row is SABRE's
  luck of the draw more than a gap: Qiskit's level 3 leaves 108 or 111
  there depending on its seed (seeds 1–10: four 108s, six 111s), and QCC's
  estimate of what its SWAPs cost is exact on it (72 CNOTs before routing,
  39 for the SWAPs), but no wider search tried (128 layouts, or 32
  routings each) found a routing for less.
- 0.4.8 routes each layout 16 times with different tie-breaking instead of
  4, and also optimizes the routing that the first 4 would have given,
  keeping the cheaper: the SWAPs' CNOTs are only an estimate of the
  optimized circuit, and on 40 held-out circuits (Quantum Volume, Clifford+T,
  Hamiltonians and QAOA of 10–16 qubits, other seeds than these) the wider
  search alone left 3 with more two-qubit gates. With both, 19 of the 40
  got fewer two-qubit gates and none more (19 213 → 18 936 in all, and
  66 134 → 64 817 gates); three trade a few single-qubit gates for fewer
  two-qubit ones, as QCC's cost ordering does everywhere. On the benchmark,
  seven rows got cheaper and none dearer: Quantum Volume at 16 qubits 822
  → 783 two-qubit gates with CX or CZ (Qiskit 828; Qiskit's own seeds give
  798–840 there), Clifford+T 752 / 1251 → 733 / 1209 with CX and 708 /
  2790 → 692 / 2677 with CZ, the Hamiltonian 1368 / 2106 → 1336 / 2100
  with CX and 1292 / 4572 → 1256 / 4454 with CZ, QAOA 180 / 409 → 179 /
  403 with CX. SABRE itself got cheaper in the same change, making the
  same choices (`core/src/routing/sabre.rs`; 2.1–2.9× fewer instructions
  for a search on four 16-qubit circuits), so the wider search costs
  little: against 0.4.7 side by side (best of two medians of five), 0.86×
  the time with CX and 0.97× with CZ in geometric mean. Where both
  routings go through the CZ rounds it costs more: the 16-qubit
  Hamiltonian with CZ 1.70 s → 2.33 s (1.37×), Quantum Volume at 16 with
  CZ 1.22×.
- On the Hamiltonian, a Pauli network can need more routing than it saves,
  so QCC routes its logical circuit with one and without, and keeps the
  cheaper: 345 CNOTs against Qiskit's 425 at 8 qubits (648 gates in all,
  against 867), and 1368 against 1463 at 16. The trials with the larger
  local-Clifford charge (0.4.7, above) took the 8-qubit one from 349 / 713
  to 345 / 648 with CX, and from 331 / 1333 to 310 / 1119 CZs / gates with
  CZ (Qiskit 427 / 1720); no other circuit on the chip changed.

## Measured circuits

Every circuit that runs on a machine ends with measurements, and the other
scripts compile the circuits without them. `measured.py` compiles the 8-
and 16-qubit circuits with `measure_all`, with QCC's default contract
(`keep="unitary"`, no `relabel_outputs`), all to all and on the chip of
`device.py`, next to the same circuits unmeasured, Qiskit's level 3 (seed
1) of the measured circuits and, on the chip, Qiskit with QCC as its
optimization stage. Every output is checked by simulation: the measured
ones must give the input's distribution of classical bits through their
own measurements (`results/measured.csv`; 4-vCPU Xeon VM, Qiskit 2.6.0,
one compilation per row).

A measurement stops the passes that read the whole circuit at once, so
before 2026-12-25 QCC compiled measured circuits worse than unmeasured
ones: the 8-qubit Hamiltonian kept 189 CXs all to all measured, against
113 unmeasured. Since then the core compiles a circuit's final measurements
apart from the rest and puts each back on the wire (or physical qubit)
where its qubit's state ends (`final_measurements` in
`core/src/permutation.rs`, used by `compile_relabelling`,
`compile_for_device` and the plugin's `compile`). Summed two-qubit gates /
all gates, the same script with the build before and after:

| target | gates | QCC unmeasured | QCC measured, before | QCC measured, after | Qiskit measured |
|---|---|---|---|---|---|
| all to all | cx | 2006 / 6821 | 2089 / 6916 | 1922 / 6759 | 2143 / 7763 |
| all to all | cz | 1993 / 9517 | 2070 / 9858 | 1915 / 9255 | 2143 / 11552 |
| chip | cx | 4077 / 9882 | 4190 / 10057 | 4077 / 9882 | 5153 / 12915 |
| chip | cz | 4097 / 17594 | 4253 / 18089 | 4097 / 17594 | 5217 / 22588 |

All to all, measured circuits now need fewer CXs than unmeasured ones:
measured qubits may end on any wire (the QFT 68 → 56 CXs at 8 qubits, the
Hamiltonian 113 → 101). On the chip, every measured row now has exactly
the gates of its unmeasured one. The largest changes are the Hamiltonians
(8 qubits all to all 189 → 101 CXs, chip 273 → 186; with CZ 174 → 101 and
253 → 181) and the adders on the chip with CZ (57 → 52, 139 → 119). In
geometric mean over the rows, QCC measured against Qiskit measured went
0.958× → 0.909× all to all with CX and 0.868× → 0.840× on the chip with CX
(0.952× → 0.907× and 0.862× → 0.825× with CZ).

No QCC row has a two-qubit gate more. Eight have more gates in all: four
with fewer two-qubit gates (up to chip CZ Clifford+T 16, 691 / 2621 →
679 / 2685), four with as many (3 to 17 single-qubit gates more: chip CZ
QFT 8 80 / 302 → 80 / 319, QAOA 16 180 / 698 → 180 / 703, Quantum
Volume 8 111 / 686 → 111 / 689, all to all CZ QAOA 16 96 / 436 →
96 / 440), where compiling the measurements along happened to leave fewer
single-qubit gates (not examined further). As Qiskit's
optimization stage on the chip, two of 32 rows have more two-qubit gates
(CZ QFT 8 93 → 98, Clifford+T 8 233 → 240) and six fewer (CZ adder 16
168 → 149); summed, CX 5090 / 10589 → 5090 / 10579, CZ 4793 / 19004 →
4757 / 18689. Qiskit's routing of the measured circuit differs from the
unmeasured one's, so the plugin's rows differ from `plugin.py`'s.

## With the ends known

`ends.py` compiles the 8- and 16-qubit circuits all to all and on the
heavy-hex chip of `device.py`, for {rz, sx, x, cx} and {rz, sx, x, cz},
with QCC as usual (`keep="unitary"`), with `keep="state"` (the output must
reach the input's state from |0...0>) and with `keep="counts"` (the
circuit measured with `measure_all`; the output must give the same
distribution), and with Qiskit's level 3 (seed 1) on the circuit without
and with the measurements (with them it runs its own measurement passes,
`OptimizeSwapBeforeMeasure` and `RemoveDiagonalGatesBeforeMeasure`; it
has no option that assumes the |0> start). Every output is checked by
simulation (`results/ends.csv`; 4-vCPU Xeon VM, Qiskit 2.6.0, one
compilation per row).

Most benchmark circuits start from |0...0> with nothing to prepare, and
some do little there: the QFT of |0...0> is a product state, and the
Heisenberg chain leaves |0...0> as it is, so with `keep="state"` both need
no CX. Those rows ("as built") flatter the option: 0.36× QCC's two-qubit
gates in geometric mean all to all. The fair measure is the same circuits
after a seeded random single-qubit gate on every qubit ("product"), which
QCC also sees as known gates on |0>. Summed two-qubit gates, product
inputs:

| target | gates | QCC | `keep="state"` | `keep="counts"` | Qiskit | Qiskit, measured |
|---|---|---|---|---|---|---|
| all to all | cx | 2006 | 1952 (0.973×) | 1844 (0.919×) | 2143 | 2143 |
| all to all | cz | 1993 | 1937 (0.972×) | 1837 (0.922×) | 2143 | 2143 |
| chip | cx | 4085 | 3980 (0.974×) | 3945 (0.966×) | 5127 | 5153 |
| chip | cz | 4091 | 3987 (0.975×) | 3969 (0.970×) | 5185 | 5217 |

Geometric means over QCC's own rows: `keep="state"` 0.964–0.974×,
`keep="counts"` 0.921–0.957× (all to all 0.921× with CX, chip 0.952×).
The gains are at the ends, so they are largest on short circuits:
Heisenberg chains 84 → 76 → 73 and 180 → 164 → 157 CXs (state, counts;
the same on the chip), Quantum Volume 8 72 → 64 → 60 all to all and 111 →
103 → 100 on the chip (Qiskit 108), Quantum Volume 16 on the chip 735 →
707 → 701 (Qiskit 828); deep circuits with few ends barely move (the
16-qubit Hamiltonian on the chip 1002 → 1001). Part of `"counts"`'s gain
all to all is that measured qubits may end on any wire (the 8-qubit
Hamiltonian 113 → 101, the QFT 68 → 54): QCC compiles the measured circuit
both with its measurements and without them, letting the states move.

No row gets a two-qubit gate more. A few chip rows with CX (8 of the 128
rows of `"state"`, 6 of `"counts"`, both inputs) trade a few single-qubit
gates for fewer CXs (the 8-qubit QFT 80 / 162 → 74 / 169,
QAOA 16 178 / 430 → 168 / 455), as QCC's cost order does everywhere.
Medians of one compilation: `"state"` 1.2–1.9× the time of the usual
compilation (the rewrite, then the pipeline once more on its result),
`"counts"` 3.3–6.8× (three compilations: with the measurements, and
without them in place and free to move).

The contracts differ, so compare rows of the same one: QCC as usual and
Qiskit keep the whole unitary; Qiskit with measurements and
`keep="counts"` keep the distribution. QCC's `keep="counts"` uses 0.79–0.87×
the two-qubit gates of Qiskit on the measured circuits in geometric mean
(product inputs; 0.874× all to all with CX, 0.804× on the chip with CX, 0.787× with CZ). Qiskit's
measurement passes found nothing here: its measured rows have as many or
more two-qubit gates than its unmeasured ones.

The pass is `core/src/boundary.rs`. Its first measurement, a Python
post-pass over 0.4.29's outputs (`benchmarks/ideas/boundary.py`, as-built
circuits only), found 0.888× all to all and 0.928× on the chip for the
state; the pass inside the core does more (repeated rounds, leading
single-qubit runs taken into the blocks, the pipeline run again), as the
as-built rows show (0.691× and 0.849× summed).


## A large machine

`large.py` compiles the 8- and 16-qubit circuits of `circuits.py` onto
`heavy_hex(8, 16)`, the couplings of IBM's 156-qubit Heron r2 machines,
with {rz, sx, x, cx} and {rz, sx, x, cz} and no calibration: QCC alone
and Qiskit's `transpile` at level 3 (seed 1), each output checked as
`device.py` checks it, simulated on the qubits it uses (all 64 pass).
`results/large.csv`; the same script run with the wheels of 0.4.33 and
0.4.34 from PyPI wrote `results/large-0.4.33.csv` and
`results/large-0.4.34.csv`. 4-vCPU Xeon VM, Qiskit 2.6.0, one
compilation per row, each run alone.

Until 0.4.33, QCC had none of its Pauli networks on a chip of more than
128 qubits (their Pauli strings are bitsets of 128 qubits), so on the
whole Heron it compiled the 8-qubit Hamiltonian into 317 CZs where a
region of 16 of its qubits needed 186. Since 0.4.34 the networks of the
whole circuit and of each window are synthesized on a region around the
layout (the layout's qubits joined by shortest paths, then the nearest
others, 4 more than the circuit's; `Region` in `core/src/device.rs`),
and the windows are still routed on the whole chip (0.4.34 against
0.4.33: CX 4982 → 4341, CZ 4742 → 4226 summed; see
`results/large-0.4.33.csv`).

Since 0.4.35, on a chip at least 4 times the circuit's size, SABRE's
layout search also starts 8 trials from compact layouts (the circuit's
qubits on the chip qubits nearest a random one, in a random order;
`compact_layout_and_route` in `core/src/routing/sabre.rs`), as Qiskit's
`SabreLayout` adds a trial from `DenseLayout`. SABRE's usual random
starts spread a 16-qubit circuit over the 156 qubits, and its
forward–backward passes do not always bring it together. The best
compact routing is one more candidate, with the chip's networks and
windows from its layout, ranked apart from the others, so it can only add
a cheaper result. Two-qubit / all gates:

| circuit | qubits | CX: QCC 0.4.34 | QCC | Qiskit | CZ: QCC 0.4.34 | QCC | Qiskit |
|---|---|---|---|---|---|---|---|
| QFT | 8 | 73 / 147 | 73 / 147 | 85 / 263 | 72 / 295 | 72 / 295 | 89 / 458 |
| QFT | 16 | 352 / 550 | 352 / 550 | 352 / 1354 | 353 / 1378 | 353 / 1378 | 376 / 2015 |
| QAOA | 8 | 98 / 207 | 96 / 234 | 99 / 227 | 86 / 350 | 86 / 350 | 99 / 445 |
| QAOA | 16 | 227 / 451 | 207 / 433 | 211 / 494 | 217 / 832 | 190 / 767 | 217 / 969 |
| Quantum Volume | 8 | 111 / 511 | 111 / 511 | 111 / 582 | 111 / 697 | 111 / 697 | 111 / 731 |
| Quantum Volume | 16 | 825 / 2817 | 825 / 2817 | 846 / 3251 | 825 / 4159 | 825 / 4159 | 846 / 4485 |
| GHZ | 8 | 7 / 10 | 7 / 10 | 7 / 10 | 7 / 45 | 7 / 45 | 7 / 45 |
| GHZ | 16 | 15 / 18 | 15 / 18 | 15 / 18 | 15 / 93 | 15 / 93 | 15 / 93 |
| Heisenberg | 8 | 84 / 267 | 84 / 267 | 84 / 356 | 84 / 397 | 84 / 397 | 84 / 464 |
| Heisenberg | 16 | 180 / 559 | 180 / 559 | 180 / 760 | 180 / 868 | 180 / 868 | 180 / 992 |
| Adder | 8 | 46 / 139 | 46 / 139 | 70 / 189 | 45 / 213 | 45 / 213 | 70 / 319 |
| Adder | 16 | 176 / 385 | 142 / 350 | 166 / 450 | 133 / 579 | 133 / 579 | 166 / 745 |
| Clifford+T | 8 | 159 / 397 | 159 / 397 | 249 / 561 | 166 / 727 | 166 / 727 | 251 / 963 |
| Clifford+T | 16 | 719 / 1313 | 719 / 1313 | 787 / 1457 | 689 / 2488 | 689 / 2488 | 799 / 2938 |
| Hamiltonian | 8 | 186 / 401 | 186 / 401 | 434 / 903 | 179 / 747 | 179 / 747 | 440 / 1783 |
| Hamiltonian | 16 | 1083 / 2102 | 1083 / 2102 | 1550 / 2650 | 1064 / 4135 | 1031 / 3953 | 1556 / 5756 |

Summed two-qubit gates: CX 4341 → 4285 (Qiskit 5246), CZ 4226 → 4166
(Qiskit 5306); geometric mean against Qiskit 0.870× → 0.853× (CX) and
0.832× → 0.823× (CZ) in two-qubit gates, 0.755× and 0.776× in all gates.
No row has more two-qubit gates than with 0.4.34; one has more gates in
all for fewer two-qubit ones (QAOA-8 with CX, 98 / 207 → 96 / 234). No
row is above Qiskit in two-qubit gates any more: QAOA-16 with CX is 207
against 211, the 16-qubit adder 142 against 166. The cost is time:
summed over the 32 circuits, CX 3.81 → 5.86 s and CZ 9.75 → 15.54 s
(Qiskit 0.67 and 0.72 s; medians 79 → 118 ms and 226 → 343 ms), the
most on the 16-qubit Hamiltonian with CZ (5.03 → 8.17 s), from the
networks of the compact layouts.

Machines of 65 to 128 qubits (the 120-qubit Nighthawk, the 127-qubit
Eagle) have neither the regions nor the compact starts: their networks
run on the whole chip, which takes seconds per circuit there. Regions on
them too were several times faster but lost two-qubit gates on several
circuits in a trial run, and the compact starts there tripled the time
on FakeSherbrooke (`calibrated.py`, 51.7 → 155.2 s for the 16 circuits),
so neither is used there (see `docs/experiments.md`, 2026-12-31 and
2027-01-02). Chips of up to 64 qubits have the compact starts for
circuits of up to a quarter of their size: on the 19-qubit chip, the
3- and 4-qubit circuits of `small.py`, where 9 of 30 rows (CX and CZ)
got fewer two-qubit gates and none more (`check.py`'s 8- and 16-qubit
circuits are unchanged).

## A machine's calibration

`calibrated.py` compiles the 8- and 16-qubit circuits of `circuits.py`,
with `measure_all`, for five calibration snapshots of IBM machines that
ship with qiskit-ibm-runtime 0.53.0 (FakeFez, FakeTorino, FakeMarrakesh,
FakeKingston: Heron, CZ; FakeSherbrooke: Eagle, ECR one way per coupler)
and scores each output by its estimated success: the product of 1 − error
over every gate and readout in the snapshot (idle errors left out, as in
Qiskit's own placement score). Compilers: QCC with `noise_aware=False`
(where its layout and routing leave the circuit, as before 0.4.32); QCC
moved (`regions=0`, the default of 0.4.32), which moves the compiled
circuit gate for gate to the best qubits wired the same way
(`qevedo/compiler/calibration.py`, an exact branch-and-bound search);
QCC's default since 0.4.33, which also compiles the circuit for the
machine's best regions (`good_regions`: the cheapest connected set of
good qubits and couplers with as many qubits as the circuit, and with 2
and 4 more), moves each result the same way and keeps the highest
estimate, the whole machine's on a tie; the in-place output moved by
Qiskit's `VF2PostLayout` (`strict_direction=True`, seed 0); and Qiskit's
`transpile` at level 3 (seed 1), which uses the calibration from its
layout on. Every QCC output is checked: each gate is offered where it is
with an error below 1, the moved output has exactly the gates of the
in-place output, and the distribution of classical bits of both QCC
outputs, simulated on the qubits they use, equals the input's (all 160).
`results/calibrated.csv`; 4-vCPU Xeon VM, Qiskit 2.6.0, qiskit-ibm-runtime
0.53.0, one compilation per row.

Geometric mean of the estimated success over the 16 circuits:

| snapshot | QCC in place | QCC moved (0.4.32) | QCC (0.4.33) | QCC in place + VF2PostLayout | Qiskit level 3 | QCC rows better / worse than moved | QCC rows above Qiskit |
|---|---|---|---|---|---|---|---|
| FakeFez | 0.163 | 0.358 | 0.378 | 0.358 | 0.276 | 9 / 0 | 14 of 16 |
| FakeTorino | 0.104 | 0.232 | 0.249 | 0.232 | 0.157 | 13 / 0 | 15 of 16 |
| FakeMarrakesh | 0.072 | 0.426 | 0.502 | 0.426 | 0.379 | 11 / 0 | 14 of 16 |
| FakeKingston | 0.382 | 0.508 | 0.515 | 0.508 | 0.430 | 8 / 0 | 14 of 16 |
| FakeSherbrooke | 0.054 | 0.060 | 0.115 | 0.060 | 0.072 | 16 / 0 | 13 of 16 |

These are 0.4.35's numbers. 0.4.34 (the previous `results/calibrated.csv`)
had 0.168 / 0.356 / 0.377 on Fez, 0.127 / 0.226 / 0.247 on Torino,
0.208 / 0.446 / 0.502 on Marrakesh and 0.375 / 0.509 / 0.515 on Kingston
(in place / moved / default), Sherbrooke the same. The compact layout
starts of 0.4.35 (A large machine, above) leave the core fewer two-qubit
gates on 18 of the 64 Heron rows once moved and more on none, but a
core's layout chosen by couplings alone can move to worse qubits: 14 of
those rows have a higher estimate once moved and 5 a lower one, so
Marrakesh's moved mean fell 0.446 → 0.426. The default, which also
compiles the regions and keeps the best estimate, has 5 rows higher and 2
lower (Marrakesh QFT-8 −0.0712 → −0.0715, Kingston Clifford+T-16
−0.664 → −0.691, where a region's 740 CZs now win over the whole
machine's 668), and about the same means. With 0.4.33 (the same script, the previous
`results/calibrated.csv`), QCC in place and moved were lower on the four
machines of more than 128 qubits (Fez 0.138 and 0.318, Torino 0.108 and
0.188, Marrakesh 0.186 and 0.411, Kingston 0.354 and 0.480), which had no
Pauli networks on the whole machine (A large machine, above); the default
was the same but for Kingston (0.514 → 0.515: four rows better, none
worse), as its regions already had them.

The rows QCC does not beat are ties (GHZ, which every compiler places on
a chain of good qubits) and four rows below Qiskit: Kingston QV-8 (log10
−0.136 against −0.135), Sherbrooke QV-16 (−3.41 against −3.04: the
region kept needs 1161 ECRs, the whole machine 849, Qiskit 864) and the
two Sherbrooke GHZ rows (−0.061 / −0.135 against −0.058 / −0.132).
Before 0.4.33, 19 of 80 rows were below Qiskit, 12 of them on
Sherbrooke, where the one-way ECR couplers leave few placements of the
same wiring (8 of 16 circuits could not move to anything better) and
Qiskit chooses its layout with the errors before routing. A region's
result can have other gate counts than the whole machine's: of the 80
QCC outputs, 31 have fewer two-qubit gates than the moved ones, 24 more
(Sherbrooke QFT-8 76 → 83 ECRs for an estimate of −0.303 → −0.242) and
25 as many (0.4.33's run). With 0.4.33 the core found far fewer gates on a
region than on the whole 156-qubit machine (Fez Hamiltonian-8 322 → 184
CZs): the whole machine had no Pauli networks. Since 0.4.34 it has, and
the two-qubit gates of QCC in place summed over the 16 circuits went
4825 → 4326 on Fez, 4852 → 4276 on Torino, 4828 → 4320 on Marrakesh and
4703 → 4267 on Kingston.

The cost is time. Summed over the 16 circuits, the moved output took
15.4 s on Fez (14.9, 15.8 and 18.5 s on Torino, Marrakesh and Kingston;
0.4.34's wheel in the same session, on a machine not quite idle, 11.6,
9.9, 14.9 and 10.7 s) and the default 41.4 s (46.0, 47.8, 46.7 s; 0.4.34
37.7, 48.8, 60.6, 37.1 s), about 3×; on Sherbrooke, whose whole machine
is slow to compile for, 63.0 s moved and 97.6 s by default (0.4.34 51.7
and 77.4 s, the same outputs). Qiskit took 0.4–0.6 s. `regions=1` or `regions=0` trade estimate for time. The
placement searches of a row take a median of 27 ms together (at most
0.20 s). Past about 60 qubits a search can stop at its step limit
(200 000) with the best placement found so far: the 64-qubit GHZ circuit
on Fez in 0.4 s, at a cost 1.6% (in −log of the estimate) above what 5 M
steps find.
