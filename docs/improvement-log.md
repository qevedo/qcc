# Improvement log

One entry per change made by the daily improvement routine: what changed,
why, what it measured, and what to try next. Numbers come from the scripts
in `benchmarks/`.

See [experiments.md](experiments.md) for the short index: what worked, what
didn't (and why), what was considered, and the current next steps. Read it
before choosing a change, and update it in the same commit.

## 2027-01-02 — Compact layout starts on large chips (0.4.35)

**What.** `core/src/routing/sabre.rs`: `compact_layout_and_route`, SABRE's
layout search with every trial starting from a compact layout
(`compact_layout`: the circuit's qubits on the chip qubits nearest a
random one, ties in random order, given to the logical qubits in a
random order) instead of a random layout over the whole chip.
`core/src/device.rs`: `compact_candidates` runs it (`COMPACT_TRIALS` = 8)
for each logical candidate whose every usual routing needed SWAPs, on a
chip at least `COMPACT_ABOVE` = 4 times the circuit's size, of at most
`COMPACT_WHOLE_CHIP_UP_TO` = 64 qubits or beyond `REGIONS_ABOVE` (128).
Its best routing is one more candidate, and its layout seeds one more
group of the chip's Pauli networks (`networks_on_chip` through
`on_regions`) and, for the direct candidate, of windows
(`windowed_on_chip`); all of them come after the usual candidates and are
ranked apart, so the usual ones are optimized exactly as before.
`layout_and_route` and `layout_and_route_and_first` are unchanged.

**Why.** Next 0(d): on IBM's 156-qubit layout (`large.py`), QAOA-16 (227
against Qiskit's 211) and the 16-qubit adder (176 against 166) were
still above Qiskit with CX, although the same circuits on the 19-qubit
chip needed 178 and 133. A prototype that compiled the circuits for
regions of the chip as devices showed the layout was the cause (adder-16
176 → 108 on one region of 18 qubits, but QV-16 825 → 1050–1191): the
random starts of SABRE's layout search spread 16 qubits over 156, and
its forward–backward passes do not always bring them together. Qiskit's
`SabreLayout` adds a trial from `DenseLayout` for the same reason
(Qiskit 1.2, PR 12453, "especially for larger targets where the
distance between qubits can be quite far"). Compact starts were the
cheapest fix that keeps the usual search.

**Measured** (4-vCPU Xeon VM, each run alone, one compilation per row).
`large.py`, 0.4.34 from PyPI against this build: summed two-qubit gates
CX 4341 → 4285 (Qiskit 5246), CZ 4226 → 4166 (5306); geometric mean
against Qiskit 0.870× → 0.853× (CX), 0.832× → 0.823× (CZ). QAOA-16 CX 227
→ 207, CZ 217 → 190; adder-16 CX 176 → 142; Hamiltonian-16 CZ 1064 →
1031; QAOA-8 CX 98 / 207 → 96 / 234 (more gates in all). No row more
two-qubit gates; no row above Qiskit in two-qubit gates. Time summed CX
3.81 → 5.86 s, CZ 9.75 → 15.54 s (medians 79 → 118 ms, 226 → 343 ms),
the most on Hamiltonian-16 CZ (5.03 → 8.17 s). `small.py --target chip`
(the 3- and 4-qubit circuits are within the 4× gate on the 19-qubit
chip): CX 1067 → 1064, CZ 1102 → 1097 summed, 9 of 30 affected rows
fewer, none more, time 4.48 → 3.69 s CX and 7.81 → 5.87 s CZ (single
runs two at a time, noisy). `calibrated.py` (Heron only; Sherbrooke
unchanged): default means Fez 0.377 → 0.378, Torino 0.247 → 0.249,
Marrakesh 0.502, Kingston 0.515 (5 rows better, 2 worse: Marrakesh QFT-8
−0.0712 → −0.0715, Kingston Clifford+T-16 −0.664 → −0.691); moved
(`regions=0`) Fez 0.356 → 0.358, Torino 0.226 → 0.232, Marrakesh 0.446 →
0.426, Kingston 0.509 → 0.508 (18 of 64 rows fewer CZs, none more; 14
higher estimates, 5 lower). `check.py` identical (its circuits have 8 or
more qubits on the 19-qubit chip); 169 Rust tests (4 new), 384 Python.

**Learned.** The compact starts must not join the usual trials: mixed in
(every trial, or every other one), they changed which routing won and
lost rows (CX adder-8 46 → 57, Clifford+T-16 719 → 736, Hamiltonian-16
1083 → 1114). Routed alone as an extra candidate they never lost but
won less (CX 4310, CZ 4206); the networks and windows from their layouts
won the rest. On the 127-qubit Eagle, where networks and windows run on
the whole chip, they tripled the time for a few rows, so those chips are
left out.

**Next.** A layout search confined to a region for the 65–128-qubit
machines, at a cost they can afford (networks from compact layouts in
regions took Sherbrooke 51.7 → 155.2 s, still too slow: Clifford+T-16
6.4 → 68.5 s, whose windows' networks run on the whole chip); compact starts on chips 2–3× the circuit's size (the
19-qubit chip with 8-qubit circuits), untried; the rows where a fewer-CZ
layout moves to worse qubits (Kingston Clifford+T-16): the core's layout
knows nothing of errors.

## 2026-12-31 — Pauli networks on machines beyond 128 qubits (0.4.34)

**What.** `core/src/device.rs`: on a chip of more than 128 qubits
(`REGIONS_ABOVE`, the width of the Pauli networks' bitsets), the chip's
Pauli networks are synthesized on a region instead of the whole chip.
`Region::around` takes the layout's qubits, joins them by shortest paths
where they are apart, and adds the nearest others breadth first up to 4
more qubits than the circuit's (`REGION_MARGIN`). The networks of the
whole circuit (`networks_on_chip`) run through `on_regions`, one region
per initial layout (layouts with the same region together); each
window's network (`window_network`) runs on the region around where the
window's qubits are, while the windows themselves are still routed on
the whole chip. Every result is put back on the chip's qubits
(`Region::lift`) and competes with the routed candidates as before. New
`benchmarks/compilation/large.py`: the benchmark's circuits on IBM's
156-qubit Heron layout (`heavy_hex(8, 16)`), QCC and Qiskit level 3,
checked on the qubits each output uses.

**Why.** Next 0 of experiments.md: on all 156 qubits of FakeFez the
8-qubit Hamiltonian needed 322 CZs, on a region of 8–12 of its qubits
184. The cause: `placement` and `synthesize_on` return nothing for a
chip of more than `MAX_QUBITS` (128) qubits, so on the Heron machines
(156 qubits) and Torino (133) QCC had none of its chip networks or
network windows, only routing; the 0.4.33 bridge regions were working
around that from outside the core.

**Measured** (4-vCPU Xeon VM, Qiskit 2.6.0; `large.py` run with 0.4.33's
PyPI wheel and with this build, each alone). Summed two-qubit gates over
the 32 circuits: CX 4982 → 4341 (Qiskit 5246), CZ 4742 → 4226 (Qiskit
5306); geometric mean against Qiskit 0.962× → 0.870× (CX), 0.914× →
0.832× (CZ). Hamiltonian-8 CX 329 → 186, CZ 317 → 179; Hamiltonian-16
1458 → 1083, 1336 → 1064; Clifford+T-8 235 → 159, 233 → 166; adders and
QFT-8 a few fewer. No row has more two-qubit gates; 4 have more gates in
all for fewer two-qubit ones. Time summed: CX 1.84 → 5.71 s, CZ 7.84 →
13.36 s (Hamiltonian-16 CZ 3.20 → 6.59 s). `calibrated.py`: QCC moved
(`regions=0`) Fez 0.318 → 0.356, Torino 0.188 → 0.226, Marrakesh 0.411 →
0.446, Kingston 0.480 → 0.509 in geometric mean of the estimated
success; the default (with the bridge's regions) unchanged but Kingston
0.514 → 0.515 (4 rows better, none worse); Sherbrooke (127 qubits)
unchanged. `check.py` identical: chips of 128 qubits or fewer take the
old path. Rust tests 165 (3 new: regions hold their layout and are
connected; networks and windows on a 12 × 12 grid found in regions and
equivalent; whole compilations on it equivalent), each mutation-checked
(ends of a window not mapped back, final layout not lifted). Python 380
passed, 4 skipped.

**Learned.** Routing the windows on the region as well lost rows
(QAOA-16 CZ 217 → 226): the routed windows on the whole chip had been
winning. Regions on the 120- and 127-qubit machines were 8.5× faster
but lost gates on several rows, so they stay above 128 only. Margins of
2, 4 and 6 qubits differ by a few rows either way.

**Next.** Regions or a faster path for the 65–128-qubit machines without
losing rows; the bridge's regions' time now that the whole machine has
networks (`regions=1`); the 16-qubit Hamiltonian's time on the Heron.

## 2026-12-29 — Compiled for the machine's best regions (0.4.33)

**What.** `qevedo.compiler.qiskit.compile(circuit, backend)`, for a
backend that reports gate errors, now compiles the circuit not only for
the whole machine but also for a few regions of it, moves each result to
its best qubits (the exact search of 0.4.32) and keeps the one with the
highest estimated success, the whole machine's on a tie. The regions come
from `good_regions` in `python/qevedo/compiler/calibration.py`: from every
machine qubit a region grows by the outside qubit whose cost (readout plus
its mean physical single-qubit gate, in −log(1 − error)) plus three times
its cheapest coupler into the region is lowest, never through a gate that
cannot run; `_regions` in `qiskit.py` takes the cheapest region with as
many qubits as the circuit, and with 2 and 4 more, and
`_compiled_where_best` compiles each as a `DeviceSpec` of its own (as the
connected part of a machine with broken couplers already was). A new
keyword `regions` limits how many are tried; `regions=0` is 0.4.32. The
core is untouched.

**Why.** Next 20 (a) of experiments.md: on the directed-ECR Eagle snapshot
(FakeSherbrooke) Qiskit level 3 led QCC (0.072 against 0.060), since it
lays out with the errors before routing, while QCC's move can only keep
the wiring its coupling-only layout chose, and on Eagle few placements
share it. Compiling onto the machine's strong subgraphs is published
(variation-aware qubit allocation, Tannu and Qureshi, ASPLOS 2019,
arXiv:1805.10224; candidate subgraphs scored and the best kept, Ji,
Brandhofer and Polian, arXiv:2207.08205), can be checked end to end with
`calibrated.py`, and needs no change to the core's layout, which would
change every chip benchmark. A scratch prototype showed every Sherbrooke
row better before anything was written.

**Measured.** `benchmarks/compilation/calibrated.py` (now with a "qcc
moved" column, `regions=0`; 4-vCPU Xeon VM, Qiskit 2.6.0,
qiskit-ibm-runtime 0.53.0, one compilation per row, run alone). Geometric
mean of the estimated success over the 16 measured circuits, QCC in place
/ moved (0.4.32) / default (0.4.33) / Qiskit level 3: Fez 0.138 / 0.318 /
0.377 / 0.276, Torino 0.108 / 0.188 / 0.247 / 0.157, Marrakesh 0.186 /
0.411 / 0.502 / 0.379, Kingston 0.354 / 0.480 / 0.514 / 0.430,
Sherbrooke 0.054 / 0.060 / 0.115 / 0.072. 62 of 80 rows better than the
move, none worse; rows below Qiskit 19 → 4 (Kingston QV-8 by 0.001 in
log10; Sherbrooke QV-16 −3.41 against −3.04, GHZ-8 and GHZ-16 by 0.003).
Largest: Sherbrooke QFT-16 −2.007 → −1.023 (Qiskit −1.209), Fez
Hamiltonian-16 −2.13 → −1.55 (Qiskit −2.41). Gate counts change where a
region wins: against the moved output 31 rows have fewer two-qubit gates
(Fez Hamiltonian-8 322 → 184 CZs, Clifford+T-8 228 → 160), 24 more
(Sherbrooke QV-16 849 → 1161 ECRs, kept for its estimate), 25 as many.
All 160 QCC outputs checked (gates offered with errors below 1, the bit
distribution of the input). Time summed over the 16 circuits, moved →
default: Fez 8.1 → 39.4 s, Torino 7.8 → 44.8, Marrakesh 8.5 → 44.8,
Kingston 9.4 → 43.1 (about 5×), Sherbrooke 72.4 → 112.7 s; Qiskit 0.6–0.7
s. `check.py` unchanged (core untouched); core tests 162, Python 384 (24
new: regions connected, distinct and clear of broken qubits and couplers
on random grids; the best region where the good qubits are; a grid whose
good corner the regions find; IBM snapshots never below the move, with
distributions and an observable through the layout; `regions=0` is the
move alone), wasm builds. Mutations: no regions, the worse candidate
kept, regions grown from the costliest neighbour each fail 2 tests;
dropping the `isfinite` coupler check is equivalent (an infinite offer
never enters the frontier).

**Tried and dropped.** Regions alone without the whole machine (rows
worse on three Heron snapshots); one size of region with k = 1–6 regions
(n + 2, k = 6 is 1–2% better on four snapshots for twice the regions'
time); coupler weights 1 and 8 (flat against 3). See experiments.md.

**Learned.** The core compiles a small circuit worse on a large machine
than on a small region of it (Fez Hamiltonian-8 322 against 184 CZs):
the 19-qubit chip of `device.py` could not show it. Finding why is now
first in Next; it may also cut the time the regions cost.

**Release.** 0.4.33 (1d40691): Release run 52492209405 lost its macOS
aarch64 wheel runner on attempts 1–3 ("cancelled"); `retry-release.yml`
reran it and attempt 4 passed every job, published to PyPI (0.4.33, six
files, 10:58 UTC) and created the GitHub release v0.4.33. qevedo.com
(95985ed: methods entry, benchmarks paragraph and table, home highlight)
was live 2 minutes after the push (Last-Modified 11:03:30 GMT).

**Next.** The core on a large machine (Next 0 first); the regions' time
(skip regions that cannot win); errors inside the core's layout and
routing; idle errors in the score.

## 2026-12-27 — The compiled circuit on the machine's best qubits (0.4.32)

**What.** `qevedo.compiler.qiskit.compile(circuit, backend)` gains
`noise_aware` (default True). When the backend or `Target` reports gate
errors, the circuit QCC compiled is moved, gate for gate, to the qubits of
the machine wired the same way where its estimated success, the product of
1 − error over its gates and readouts, is highest. The new module
`python/qevedo/compiler/calibration.py` does the search
(`best_placement`, `placement_cost`): the cost (−log of the estimate)
splits into a cost per circuit qubit on each machine qubit and per
coupler on each machine pair, by direction (infinite where a gate cannot
run), and a branch and bound places qubits one at a time, each beside a
placed neighbour, cheapest candidates first, cutting a branch when its
cost plus the cheapest each unplaced qubit and coupler could cost reaches
the best found. The circuit moves only if strictly cheaper; the search
stops after 200 000 steps with the best found. The layout reported to
Qiskit follows the move. DeviceSpecs, device names and targets without
errors are untouched.

**Why.** Next 20 of experiments.md, measured on 2026-12-22: QCC placed by
the coupling graph alone, and its circuits on IBM snapshots had half the
estimated success they could have on the same qubits' wiring. Every
circuit compiled for a real machine gains from it, with no gate more; the
technique is published (mapomatic, Nation and Treinish,
arXiv:2209.15512; Qiskit's VF2PostLayout) and verifiable end to end. It
was chosen over the rest of Next 0 (measured circuits: a niche layout
case, two plugin rows, timing jobs, mid-circuit segments with no
benchmark yet) as the largest effect on what users run.

**Measured.** `benchmarks/compilation/calibrated.py` (new; 16 measured
circuits × FakeFez, FakeTorino, FakeMarrakesh, FakeKingston,
FakeSherbrooke of qiskit-ibm-runtime 0.53.0; 4-vCPU Xeon VM, Qiskit
2.6.0). Geometric mean of the estimated success, QCC in place → QCC
(Qiskit level 3, seed 1): Fez 0.138 → 0.318 (0.276), Torino 0.108 →
0.188 (0.157), Marrakesh 0.186 → 0.411 (0.379), Kingston 0.354 → 0.480
(0.430), Sherbrooke 0.054 → 0.060 (0.072). 72 of 80 rows better, none
worse; all 80 outputs have the in-place output's gates, only supported
gates with errors below 1, and the input's distribution (simulated on the
used qubits). The search took 5–100 ms per row (median 10 ms) and found
the exact optimum on every row (the same cost as an unlimited search). On
wide circuits on Fez: GHZ-32 0.15 s, Heisenberg-48 0.31 s, GHZ-120
0.29 s, all finished; GHZ-64 hit the step limit at 0.41 s, 1.6% (in −log)
above what 5 M steps find in 8.6 s. Qiskit's VF2PostLayout with
`strict_direction=True` reaches the same score on all 80 rows: the gain is
over QCC in place. `check.py` passes unchanged (the core is untouched);
core tests 162, Python 360 (46 new in `test_calibration.py`: the search
against brute force on 40 random small machines with one-way and broken
couplers, never worse at any step limit, moves through the bridge with
counts, observables through the moved layout, IBM snapshots; mutation
checks: an overstated bound fails 26, flipped directions 17, the bridge
without the move 3), wasm builds.

**Tried and dropped.** The 2026-12-22 baseline (VF2PostLayout with
`strict_direction=False`, Fez 0.280, 5 Torino rows worse) was the
competitor at a weaker setting; at its right setting it ties. A Rust port:
not needed at these sizes. See experiments.md.

**Learned.** Check the competitor's pass at its right setting before
calling a gain; undo mutations from a backup copy, not `git checkout`.
On Eagle's one-way couplers few placements share the wiring, and
Qiskit's layout chosen with the errors before routing wins there: errors
belong in the core's layout next.

**Release.** 0.4.32 (b6380ff): Release run 52083048376 lost its macOS
x86_64 runner on attempts 1–3 ("cancelled"); `retry-release.yml` reran it
and attempt 4 passed every job, published to PyPI (0.4.32, six files) and
created the GitHub release v0.4.32. qevedo.com (1ed2cda: methods entry,
benchmarks paragraph and table, home highlight) was live 2 minutes after
the push (Last-Modified 10:10:33 GMT).

**Next.** Next 20 (a)–(d): errors in the layout before routing and in
routing, idle errors, the search for wide circuits; Next 0's open items.

## 2026-12-25 — Measured circuits compiled as well as unmeasured ones (0.4.31)

**What.** A circuit's final measurements (each after everything else on
its qubit and on its bit, barriers aside) are now compiled apart from the
rest. `core/src/permutation.rs` gains `final_measurements`, which splits
them off (with the barriers after which their qubits only wait for them),
and `measured_where_they_end`, which puts each back on the wire where its
qubit's state ends. `compile_relabelling` (all to all) compiles the body
and, with `IfMeasured`, lets its states move freely when every moved one
is measured; otherwise it compiles the body in place and the whole circuit
as before and keeps the cheaper. `compile_for_device` puts each measurement
on the physical qubit of its qubit's final layout (a circuit with a qubit
that is only measured, after every qubit the body uses, is compiled whole
as before), and the plugin's `compile` puts them back where they were.
`keep="counts"` keeps the three candidates of 0.4.30: the bindings take
`whole=True` for the circuit compiled with its measurements.

**Why.** Next 0 of experiments.md, found on 2026-12-23: a measurement
stops the passes that read the whole circuit at once (a measured circuit
is no circuit of Pauli exponentials to the network), so the measured
8-qubit Hamiltonian kept 189 CXs all to all against 101 unmeasured. Every
circuit that runs on a machine is measured, and none of the benchmark
scripts measured its circuits, so this was invisible in every table. The
fix is exact (measurements that end their qubits commute with nothing
after them, and follow the states) and cheap.

**Measured.** `benchmarks/compilation/measured.py` (new): the 8- and
16-qubit circuits of circuits.py with `measure_all`, default contract,
all to all and on the 19-qubit chip, CX and CZ, with the build before
(0.4.30) and after, on the same machine (4-vCPU Xeon VM, Qiskit 2.6.0);
every output checked by simulation (bit distributions through the
output's own measurements). Summed two-qubit / all gates, measured,
before → after: all to all CX 2089 / 6916 → 1922 / 6759 (unmeasured 2006
in place), CZ 2070 / 9858 → 1915 / 9255; chip CX 4190 / 10057 → 4077 /
9882, CZ 4253 / 18089 → 4097 / 17594, the same as the unmeasured circuits
row for row. Against Qiskit level 3 on the measured circuits, geometric
mean of two-qubit gates: all to all CX 0.958× → 0.909×, chip CX 0.868× →
0.840×, CZ 0.952× → 0.907× and 0.862× → 0.825×. Largest rows: the
Hamiltonians (8 qubits all to all 189 → 101, chip 273 → 186; CZ 174 → 101,
253 → 181) and the chip CZ adders (57 → 52, 139 → 119). No QCC row gains
a two-qubit gate; 8 rows gain single-qubit gates (4 with fewer two-qubit
gates, up to 64 more at chip CZ Clifford+T-16 691 / 2621 → 679 / 2685; 4
with as many, 3 to 17 more). As Qiskit's optimization stage on the chip:
CX 5090 → 5090, CZ 4793 → 4757; two rows gained CZs (QFT-8 93 → 98,
Clifford+T-8 233 → 240), six lost some (adder-16 168 → 149). Single-run
medians of QCC on the chip, measured: CX 0.103 → 0.123 s, CZ 0.194 →
0.252 s (the body now gets its networks, which take time). Unmeasured
circuits are unchanged: `check.py` passes, and `paired.py` (old
and new wheels, 3 interleaved repetitions) finds all 300 jobs with the
same outputs, at 0.966–1.045× the time per group (geometric means; the
plugin CX group 0.73 → 0.74 s summed). `ends.py`: the 128
counts rows of the final build are identical to the recorded ones, and a
full run of the change showed no other row changed. Core tests 162 (5
new), Python 312 (2 new, both failing on 0.4.30), wasm builds.

**Tried and dropped.** `keep="counts"` with the core's split in place of
the measured candidate: 3 of 128 counts rows gained two-qubit gates (chip
CX Clifford+T-8, product input, 173 → 187). The split plus the whole
circuit without the Python candidates: 9 rows worse (chip CX QFT-8 as
built 11 → 24). All four candidates: one gate better on one row for 1.8×
the time. See experiments.md.

**Learned.** The benchmark measured nothing, so a 1.9× gap on the most
common kind of input went unseen; `measured.py` covers it now. `ir::cost`
counts measurements as gates. A device test must use every qubit in the
body, or it tests the fallback.

**Release.** 0.4.31 (c993e73): the Release run 51767445702 passed every
job (macOS aarch64 waited a few minutes for a runner); PyPI has 0.4.31
with six files, and the GitHub release is v0.4.31. qevedo.com (e9a71d1:
methods entry, benchmarks paragraph and table, home highlight) was live
within 4 minutes of the push (Last-Modified 10:16:28 GMT).

**Next.** Next 0: a place in the layout for qubits that are only measured,
the plugin's two worse rows, measured jobs in `paired.py`, the same split
between mid-circuit measurements.

## 2026-12-23 — Compiling with the circuit's ends known (0.4.30)

**What.** A new option, `keep`, says what a compilation must keep:
`"unitary"` (the default, unchanged), `"state"` (the state from |0...0>)
or `"counts"` (the distribution of the measurements). It is in
`CompileOptions`, `qcc compile --keep`, `qevedo.compiler.qiskit.compile`
and the core's `compile_relabelling` / `compile_for_device` bindings.
`core/src/boundary.rs` (new) rewrites the compiled circuit, all to all or
on the chip's physical qubits:

- blocks whose qubits are both still |0> are state preparations (Schmidt
  decomposition: one CX, none for a product); with one such qubit,
  isometries (two CXs, from the up-to-diagonal synthesis of U†); diagonal
  gates on |0> go; wires a block leaves in |0> (a SWAP with an idle qubit)
  stay known; single-qubit runs on |0> wires are given to the next block;
- with `"counts"`, blocks after which both qubits are measured at once are
  synthesized up to a diagonal (two CXs; Shende, Markov and Bullock,
  arXiv:quant-ph/0308033, with the closed form of Qiskit's former
  `TwoQubitDecomposeUpToDiagonal`), diagonal gates before measurements
  go, and a block with |0> inputs before measurement only prepares the
  magnitudes of its state;
- each replacement is checked on the gates synthesized before it is used;
  rounds repeat while cheaper, then the pipeline runs again on the same
  pairs and the rewrite after it (at most twice); on a directed chip the
  gates are turned round after.

For `"counts"`, `NativePipeline` also compiles the circuit without its
final measurements (trailing barriers dropped), in place and free to move
the states, puts the measurements back where the states end, and keeps
the cheapest of the three.

**Why.** Item 21 of Next, which the owner's 2026-12-22 session asked to
take first: its Python prototype found 0.888× the CXs all to all and
0.928× on the chip from the |0> start alone, more than any recent change.
The technique is textbook (state preparation and up-to-diagonal synthesis
of two-qubit blocks), verifiable end to end by simulation, and no other
compiler of the benchmark offers a contract between the unitary and the
counts (Qiskit's measurement passes remove diagonals and swaps before
measurement only).

**Measured** (`benchmarks/compilation/ends.py`, complete run, every one
of 640 outputs checked by simulation; 4-vCPU Xeon VM, Qiskit 2.6.0). With
a seeded random single-qubit layer before each circuit ("product"),
summed two-qubit gates, QCC / state / counts / Qiskit / Qiskit measured:
all to all CX 2006 / 1952 / 1844 / 2143 / 2143, CZ 1993 / 1937 / 1837 /
2143 / 2143; chip CX 4085 / 3980 / 3945 / 5127 / 5153, CZ 4091 / 3987 /
3969 / 5185 / 5217. Heisenberg chains 84 → 76 → 73, 180 → 164 → 157;
Quantum Volume 8 on the chip 111 → 103 → 100 (Qiskit 108); deep circuits
barely move (the chip Hamiltonian-16 1002 → 1001). No row has a CX more;
8 of 128 chip CX rows have up to 17 single-qubit gates more. As built
(the QFT and Heisenberg chain from |0...0> need no CX at all), summed
0.691× / 0.651× all to all and 0.849× / 0.847× on the chip with CX.
Medians of one compilation: 1.2–1.9× the usual time with `"state"`,
3.3–6.8× with `"counts"`. `check.py` unchanged (the default path returns
before the new code); core tests 157 (7 new), Python 310 (11 new), wasm
builds.

**Tried and dropped.** The rewrite without the pipeline after it (chip
CX QFT-16 520 → 971 gates in all for 353 → 212 CXs); Counts as one greedy
run (costlier than State on some inputs); counts on the measured circuit
only (Hamiltonian-8 185 against 113 unmeasured); trailing barriers kept
(28 CXs against 15 on a random circuit); measurements mapped through the
whole output permutation after SWAP elision (wrong qubits, caught by the
distribution check). See experiments.md.

**Learned.** `collect_blocks` emits a wire's leading single-qubit run
outside the first block on it; the benchmark's QFT and Heisenberg chain
are trivial from |0...0>, so state-contract ideas need product inputs to
be measured fairly; QCC compiles some measured circuits much worse than
unmeasured ones with the unitary contract too (Hamiltonian-8 189 against
113), now Next 0.

**Release.** The first Release run of 0.4.30 (51300222105) failed in
`sdist`: maturin 1.17.0, newer than 0.4.29's 1.16.0, added its own growing
output under `python/dist/` to the sdist until the runner's disk was full
(macOS x86_64 also lost its runner). `[tool.maturin] exclude` now leaves
`dist/` out; the commit that adds it changes `pyproject.toml`, which
starts the Release workflow again for the unpublished 0.4.30. That run
(51307782532, commit 8b7a671) passed every job: 0.4.30 is on PyPI with its
six files and the GitHub release v0.4.30. qevedo.com (215535c: methods
entry, benchmarks paragraph and table, home highlight) was live 5 minutes
after the push (Last-Modified 10:31:33 GMT).

**Next.** Next 0 (measured circuits, exact and cheap), then Next 21:
known inputs inside routing and gathering, exact isometry minima, basis
states beyond |0>.

## 2026-12-23 — Networks kept in place, and a window at a time (no release)

An interactive session of the owner's, after the entry below.

**Why.** The stabilizer prototype showed QCC's all-to-all output for a
coupled-cluster ansatz with 2.7 times the CXs of its own output for a
line of qubits (2082 against 784 at 8 qubits). A circuit for a line is a
circuit for all pairs, so the all-to-all path was missing something.

**Found.** Two things, by printing the candidates at the point of choice.

1. The whole circuit's Pauli network was there, with 437 CXs, but it left
   the qubits permuted, and the circuit was not measured and
   `relabel_outputs` was off, so `best_pipeline` refused it and kept the
   direct compilation. The search is only run without permuting when
   *no* candidate is allowed; the direct one always is.
2. Above 400 rotations (`MAX_ROTATIONS`) no network is tried all to all.
   On a chip the windows of `windowed_on_chip` still are, which is why
   the line won at 12 qubits too (1872 rotations).

**Changed** (`core/src/passes.rs`).

1. `best_pipeline`: if a refused candidate was cheaper than the best one
   kept, search again with `Relabel::Never` and keep the cheaper of the
   two (the kept one on ties). Costs a second search only then.
2. `windowed_networks`: for circuits of Pauli exponentials over the
   rotation limit (`pauli_network::of_exponentials` and not
   `dense_in_cx`), the circuit lowered to CX is cut by
   `device::windows` at each of the chip's widths (32, 48, 64, 96
   two-qubit gates), each window replaced by its network when that has
   fewer CXs, and the result goes through the pipeline as one more
   candidate, judged as the whole network is (`paying_network`).

**Tried and dropped.** Windows below the limit too: on the benchmark's
Hamiltonians they won nothing and took the compile time from 9 / 21 / 42
ms to 17 / 37 / 75 ms (8, 16, 32 qubits); on the 320-rotation ansatz the
whole network (449) beats the best windows (771). A line or a complete
coupling graph as an extra all-to-all candidate: the complete graph gave
2118, no better than direct.

**Measured** (`{rz, sx, x, cx}`, all to all, not measured; circuits of
`python/tests/test_exponentials.py` and `benchmarks/ideas/stabilizer_aware.py`):

| Circuit | Rotations | Before | After | Qiskit level 3 |
|---|---|---|---|---|
| Coupled cluster, 8 qubits | 320 | 2082 CXs, 0.08 s | 449, 0.19 s | 2141 |
| Coupled cluster, 10 qubits | 850 | not measured | 2745 | 6510 |
| Coupled cluster, 12 qubits | 1872 | 15708, 0.46 s | 7137, 1.57 s | not measured |
| Benchmark Hamiltonian, 8 qubits, in place | 32 | 189 | 113 | |

One seed of Qiskit (0) and circuits of our own: not a comparison to
publish. `benchmarks/compilation/check.py` passes with the same counts
and times, `small.py` gives 834 and `heldout.py` 10014 as before.

**Checked.** 150 core tests and 301 Python tests pass (6 new: the two
circuits above equal to their inputs on three random states and no
costlier than recorded; relabelled results no costlier than in-place
ones). Three mutations (the second search switched off, the windows
switched off, the window's comparison reversed) each fail a test.
`cargo fmt`, `clippy -D warnings` and the WebAssembly build pass.

**Next.** The same two gaps on the chip's logical candidates
(`with_and_without_network` always allows relabelling, so only the
second applies there); the order of excitations (**Next** 22); a
standard chemistry suite instead of our own ansatz before any claim.

## 2026-12-23 — An idea measured: rotations rewritten with what is known about the state (no release)

An interactive session of the owner's. No code of the compiler changed.

**What.** `benchmarks/ideas/stabilizer_aware.py` follows the Pauli
operators that stabilize the state through a list of rotations: at the
start the stabilizers of the preparation (Z on every qubit, with signs),
after each rotation about P the ones that commute with P (all of them,
carried through, when the angle is a multiple of pi/2). A rotation about
a known operator is a global phase; any other may be multiplied by known
operators that commute with it, and the script takes the product of
lowest weight (every subset tried).

**Measured** (`results/stabilizer_aware.csv`; every rewritten list
prepares the same state as the original, and QCC's all-to-all output of
it too):

| Rotations | Qubits | Pauli weight | CX all to all | CX chip |
|---|---|---|---|---|
| Coupled cluster, Hartree-Fock | 8 | 1696 → 1408 | 2082 → 452 | 779 → 810 |
| | 12 | 12504 → 9932 | 15708 → 12135 | 8906 → 7627 |
| Random Hamiltonian | 8 | 129 → 121 | 189 → 175 | 170 → 181 |
| | 16 | 263 → 253 | 335 → 333 | 980 → 874 |
| Heisenberg, Neel state | 8 | 168 → 160 | 84 → 80 | 84 → 80 |
| | 16 | 360 → 344 | 180 → 172 | 180 → 172 |
| QAOA ring | 8, 16 | unchanged | unchanged | unchanged |

**Read with care.** The weight column is the idea; the CX columns are
the idea through QCC's heuristics, and two of them got worse on the
chip, where the lowest weight is not the lowest cost. The jump from 2082
to 452 is mostly QCC doing better on the second list, not the rewrite:
its all-to-all output for the first list has 2.7 times the CXs of its
own chip output (779), which should never happen. That is a finding
about the all-to-all path, logged in **Next** 22 with the idea.

**Next.** **Next** 22 in `experiments.md`.

## 2026-12-22 — Broken couplers left out, and what better qubits would give (no release)

An interactive session of the owner's. The Qiskit bridge changed; the core
did not.

**What.** `benchmarks/ideas/noise_layout.py` compiles the benchmark
circuits (8 and 16 qubits, all measured) for three IBM calibration
snapshots and estimates each result's success as the product of
(1 - error) over its gates and readouts. Its first run found a fault, not
a gain: QCC put gates on couplers the snapshot reports with an error of 1,
the provider's mark for a failed calibration (329 gates on FakeFez over
the 16 circuits, 263 on FakeTorino, 113 on FakeMarrakesh). A circuit like
that returns noise on the machine.

**Fixed.** `device_from_backend` now leaves those couplers out
(`calibrated=False` keeps them: the profile generator uses it, so shipped
profiles stay the machine as built). Without them FakeTorino's qubit 86 is
cut off, and the core refuses a graph that is not connected, so `compile`
now takes the largest connected part of any device, renumbers it for the
core and writes the result back on the machine's qubits (layout
included). Tests: no compiled gate on a broken coupler on three
snapshots, distributions kept, a device in two parts, the refusal when
the circuit does not fit the part; four mutations of the new code each
fail a test. 295 tests pass; `benchmarks/compilation/check.py` passes.

**Measured, the idea itself** (`results/noise_layout.csv`, after the
fix). Moving each compiled circuit to better qubits of the same wiring
(Qiskit's `VF2PostLayout` as the searcher; gate counts unchanged,
distributions checked up to 20 qubits):

| Snapshot | QCC | QCC moved | Qiskit level 3 (seed 0) | CZs QCC / Qiskit |
|---|---|---|---|---|
| FakeFez | 0.131 | 0.280 | 0.278 | 4872 / 5381 |
| FakeMarrakesh | 0.178 | 0.388 | 0.362 | 4864 / 5381 |
| FakeTorino | 0.108 | 0.135 | 0.158 | 4906 / 5464 |

Geometric mean of the estimated success over the 16 circuits. Not a
publishable comparison (one seed, an estimate without idle errors, our
own circuits); it says where QCC stands: with 10% fewer CZs it still
loses to Qiskit on expected success until it chooses its qubits by the
calibration, and with the move it is level or ahead on two of three
snapshots. On FakeTorino the move made 5 circuits worse by this
estimate, since Qiskit's score is not the exact product.

**Next.** **Next** 20 in `experiments.md`: the same-wiring search with an
exact score inside `compile(circuit, backend)`.

## 2026-12-22 — An idea measured: boundary-aware compilation (no release)

An interactive session of the owner's. No code of the compiler changed.

**What.** `benchmarks/ideas/boundary.py` takes QCC 0.4.29's outputs for the
benchmark circuits (8 and 16 qubits, `{rz, sx, x, cx}`, all to all and on
the 19-qubit heavy-hex chip), collects their two-qubit blocks with Qiskit,
and replaces the blocks at the ends by shorter circuits where Qiskit's
state preparation, isometry or up-to-diagonal synthesis has fewer CXs. A
wire counts as |0> until a gate touches it, and again after a block that
leaves it in |0> whatever comes in on the other wire (a SWAP with an idle
qubit).

**Why.** The owner asked for new ideas. The log's gains of the last weeks
are fractions of a percent from ever finer searches over the same
contract: the whole unitary. No entry of `experiments.md` uses the
circuit's ends.

**Measured** (`results/boundary.csv`; every output checked against QCC's:
same state from |0...0> for "zero", same distribution for "zero +
measured"). All to all: 2082 → 1849 CXs with zero (0.888×), 1815 with
both (0.872×). Chip: 4077 → 3785 (0.928×), 3766 (0.924×). By family at 16
qubits, all to all / chip, zero + measured: QFT 262 → 147 / 353 → 235,
Heisenberg 180 → 149 / 180 → 148, adder 92 → 78 / 133 → 118, Quantum
Volume 369 → 345 / 735 → 701, QAOA 96 → 93 / 178 → 168, Clifford+T 151 →
146 / 693 → 667, Hamiltonian 332 → 325 / 1006 → 995, GHZ unchanged.
Without the QFT and the adder, whose inputs are all |0> (a real program
would prepare an input first): 0.949× / 0.936× all to all, 0.963× / 0.957×
on the chip.

**Learned.** Qiskit's `ConsolidateBlocks` on QCC's all-to-all
Hamiltonian-16 output needs 329 CXs where QCC has 332: three CXs are left
in blocks as they stand. The measurement adds little on the chip in this
prototype because few blocks are last on both wires after routing; inside
the pipeline more would be.

**Next.** Next 21 in `experiments.md`: the same inside the pipeline, as an
option with its own check.

## 2026-12-21 — Phased X rotations: compiling for IQM's {r, cz} (0.4.29)

**What.** `core/src/one_qubit.rs`: two single-qubit bases on Qiskit's
`r(θ, φ) = Rz(φ) Rx(θ) Rz(-φ)` (IQM's `prx`): `Basis1q::Zr` with a Z gate,
from `Rz(φ) Ry(θ) Rz(λ) = Rz(φ + λ) r(θ, π/2 − λ)` (one `r`, at most one
`rz`; a π rotation is one `r`), and `Basis1q::Rr` without one, from
`r(π, (φ − λ + π)/2) r(θ − π, π/2 − λ)` (at most two, as Qiskit's `RR`),
with their counts from `Shape` and from the angles. `gates::r`, `r` in
`signature` and `matrix_1q`, the Python reference (`synthesis/gates.py`,
`synthesis/one_qubit.py`), the OpenQASM emitter (defines `gate r` when used,
as Qiskit's exporter does), the Qiskit bridge (`device_from_backend` accepts
`{r, cz}`) and the plugin. `two_qubit.rs`: for these bases only
(`TwoQubitSynth::with_flips`, set by `Lowering::new`), the dressing moves the
rotations next to a gate again after a Pauli moves (up to 4 rounds) and moves
π rotations about any axis whose image is a product (`move_flips`).
`passes.rs`: on these machines the Pauli network reads the circuit lowered to
`{rz, sx, x, cx}` (`lowered_to_cx`). `run.py --gates r cz` writes
`results/compilation_r_cz.csv`.

**Why.** Next 18, written by the owner's 2026-12-19 session: `{r, cz}` failed
with "no universal single-qubit basis", so QCC could not compile for IQM's
machines. It is a published, standard decomposition (the ZYZ angles, as
Qiskit's `RR` basis), verifiable end to end today, and it opens a vendor.

**Measured.** All to all on the 24 benchmark circuits, `{r, cz}`: QCC 0.946×
Qiskit 2.6.0's two-qubit gates and 0.545× its gates in all (pytket 2.18.6:
0.998× / 1.592×, UCC 0.4.12: 1.015× / 1.347×), no more two-qubit gates than
Qiskit on any circuit; all 32 outputs of up to 8 qubits match. Without the
network's reading in IBM's gates the Hamiltonians kept 181 / 390 / 738 CZs;
with it 101 / 307 / 657, as with `{rz, sx, x, cz}`. Lone CX: 6 gates → 3.
Rust's per-gate lowerings of the standard gates: 230 gates (Python 238) on
`{r, cz}`, 208 (216) on `{rz, r, cz}`. The usual gate sets are untouched: all
300 `paired.py` jobs byte-identical, `check.py` passes, times 1.00–1.04× in
geometric mean per group (an A/A reads 1.00–1.01×).

**Tried and dropped.** The extra dressing for every basis (10 of 300 jobs
changed, a held-out Clifford+T circuit from 824 to 940 gates, up to 1.10× the
time); symmetric variants of the CX class (Heisenberg 1143 → 1170 gates);
rounds without `move_flips` (lone CX on `{r, cz}` still 6).

**Learned.** The single dressing pass and Pauli-only moves suit bases priced
by angles; a basis priced by its rotation axis needs moves that are not
Paulis. Phase folding finds nothing without a Z gate (adder 106 CZs on
`{r, cz}` against 85).

**Release.** Version 0.4.29 is on master (0613001), but Release run
50777280341 failed: both macOS wheel jobs were cancelled for lack of a
hosted macOS runner, so nothing was published and qevedo.com was not
updated. CI of the feature commit (ca7a08c) passed.
Rerun by the owner's session on 2026-12-21: the macOS wheels built and
0.4.29 is on PyPI. qevedo.com has its entries since 2026-12-22 (phased X
rotations; real machines and the Qiskit bridge, first released here).
`retry-release.yml` now reruns a failed Release run by itself.

**Next.** Phase folding and device profiles for phased X machines (Next 18).

## 2026-12-19 — Real machines: a device catalogue and a Qiskit bridge (not released)

An interactive session of the owner's, not a routine run. Python only; the
Rust core is unchanged, so no compilation's output or time changes.

**What.** `python/qevedo/compiler/devices.py`: `list_devices`, `get_device`
(the profiles in `profiles/`, by name) and the layouts `line`, `ring`,
`grid`, `heavy_hex`, `all_to_all`. New profiles: `ibm_aachen`, `ibm_boston`,
`ibm_fez`, `ibm_kingston`, `ibm_marrakesh`, `ibm_miami`, `ibm_pittsburgh`,
`ibm_sherbrooke`, `ibm_torino` (written by `python/tools/make_ibm_profiles.py`
from the fake backends of qiskit-ibm-runtime 0.53.0), `ionq_forte`,
`quantinuum_h2`, `quantinuum_helios`. `python/qevedo/compiler/qiskit.py`:
`compile(circuit, target)` (a backend, a `Target`, a `DeviceSpec` or a
device's name) compiles a Qiskit circuit with QCC's own layout and routing
and returns a Qiskit circuit on the machine's qubits, with the input's
classical bits and registers and a `TranspileLayout`;
`device_from_backend`, `from_qiskit`, `to_qiskit`. `DeviceSpec` has a
`description`. CLI: `--device` takes a device's name or a YAML path, and
`qcc devices` lists the catalogue. `__version__` is read from the
installed package (it said 0.1.1).

**Why.** The compiler shipped three toy profiles and no way to reach a real
machine except through the optimization plugin, which leaves layout and
routing to Qiskit. The plan's north star is compiling for every technology
from the device's description.

**Checked.** `python/tests/test_hardware.py` (51 tests; 270 in all, 219
before). `heavy_hex(8, 16)` equals the couplings of the six 156-qubit Heron
snapshots, and `grid(12, 10)` Nighthawk's. `compile` keeps the unitary
(through `Operator.from_circuit`, which undoes the reported layout) on 36
random circuits over a line, a ring, a grid, a directed line, an all-to-all
ion set and a heavy-hex cell, with and without `relabel_outputs`; moved
observables keep their expectation values; measured circuits keep the exact
distribution of their classical bits, mid-circuit measurements included;
every gate of a result is one the backend's target supports, on FakeFez
and FakeSherbrooke too. Four mutations of `qiskit.py` (final layout equal to
the initial one, initial equal to final, classical bits reversed, couplings
never directed) each fail 2 to 28 tests.

**Learned.** The core has no single-qubit basis for a phased X rotation
(`r`), the only single-qubit gate of IQM's and Google's machines:
`{r, cz}` fails with "no universal single-qubit basis". Quantinuum is
covered because rx(a) is U1q(a, 0), and IonQ Forte through sx, x and a
virtual rz. `ccz` and `rccx` are known names without a definition in the
core; the bridge expands them through Qiskit's definitions. A routed
circuit may measure two classical bits on the same wire at different times
(a qubit moves onto a wire already measured), so tests must follow
measurements, not assume they come last.

**Next.** See Next items 18 to 20 in `experiments.md`.

## 2026-12-19 — Windows in the aligned compilation only where they won (0.4.28)

**What.** `core/src/device.rs`: `compile_with` returns a `Compiled`
(the circuit, whether the logical pipelines made a three-gate synthesis,
and `windows_won`: whether the cheapest candidate, before settling, was
one of `windowed_on_chip`'s). `compile_for_device` runs the aligned
second compilation with `Chip::NO_WINDOWS` unless the usual one's winner
was windowed. Test:
`compilations_without_a_windowed_winner_are_the_same_without_windows`
(12 Clifford+T circuits on the 8-qubit cell, CX and CZ: with no windowed
winner the compilation equals the one without windows; with one it is
cheaper; both cases occur; fails when `windows_won` is never set or set
one candidate late).

**Why.** Next 1 (windowed candidates' time). The 2026-12-17 stage
profile put the windows at the top of the chip rows that compile twice
(Quantum Volume, the QFT), where they never win, and listed this as not
exact. The first compilation is a cheap, direct predictor of the second:
the same circuit, the same layouts, only the three-CX templates differ.
It was chosen over the other Next 1 items because it can be checked end
to end on all 300 `paired.py` jobs in one run and reaches the slowest
rows.

**Measured** (4-vCPU VM; `paired.py` against 0.4.27's PyPI wheel). All
300 outputs byte-identical (3 repetitions over all 300, then 5 over the
92 chip jobs). Chip, medians of 5, geo: CX 0.924× (3.78 → 3.45 s summed),
CZ 0.924× (8.29 → 7.47 s); small chip 0.968× / 0.986×. Rows: QV-16 CX
837 → 555 ms, CZ 1693 → 1199 ms; QFT-16 CX 226 → 158 ms, CZ 578 → 385
ms; QV-8 99 → 67 / 195 → 134 ms; QFT-8 CX 94 → 76 ms. Paths that do not
compile twice on a chip (all to all, plugin, held-out) 0.988–1.018× geo
at 3 repetitions (noise). Core 146 tests, Python 219, clippy (Rust
1.100.1), the WebAssembly build, `check.py`.

**Learned.** Not every useful speed-up has to be exact: a gate predicted
from the first compilation was output-neutral on every benchmark. The
part that is exact (within one compilation) got its own test.

**Release.** 0.4.28 (0d89233): CI and the Release workflow passed, and
0.4.28 is on PyPI. qevedo.com commit 2027e01 adds the methods entry and a
sentence on the benchmarks page; 25 minutes after the push the live pages
still showed 2026-12-17's build (no Pages run for the commit was listed
yet), as after 0.4.25 and 0.4.26, which deployed later.

**Next.** The windows of the usual compilation (still the largest stage
of Quantum Volume on the chip); the orientation chosen per block inside
one compilation (Next 2), which would remove the second compilation
altogether.

## 2026-12-17 — Gathering's CX counts remembered, the same outputs (0.4.27)

**What.** `core/src/lower.rs`: `CxCounts`, the CX counts of two-qubit
unitaries by the bits of the unitary, shared by the threads of a
compilation through its `SynthesisCache` (`cx_counts`), and by the aligned
second compilation and the late reading (`SynthesisCache::aligned_beside`,
used by `beside_aligned`, `read_again_late` and `compile_for_device`).
`core/src/commuting_blocks.rs`: `gather_blocks_counting` prices cuts with
those counts; within one gathering (`gather_at`), `Crossings` remembers
each commutation check by the blocker and the crossed gates' indices, each
gate's unitary on the pair is made once, and the joined blocks from one
first cut to each last are multiplied out in one pass (`joined`), in the
same order as `pair_matrix` (now built from `pair_gate`), so the same
bits. `gather_blocks` keeps the plain path, which the tests compare with.
New `benchmarks/compilation/paired.py`: two builds side by side over 300
compilations, hashes and interleaved medians. Tests:
`remembered_cx_counts_are_the_counts` (0–3 CX unitaries, four threads
sharing one memo, each twice), `remembering_counts_and_crossings_changes_nothing`
(300 random circuits, both `permute`, one memo for all, outputs identical
to the plain path; fails with the joined product taken before its gate is
multiplied in, and with crossings keyed by the blocker and one gate).

**Why.** The last two releases made the chip 1.29× and 1.10× slower for
their gates; Next 1 asked for time. A callgrind profile of the whole
`compile_for_device` (inputs dumped from Python, a throwaway driver) on
the chip's 8-qubit Hamiltonian with CZ found gathering's `cx_count` at
19.8% of 24.5 G instructions (195 000 calls from `gather_at`, each a KAK),
where the 2026-11-17 profile of one candidate had found 5.3% and a memo
not worth it. A memo within the compilation hits 91% there (18 000
distinct), and is exact. Then `crosses` (the 8×8 commutation checks,
15%) repeated across cuts, and the cuts' products shared prefixes. This
was chosen over consolidation (measured first, below) because it is
exact and checkable byte for byte today.

**Measured** (4-vCPU VM; `paired.py` against 0.4.26's wheel from PyPI,
one warm-up, medians of 5). All 300 outputs byte-identical. New over old
time, geometric means: chip CX 0.993×, CZ 0.961× (11.54 → 11.05 s);
plugin CX 0.933×, CZ 0.966× (6.36 → 6.06 s); all to all CX 0.981×, CZ
0.925×; held-out Hamiltonians CX 0.968× (15.02 → 14.32 s), CZ 0.920×
(45.21 → 40.85 s); held-out Clifford+T 0.994× / 0.933×; `small.py`
all-to-all 0.919× / 0.864×, chip 0.973× / 0.932×; all 300 0.942×
(108.0 → 100.7 s). Largest: held-out Hamiltonian-13 CZ 3.27 → 2.32 s,
chip Hamiltonian-8 CZ 0.81 → 0.65 s, small Clifford+T-4 CZ all to all
42 → 15 ms. Slowest-looking: chip Clifford+T-16 CX 1.18× (0.81 → 0.96 s),
0.967× when rerun with 11 repetitions (noise). Callgrind, one core, chip
Hamiltonian-8 CZ: 24.47 G → 20.35 G (counts remembered) → 18.24 G
(crossings) → 16.93 G (joined products). Core 145 tests, Python 219, the
WebAssembly build, `check.py`.

**Learned.** Profiles of one candidate miss work that repeats across
candidates and rounds: gathering's counts were 5% of one candidate and a
fifth of the compilation. Consolidation, measured again on top of 0.4.26,
is mostly absorbed by 0.4.25–0.4.26 (see experiments.md).

**Next.** The windowed candidates (10% of that row, 25–40% of Quantum
Volume's), block synthesis (18%, already shared), SABRE (15%).

## 2026-12-15 — CZ results read again in another order (0.4.26)

**What.** `core/src/passes.rs`: `as_late_as_possible` puts a circuit's
instructions in another topological order, each as late as the
instructions after it on its qubits and classical bits allow (layers from
the end, original order within a layer). `read_again_late` optimizes a
final result once more from that order, with an aligned
`SynthesisCache`, and keeps it only if `cheaper` (no costlier in either
count, cheaper in one); only for CZ-like devices other than CX (where
`settles` is false and `aligns` true). `compile` (the Qiskit plugin's
entry) applies it after `beside_aligned`; `core/src/device.rs`:
`compile_for_device` applies it to the chosen result through
`on_physical_qubits` (rounds and turning gates around included). Tests:
`gates_as_late_as_possible_keep_the_circuit_and_each_wire_in_order`
(per-wire order with measures and a barrier, unitary, not vacuous; fails
when a layer reads only one wire), `reading_again_late_keeps_the_circuit_and_never_costs_more`
(CZ and CX, equivalence, pairs, never costlier, CX unchanged, some CZ
cheaper), and `repeated_rounds_…` states the new composition of
`compile` exactly.

**Why.** Rerunning the plugin's entry on QCC's own chip output (the
2026-12-11 check, which then found nothing for CZ) now took the chip CZ
QFT-16 from 1421 to 1351 gates: 0.4.25's aligned syntheses, on the
physical stage, reach a fixed point the rounds of `until_fixed_point`
cannot. Next 2 (gate order as a CZ candidate) said the order matters too;
a prototype over four orders found ALAP best (1340). This is a measured
weakness (QCC alone on the chip at 1421 against 1242 for Qiskit + QCC),
checkable end to end today, at the cost of one more optimization of one
circuit; consolidation (Next 3) costs a whole pipeline for similar rows.

**Measured** (4-vCPU Xeon VM, Qiskit 2.6.0; `device.py`, `plugin.py`,
`heldout.py` CX and CZ both families, `small.py` chip and all-to-all CZ,
`check.py`, all complete, every output state- or unitary-checked). Chip
CZ: QFT-16 353 / 1421 → 353 / 1340 (Qiskit 380 / 2022), Clifford+T-16
2699 → 2685, Hamiltonian-16 3833 → 3830, Hamiltonian-8 730 → 726,
Heisenberg-8 398 → 397; geo all gates over Qiskit 0.789× → 0.786×.
Plugin CZ: Hamiltonian-8 354 / 1283 → 351 / 1261, Heisenberg-16 844 →
838, Clifford+T-16 2437 → 2434, QFT-8 346 → 345, QV-16 4198 → 4197
(0.826× → 0.825×). Held-out CZ: Hamiltonians 9937 / 38481 → 9935 /
38399, Clifford+T 4167 / 16972 → 4162 / 16907. No row costlier; held-out
CX, `small.py` and `check.py` unchanged; CX outputs byte-identical. Time
(two workers, 0.4.25's wheel against the new build, interleaved, one
warm-up, medians of 5): chip CZ 1.10× geo (11.00 → 11.58 s summed; QFT-16
605 → 738 ms), plugin CZ 1.17× (5.06 → 5.99 s); chip CX 0.96×, plugin CX
0.97× (same code path: noise). Core 143 tests, Python 219, the
WebAssembly build.

**Learned.** Most of the gain is the aligned syntheses on the physical
stage (CZ 17697 → 17613 in the same order), the order adds the rest
(→ 17595); the usual syntheses in any order find 4–7 gates. Sequences of
readings were worse than ALAP once (17614): the first reading kept decides
the fixed point. With CX only QAOA-8 changed (231 → 226), all to all 1 gate
in 30751: not done there.

**Next.** The orientation chosen per block inside one compilation (the
time of 0.4.25 and this); other gate orders (random topological ones) and
the late order before routing; the chip CZ QFT-16, still 1340 against
1242 through Qiskit's routing.

## 2026-12-13 — Aligned three-CX syntheses as a second compilation (0.4.25)

**What.** `core/src/two_qubit.rs`: `TwoQubitSynth::aligned` puts two more
three-CX templates first among `cx_templates`' variants, CX; Rz_t(2b),
SX_c; CX; SX_c·Rz_c(π/2 − 2a), Rz_t(−2c); CX with every CX on the same
control (each way round), five single-qubit gates inside like Vatan and
Williams' form (arXiv:quant-ph/0308006) that QCC used alone, whose middle
CX is turned around. `core/src/lower.rs`: `SynthesisCache::aligned` makes
every lowering sharing it synthesize that way (including the prefetch
threads, `TwoQubitSynth::like`), and every cache records whether any
synthesis needed three two-qubit gates (`made_three_gate_syntheses`).
`core/src/passes.rs`: `beside_aligned` compiles with the usual cache, then,
for CX-like devices and only if a three-gate synthesis was made (else the
second would be identical), again with an aligned cache, keeping the
aligned result only if `cheaper` (no costlier in either count, cheaper in
one). `compile` (the Qiskit plugin) uses it; `compile_relabelling` (all
to all) only for devices other than CX. `core/src/device.rs`:
`compile_for_device` compiles a second time when the logical pipelines
made a three-gate synthesis (`compile_with` now returns that flag).
Tests: `aligned_templates_reach_their_points` (500 random Weyl points),
`aligned_syntheses_are_exact_and_no_costlier` (CX, CZ, CY, CH, ECR; both
objectives; CX, CZ and ECR align all 200),
`aligned_syntheses_are_a_candidate_that_never_costs_more` (Heisenberg-like
layers on 4 qubits, CX and CZ: equivalent, coupled, never costlier than the
usual compilation, some cheaper; fails when the aligned result is never
taken), and `repeated_rounds_…` now states the composition exactly.

**Why.** Next 1 was Qiskit's block consolidation as a candidate (plugin
QV-16: 3032 gates through Qiskit's `ConsolidateBlocks` + `UnitarySynthesis`,
3164 with QCC alone). Built in Rust it reached only 3162 (Heisenberg-16:
610 against 556). Both syntheses have the same counts in isolation; turning
the middle CX of each of Qiskit's three-CX blocks around gave 624 instead
of 556, so the gain was the orientation: with every CX of a block on the
same control, Z rotations pass all of them on one side and X rotations on
the other, which the later passes (shifts through CXs, Pauli and rotation
pairs) and SWAPs routed next to the block exploit. As the only form it was
mixed (QFT-16 on the chip 520 → 591 gates, most CZ rows worse), hence a
second compilation, never worse.

**Measured** (4-vCPU Xeon VM, Qiskit 2.6.0). `device.py` and `plugin.py`
in full: 12 chip-table rows and 8 plugin rows cheaper, none costlier,
Qiskit's rows identical. Plugin CX QV-16 3164 → 3002 gates (Qiskit alone
3182), QV-8 554 → 542, Heisenberg 613 → 537 and 293 → 261; plugin CZ QV
4259 → 4198 and 698 → 683, adder-8 56 / 231 → 54 / 224, QFT-16 1244 →
1242; plugin geometric mean of all gates over Qiskit 0.836× → 0.819× (CX),
0.830× → 0.826× (CZ). QCC alone on the chip: CX QV-16 783 / 2781 → 735 /
2666 (6% fewer CXs), QV-8 515 → 511; CZ QV-16 4044 → 4036, Heisenberg-16
877 → 868; 0.784× → 0.781× of Qiskit's gates with CX. All-to-all CZ
Heisenberg 877 → 868 and 1796 → 1738. `small.py`: chip CX 3386 → 3382,
all-to-all CZ 4121 → 4111, chip CZ 5396 → 5382. `heldout.py` (CX and CZ,
both families): unchanged. Every output state- or unitary-checked;
`check.py` passes. Time against 0.4.24's wheel (two workers interleaved,
one warm-up, medians of 5): chip 1.29× CX (3.95 → 4.62 s summed), 1.30× CZ
(8.20 → 9.67 s), about 2× on the rows where the second compilation runs
(QFT, Quantum Volume, Heisenberg); plugin 1.39× CX (0.65 → 1.00 s), 1.67×
CZ (2.65 → 5.06 s); all-to-all CX 1.02× (same outputs), CZ 1.16×. Core
141 tests, Python 219, the WebAssembly build.

**Learned.** Consolidation as a candidate gave 16 rows on its own and was
dropped as a separate pipeline run (see experiments.md). An ungated second
compilation found a few more gates (chip CZ QAOA-16 703 → 695, held-out CZ
Hamiltonians 9937 → 9927 CZs) for 1.8× on the chip; aligning only the
chip's winning routing lost QV-16's 48 CXs, which come from syntheses
before routing. All-to-all with CX nothing changed anywhere. 0.4.24 never
reached PyPI (sigstore 500); this release carries it.

**Next.** The orientation chosen per block inside one compilation (the
time, and the rows the gate skips); gate order as a CZ candidate;
consolidation measured on top of this.

## 2026-12-11 — Results for CX optimized again while that is cheaper (0.4.24)

**What.** `core/src/passes.rs`: `settled` runs a final result through the
pipeline again while that makes it strictly cheaper (two-qubit gates
first), at most `MAX_SETTLING` = 4 times; `settles` limits it to CX, where
`until_fixed_point` runs no rounds. `compile` (on the same pairs, the
Qiskit plugin's entry) settles its result with `on_the_same_pairs`, and
`core/src/device.rs` settles the chip's cheapest candidate with
`on_physical_qubits` (only the winner, not every candidate). All-to-all
results (`compile_relabelling`) are not settled. Tests:
`settling_keeps_the_unitary_and_the_pairs_and_only_takes_cheaper_runs`
(40 random 4-qubit circuits with CX: unitary, pairs, never costlier than
one run, some strictly cheaper; fails with settling removed),
`settling_stops_at_the_first_run_that_is_not_cheaper` (the loop's stop
and its limit), and `repeated_rounds_…` now states that CX results are
the first run's settled and CZ results the rounds' alone.

**Why.** The plugin's table had one row where Qiskit + QCC left more gates
than Qiskit alone: 16-qubit Quantum Volume with CX, 3203 against 3182.
Running QCC's optimization once more on the plugin's output gave 3164,
and on QCC's own chip outputs it removed 1–6 gates on 8 of 16 CX rows: the
pipeline's last passes (shifting single-qubit gates through CXs, carrying,
Pauli and rotation pairs) leave runs and blocks that the passes before
them never saw. The 2026-11-03 run had dropped CX rounds after measuring
them all-to-all only (1–4 gates). This was a measured weakness checkable
end to end today, and never worse by construction; the Next list's top
item (the windows' time) had no exact lever left (see Learned).

**Measured** (4-vCPU Xeon VM, Qiskit 2.6.0). `plugin.py` in full: CX 8 of
16 rows cheaper, 10876 → 10810 gates and 5065 → 5064 CXs (QV-16 3203 →
3164, QV-8 560 → 554, Heisenberg 297 → 293 and 625 → 613, adder-16 398 →
397, Clifford+T-16 1200 → 1198, Hamiltonian 425 → 424 CXs at 8 and 1982 →
1980 gates at 16); geometric mean of all gates over Qiskit 0.839× →
0.836×. `device.py` in full: CX 8 of 16 rows cheaper, 10021 → 10001 gates
(QAOA-8 233 → 231, Heisenberg 267 → 263 and 559 → 555, adder-16 348 →
347, Clifford+T 457 → 456 and 1242 → 1241, Hamiltonian 430 → 429 and
1959 → 1953), all gates 0.786× → 0.784× of Qiskit. `heldout.py` with CX:
Hamiltonians 10036 / 20313 → 10031 / 20284, Clifford+T 4356 / 8873 →
4356 / 8859 (19 of 34 cheaper). `small.py` circuits on the chip with CX:
1068 / 3401 → 1067 / 3386 (6 of 30 cheaper). None costlier anywhere;
every output state-checked; CZ and all-to-all outputs byte for byte the
same (hashes of the paired run). Time, old 0.4.23 wheel against the new
one, two workers interleaved, one warm-up then medians of 5 (3 for the
held-out): chip CX 1.085× and 1.180× in two runs an hour apart (same CX
code; summed 3.67 → 3.84 s and 3.77 → 4.24 s; Heisenberg-8 6.0 → 8.5 ms,
GHZ 0.5 → 0.7 ms), plugin CX 1.253× and 1.266× (0.45 → 0.63 s summed),
held-out CX 1.034× (18.9 → 19.3 s), small chip CX 1.065×; chip CZ 0.991×,
plugin CZ 1.015× after `settles`. `check.py` passes; core 138 tests,
Python 219, the WebAssembly build.

**Learned.** Settling CZ too found 4 gates on the chip rows (Hamiltonian-8
730 → 726) and 5 of 34 held-out compilations, for 1.12× the chip CZ time:
dropped. All-to-all settling: 19 gates over 48 compilations for about 1.3×
the time: dropped. Resynthesizing only blocks that save CXs, as Qiskit's
`ConsolidateBlocks` does, lost badly as a replacement (all-to-all QV-32
9034 → 11638 gates), though Qiskit's consolidation followed by QCC reaches
3032 gates on the plugin's QV-16. A 4.5% drop on chip CZ QFT-16 (1421 →
1357) seen through Qiskit's pass manager came from another gate order,
not another round. On the windows (Next 1 before this run): 3034 logged
windows showed no rotations-per-CX threshold and no early stop on the
first trials that loses no window win while saving more than 5–9% of the
networks' time.

**Next.** Block consolidation as a candidate (the 3032), gate order as a
candidate on CZ, then the windows' time.

## 2026-12-09 — The windows' networks synthesized faster, with the same outputs (0.4.23)

**What.** `core/src/pauli_network.rs`, exact speed-ups of `synthesize_on`,
which the windowed candidates of 0.4.22 call 12 times per window:

- The Clifford left at the end, synthesized on the chip (`clifford_on`),
  prices each (row, qubit) pair by counts only: `pair_from` and `gather`
  write to a `Sink`, either the gate list or `Counts` (CXs, gates), and the
  winner's gates are made once, by the same steps, after the pricing. The
  local Cliffords (`to_z`, `to_x`) are a `Locals` of up to two gates in
  place instead of a `Vec`, and `steiner_tree` returns a `Tree` of byte
  arrays instead of two `Vec`s (and used three more inside).
- A tighter exact lower bound per image (`gathering_bound`): gathering an
  image onto `t` costs at least one CX on each tree qubit but the root, and
  the tree holds the image's qubits and a path to the farthest of them, so
  at least max(its qubits beyond `t`, that distance). The rows are still
  priced in the order of the lower of the two images' bounds and stop as
  before; within a row, `pair_within` skips an image whose bound is above
  the best so far, or the second image if its bound is above the first's
  CXs, since neither could then be chosen.
- The rotations' commuting layers (`layers`) are worked out again only
  when a rotation leaves the window: a Clifford conjugating two Paulis
  never changes whether they commute, so the gates emitted in between
  leave them as they were (a `debug_assert` checks it every step).
- The unbounded tail (the tests' reference) now prices from the gate lists
  as before, so `the_bounded_tail_chooses_as_pricing_every_row` compares
  the counting and both bounds against the old way. New test:
  `pricing_by_counts_and_bounds_agrees_with_the_gates` (counts equal the
  gate lists' on every row, qubit and image of random Cliffords on four
  chips; the bound never above the CXs, tighter than counting qubits on
  more than 5% of them, and met on some). Mutations caught: the bound
  plus one, a `Counts` that skips √X gates, the second image's limit one
  lower (the bounded-tail test), layers not recomputed after a removal
  (four equivalence tests).

**Why.** Next item 1: 0.4.22's windows made the chip rows 1.95× (CX) and
1.63× (CZ) as slow. A profile of one compilation (a throwaway
`core/examples/` driver on the dumped core input, timers in `windowed`)
put 97% of the windowed candidates' CPU time in the windows' networks and
3% in their routings; of the networks, the final Clifford on the chip was
53% on Clifford+T-16 (pricing pairs at about 55 000 instructions each,
most of it allocations for gate lists it threw away) and the rotations'
greedy most of the rest. Exact changes were chosen because each cheaper
search tried in the 0.4.22 run (fewer routings, trials or layouts) lost a
benchmark row, and these can be checked byte for byte.

**Measured** (4-vCPU Xeon VM; old 0.4.22 wheel against the new wheel, two
worker processes, interleaved, one warm-up then medians of 5; outputs
hashed). All 100 compilations byte for byte the same: the 32 chip rows of
`device.py` and the 68 held-out ones (44 Hamiltonians, 24 Clifford+T),
CX and CZ. Time, geometric means: chip rows 0.938× (CX, 3.91 → 3.48 s
summed) and 0.956× (CZ, 7.84 → 7.34 s); held-out Hamiltonians 0.908×
(12.53 → 10.93 s) and 0.974× (34.28 → 33.19 s); held-out Clifford+T
0.893× (4.29 → 3.66 s) and 0.959× (6.12 → 5.80 s). Largest: held-out
Hamiltonian 16 qubits (seed 1608) with CX 1601 → 1272 ms, Clifford+T-16
(seed 6607) with CX 905 → 711 ms, benchmark Hamiltonian-16 1762 → 1482 ms
(CX) and 4011 → 3634 ms (CZ), Clifford+T-16 681 → 607 ms (CX). Quantum
Volume 16 with CX 524 → 516 ms. Rows that read above 1.04× at 5
repetitions were rerun at 11: all 0.97–0.99× but the CZ Heisenberg-8
chain (1.04×, 22 ms, routed without SWAPs, a path this does not touch).
Instructions on one Clifford+T-16 compilation with CX (callgrind, all
threads): 28.43 G → 23.53 G after the counting, the trees and the layers;
single-core time of the same driver 2.21 → 1.78 s with the bounds too
(QV-16 1.75 → 1.67 s). `device.py` rerun in full: every count the same,
median times 91 → 84 ms (CX), 157 → 152 ms (CZ). `check.py` passes;
core 136 tests, Python 219, the WebAssembly build.

**Learned.** The windows' cost is the network synthesis itself, not the
routings or the candidates' optimization; a branch-and-bound across the
8 windowed candidates (stop one once its partial estimate exceeds the
second-best finished one) would save nothing, since all 8 start at once
on 4 cores and finish within 10% of each other (simulated on the
per-window timeline). The distance-aware bound alone, applied to the
pair's order, cut only 9% of pricings (163 084 → 147 824 on
Clifford+T-16); skipping single images within a row did more. Quantum
Volume's windows are mostly the rotations' greedy (`changes_on`), which
was already tuned by earlier runs.

**Next.** The rotations' greedy for windows (Quantum Volume, 0.67 s for
nothing), a gate on circuits whose windows never win, and the remaining
pricings in the chip tail (memo of a row's pricing while its images and
the qubits its trees read stay the same).

## 2026-12-07 — Windows on a chip: routed or synthesized, window by window (0.4.22)

**What.** `core/src/device.rs`: `windowed_on_chip`, one more group of
candidates in device compilation. The direct candidate (lowered to CX) is
cut into windows of 32, 48, 64 or 96 two-qubit gates (`windows`). From each
of SABRE's initial layouts of the direct candidate, each window in turn is
routed (`routed_window`: the best of 16 `route_ahead` routings, seeds apart,
looking ahead at 20 gates of the next windows) or synthesized as a Pauli
network on the chip from the same placement (`window_network`: the
pipeline's 12 `network_trials` of `synthesize_on`, both endings, cleaned up
and routed as `networks_on_chip` ranks them; the shared part is now
`cleaned_and_routed`), whichever estimate is lower (routing on ties); the
network's final placement is the next window's layout (`windowed`). Of the
8 candidates (4 widths × 2 layouts on the benchmark chip), the 2 with the
lowest summed estimates are optimized beside the routed ones, and the
cheapest of all kept, as before. Tried on any circuit with a non-Clifford
rotation whose direct routings all needed SWAPs. `compile_with` takes a
`Chip` (whole networks on or off, window widths) instead of a bool;
`pauli_network.rs` exposes `non_clifford_rotations`. New tests:
`windowed_circuits_are_never_worse_and_keep_the_circuit` (windows against
routing alone on the 8-qubit test cell, 8 circuits CX and CZ, unitary and
coupling checks; 5 of 8 cheaper; it fails when a network window's final
placement is not carried to the next window) and
`windows_hold_the_circuit_in_order`.

**Why.** Next item 1 since 2026-12-01: the chip network of a whole
Clifford+T circuit lost from 12 qubits up (25 of 27 tuning circuits), as
each rotation's Pauli string, conjugated by every Clifford before it, and
the final Clifford spread over the chip; the benchmark Clifford+T-16 was
733 CNOTs on the chip against 148 all-to-all. A window's rotations are
conjugated only by its own Cliffords and its Clifford is small. It could
be verified end to end today (state checks, never worse by construction),
where the other candidates (small-circuit time, a 3–6 qubit optimizer)
were smaller or needed models we do not have. Related work found in this
run's search: IBM's RL resynthesis of Pauli-network sub-blocks after
routing (arXiv:2503.14448).

**How it was tuned.** A throwaway env var in `compile_with` added
windowed candidates and printed the best old and new optimized two-qubit
counts on 9 random Clifford+T circuits (12, 14, 16 qubits, seeds
9000 + 100n + 1..3; old total 5200). One width with one routing per
routed window won at 12–14 qubits and lost at 16 (w64: 400 422 421 /
603 560 645 / 740 724 767); routed windows alone lost 5–10% to SABRE's
whole routing, the gap 16 tie-breakings mostly closed; networks alone
lost at 16 qubits; Hamiltonians lost to the whole-circuit network at
every width on the grid (but the benchmark Hamiltonian-16 won). No width
was best everywhere, so all four run; optimizing the 2 best estimates
lost only QFT-8 78 → 80 against optimizing all 8. Cheaper searches
(8 routings, 6 trials, 1 layout) each lost a benchmark row. All numbers
are in `experiments.md` (Didn't work, "Windows on a chip").

**Measured** (4-vCPU Xeon VM, complete runs of `device.py`, `heldout.py`
both families and `small.py --target chip`, CX and CZ, old wheel against
new; every output checked). Chip geometric means over Qiskit's level 3:
two-qubit gates 0.865× → 0.845× with CX, 0.850× → 0.827× with CZ; all
gates 0.788× → 0.786×, 0.803× → 0.790×. With CX: Clifford+T 198 / 486 →
175 / 457 (8 q), 733 / 1206 → 693 / 1242 (16 q); adder-16 146 / 395 →
133 / 348; Hamiltonian-16 1035 / 1957 → 1006 / 1959; QAOA 92 / 205 →
86 / 233, 179 / 401 → 178 / 397. With CZ: adder 54 / 230 → 52 / 233,
149 / 612 → 119 / 530; Clifford+T 199 / 825 → 170 / 743, 691 / 2664 →
679 / 2699; QFT-8 80 / 333 → 80 / 319. Held-out Clifford+T: CX 4631 /
8963 → 4356 / 8873 (12 of 12 fewer; 12–16 qubits 3589 → 3444), CZ 4372 /
17340 → 4167 / 16972 (10 of 12 fewer). Held-out Hamiltonians: CX 10068
→ 10036, CZ 9963 → 9937 (one row each). `small.py` on the chip: CX 1126 /
3574 → 1068 / 3401, CZ 1122 / 5429 → 1102 / 5396. No compilation got
more two-qubit gates; five benchmark rows and some held-out ones have
more gates in all (at most +36 on the benchmark, +204 on held-out
Clifford+T-14 with CX: 596 / 1041 → 554 / 1245), as QCC's cost puts
two-qubit gates first. All-to-all and Qiskit + QCC unchanged; `check.py`
passes. Time (paired wheels, interleaved, medians of 5, 100
compilations): chip rows 1.95× CX and 1.63× CZ in geometric mean
(Clifford+T-16 CX 97 → 793 ms, CZ 384 → 1001 ms; Hamiltonian-16 1.36 →
1.90 s, 2.98 → 4.26 s; Quantum Volume 16 CX 151 → 670 ms for nothing;
GHZ and Heisenberg unchanged), held-out Clifford+T 3.18× / 1.81×,
Hamiltonians 1.54× / 1.22×. Outputs where no window won are byte for byte
the same (65 of 100).

**Learned.** Measure what windowing costs on its own first: routed
windows alone lost 5–10% to whole routing, so the networks' wins had to
pay that back; 16 tie-breakings per window recovered most of it. On the
8-qubit test cell the whole-circuit network always wins, so a unit test
of windows must compete with routing alone.

**Next.** The windows' time (share work between widths, fewer layouts,
skip circuits that never gain); windows chosen better (a beam, cuts at
quiet points, splicing into SABRE's routing); the small-circuit network
time.

## 2026-12-05 — Repeated network trials optimized once (0.4.21)

**What.** `core/src/parallel.rs`: `Shared`, results shared between work
items running side by side (an item whose key repeats one already seen
takes that key's result, waiting on a `OnceLock` if another thread is
still computing it), and `map_distinct`, the same for items all known
up front. `core/src/ir.rs`: `identical`, circuits compared instruction for
instruction with parameters bit for bit (`==` on `f64` would merge 0.0 and
−0.0). Used in three places: `through_pauli_network` (`passes.rs`), where
trials that synthesize the same network share one pipeline;
`networks_on_chip` (`device.rs`), where trials giving the same networks
from the same layout share one cleanup and routing; and `compile_with`,
where equal routed jobs share one optimization on the chip. New tests:
`identical_circuits_agree_bit_for_bit`,
`distinct_items_are_computed_once_and_shared_in_order`,
`shared_results_are_computed_once_per_key`, and
`repeated_networks_get_the_candidates_of_a_pipeline_each` (candidates
equal to one pipeline per trial, with repeats present; it fails when the
key ignores the wires and parameters).

**Why.** Next item 2 of 2026-12-03: the network on small circuits costs
2.64× all-to-all with CX. A probe found 86 of the 360 network trials of
`small.py` (all-to-all, CX) repeat an earlier trial's network exactly, and
349 of 1260 chip networks; the pipeline is nine tenths of a trial's time
(1.00 of 1.11 s summed over the 360). Skipping the repeats is exact, so it
could be verified byte for byte today; fewer trials, or a first trial
deciding, would change outputs.

**Variants.** The first version synthesized every trial, then optimized
the distinct ones (`map_distinct` in both loops): byte-identical, small
circuits all-to-all 0.889× (CX) / 0.918× (CZ), but the chip slower: held-out
1.083× with CX (9.8 → 10.8 s) and 1.043× with CZ, chip benchmark rows
1.041× / 1.028×, Hamiltonian-16 with CX 1.17×: the barrier between the
two phases left cores idle behind the slowest syntheses, and the
Hamiltonians' trials seldom repeat. Shipped: `Shared`, no barrier.

**Measured** (4-vCPU Xeon VM; paired wheels, interleaved, medians of 7
all-to-all and 3 on the chip, 268 compilations: every benchmark row
all-to-all and on the chip, `small.py`'s 30 four ways, the 44 held-out
Hamiltonian and 24 held-out Clifford+T compilations; all outputs byte
for byte the same). Small circuits: all-to-all CX 0.907× (geo; 262 → 244
ms summed), CZ 0.939× (500 → 471 ms); chip CX 1.002×, CZ 0.982×.
Benchmark rows: all-to-all 0.957× (CX) and 1.007× (CZ), chip 1.093× and
1.033×, held-out chip 1.004× and 1.009×. The chip CX row ratio is noise
on rows this change does not reach (GHZ-8 0.39 → 0.68 ms); rerun with 15
repetitions Hamiltonian-8 read 1.016× and GHZ-8 1.086×, and Hamiltonian-16
with 9 0.993×. `check.py` passes, all tests pass.

**Learned.** A barrier between two parallel phases costs more than the
work it lets you skip when the work seldom repeats; a memo filled during
one phase skips the same work without one. Sub-millisecond rows swing
±30–70% with 3 repetitions on this VM.

**Next.** The network's remaining cost on small circuits (fewer trials
when tiny, or a cheaper pipeline for networks); windows for larger
Clifford+T on the chip; a stronger optimizer for 3–6 qubits.

## 2026-12-03 — The Pauli network for the smallest circuits (0.4.20)

**What.** `core/src/pauli_network.rs`: `promising` now also accepts any
circuit acting on up to 6 qubits (`SMALL`) with a non-Clifford rotation,
whatever its CXs per rotation; the old rule is `dense_in_cx`. The network
is still one more candidate, kept only when it needs no more two-qubit
gates and no more gates in all. `core/src/device.rs`: when the logical
network was tried only because the circuit is small, its routings are one
more routed candidate and seed a second group of the chip's own networks,
ranked apart from the first, which starts from the direct candidate's
routings exactly as before. New `benchmarks/compilation/small.py`: 30
held-out circuits of 3–6 qubits, QCC against Qiskit's level 3, all-to-all
or on the chip, every output checked. New test
`small_circuits_get_networks_whatever_their_cxs_per_rotation` (fails with
`SMALL = 0`).

**Why.** Next item 2 of 2026-12-01: lifting `promising` had already shown
6-qubit Clifford+T gains (52 → 49, 56 → 50 all-to-all). It was a measured
weakness, exact and never worse by the existing keep rule, so verifiable
end to end today; the benchmark had no rows under 8 qubits, so small
circuits, common in practice, had never been measured.

**How the limit was chosen.** A tuning grid of 131 circuits of 3–10
qubits (benchmark families, random Clifford+T at depths 20/40/80, random
Hamiltonians, seeds 7001–7003), with the network tried on all: all-to-all
with CX it was kept on 42 of 65 circuits of 3–6 qubits (2203 → 1920 CXs)
and on 2 of 66 of 7–10 (5578 → 5573). The first chip version mixed the new
routings into the chip networks' layouts and made two chip CZ rows worse
(55 / 252 → 55 / 268); seeding the chip networks from the direct routings
alone was never worse but kept less than half the chip gain (3 qubits, CX:
187 → 175 against 167); two groups ranked apart kept it all, none worse.

**Measured** (4-vCPU Xeon VM, complete runs, every output checked).
`small.py` totals, two-qubit / all gates, 0.4.19 → 0.4.20 (Qiskit):
all-to-all CX 884 / 3176 → 834 / 2983 (1121 / 4397), CZ 874 / 4311 →
830 / 4121 (1121 / 5783); chip CX 1139 / 3596 → 1126 / 3574 (2031 /
6174), CZ 1132 / 5474 → 1122 / 5429 (2067 / 9456). All-to-all 11 (CX) and
9 (CZ) of 30 cheaper, none costlier: Heisenberg-3 24 / 79 → 10 / 43,
QAOA-4 24 / 76 → 18 / 68, a 4-qubit Clifford+T 36 / 130 → 21 / 86. Chip 4
(CX) and 3 (CZ) cheaper; one CX row 36 / 116 → 34 / 122 (two-qubit gates
first). `heldout.py --family clifford_t`: CX 4645 / 8990 → 4631 / 8963,
CZ 4378 / 17345 → 4372 / 17340 (only the 6-qubit pair changed: 89 → 79,
77 → 73 CNOTs). The 44 held-out Hamiltonian compilations and all 80
benchmark compilations (all-to-all and chip, CX and CZ) byte for byte the
same; `check.py` passes. Time, paired (wheels, interleaved, medians of 9,
5 on the chip): benchmark rows 1.03× all-to-all and 1.00× chip (noise);
the 120 small compilations 1.67× in geometric mean: all-to-all CX 2.64×
(102 → 240 ms summed; QAOA-6 1.4 → 9.1 ms), CZ 1.46×, chip CX 1.53×, chip
CZ 1.31×.

**Learned.** On 3 qubits the direct pipeline leaves a lot (the
Heisenberg chain needs 10 CXs, not 24), which suggests a stronger
synthesis for the smallest circuits. Mixing new layouts into a ranked
group can lose a row once optimized; rank new groups apart (as on
2026-11-27).

**Next.** Windows of layers as chip networks for larger Clifford+T; the
small circuits' time (fewer trials when tiny); a stronger optimizer for
3–6 qubit circuits, measured on `small.py`.

## 2026-12-01 — The chip network for small Clifford+T circuits (0.4.19)

**What.** `core/src/pauli_network.rs`, `core/src/device.rs`,
`core/src/passes.rs`: on a chip, the Pauli network synthesized on the
chip's pairs (`networks_on_chip`) is now also tried on any circuit of up to
10 logical qubits with a non-Clifford rotation that every routing needed
SWAPs for (`promising_on_chip`), not only on circuits with three or more
CXs per rotation (`promising`, unchanged off a device). It is one more
candidate, optimized beside the routed ones and kept only if cheapest.
`lowered_to_cx` splits the lowering out of `lowered_for_network`.
`benchmarks/compilation/heldout.py --family clifford_t` adds 12 held-out
random Clifford+T circuits (6–16 qubits, seeds 5000 + 100n + 7 and + 8).

**Why.** The chip's Clifford+T rows were its largest overhead: 73 CNOTs
all-to-all became 236 routed at 8 qubits, 148 became 733 at 16. The
network was kept off them because off a device it loses there (about one
CX per T gate; 16 qubits 255 against 155 CNOTs, 2026-10-30), but that rule
was set before the network could be synthesized on the chip (0.4.15): the
network needs no routing, and routing is most of the cost on the chip. A
throwaway switch lifting the rule measured it at once (Clifford+T-8 236 →
198), and it is exact and never worse by construction, so it could be
verified end to end today.

**How the limit was chosen.** A tuning grid of 54 random Clifford+T
circuits (6–16 qubits, depths 20, 40 and 80, three seeds each, not the
held-out seeds) on the benchmark chip with CX, best routed candidate
against best network candidate: the network won on all 18 of 6 and 8
qubits (10–40% fewer CNOTs), on 7 of 9 of 10 qubits, and on 2 of 27 from
12 up, at every depth (16 qubits at depth 80: 2193–2483 against 1376–1600
routed). The win depends on the qubits, not the depth: the whole circuit's
Pauli strings and its final Clifford spread over more of the chip. The
SWAP condition came from the 8-qubit Heisenberg chain, which lays out on a
path without SWAPs: without the condition it took 40 ms instead of 6 for
the same circuit.

**Measured** (4-vCPU Xeon VM; `device.py` and `heldout.py` complete runs,
every output checked). On the chip with CX: Clifford+T-8 236 / 506 →
198 / 486 (Qiskit 249 / 546), adder-8 57 / 148 → 55 / 153; with CZ:
Clifford+T-8 227 / 826 → 199 / 825 (Qiskit 251 / 949). Geometric means
over Qiskit's level 3, two-qubit gates: 0.877× → 0.865× with CX, 0.857×
→ 0.850× with CZ; all gates 0.788× and 0.803× as before. No other row
changed. Held-out Clifford+T: CX 4929 / 9190 → 4645 / 8990, CZ 4612 /
17991 → 4378 / 17345; at 6–10 qubits 1340 → 1056 CNOTs (−21%) and 1278
→ 1044 CZs (−18%); 11 of 12 fewer two-qubit gates, none more; one (10
qubits, CX, seed 6007) 306 / 597 → 292 / 672, more gates in all, as QCC's
cost ordering puts two-qubit gates first. 12–16 qubits unchanged. The 44
held-out Hamiltonian compilations (CX and CZ) are byte for byte the same.
All-to-all (`check.py`) unchanged. Time, paired against 0.4.18 (wheels,
interleaved, medians of 7 on the benchmark rows, 3 held-out):
Clifford+T-8 32 → 83 ms with CX and 97 → 215 ms with CZ; QFT-8, QAOA-8
and the adder-8 (CZ), which gain nothing, 1.9–3.4× (6–36 → 19–99 ms);
held-out Clifford+T 1.62× (CX) and 1.42× (CZ) in geometric mean, all of
it at 6–10 qubits; rows of 12 qubits and up, Heisenberg, GHZ and the
Hamiltonians as before. Chip median time in `device.py` 24 → 33 ms with
CX, 65 → 109 ms with CZ (single runs; Qiskit's own median 30 → 20 and
22 → 30 ms between the two runs).

**Learned.** Lifting `promising` everywhere also helped the 6-qubit
held-out circuits through the logical (all-to-all) network: 79 and 73
CNOTs on the chip against 89 and 77 shipped, and all-to-all 52 → 49 and
56 → 50; 8 qubits and up all-to-all unchanged. A test now checks that
small Clifford+T circuits on a heavy-hex cell stay equivalent, never get
worse, and mostly get cheaper; it fails with the old rule.

**Next.** Windows of a few layers synthesized as networks on the chip, for
Clifford+T of 12 qubits and more; the logical network for the smallest
circuits; the small rows' time (fewer trials, or a first trial deciding).

## 2026-11-29 — The chip network in half the time, with the same outputs (0.4.18)

**What.** `core/src/pauli_network.rs`:
- `TreeCosts`: one table of spanning-tree costs (`tree_cost`) for every
  trial of a compilation on a chip of up to 20 qubits, indexed by the
  support itself, in 2 KB chunks made when a trial first needs them
  (`OnceLock`); an entry is 0 until worked out, and trials on other
  threads that work out the same entry store the same number. Each trial
  kept its own hash map before; larger chips still do. `networks_on_chip`
  (`core/src/device.rs`) makes the table and passes it to every
  `synthesize_on`.
- The scoring loop on a chip (`changes_on`) reads the nine candidates'
  occupancies of the gate's two qubits side by side
  (`occupancies_after`), and the table or the map is picked once per pair
  rather than per support.
- The chip's Clifford tail (`clifford_on`) prices its rows in the order
  of a lower bound on their CXs: gathering an image onto `t` takes a CX
  on every other qubit of its tree, so at least the number of qubits
  besides `t` that the cheaper image acts on. Once the bound exceeds the
  best so far, no row left can win. The best is the first with the fewest
  CXs and then gates in the old order (t, then the row), so the choice is
  the same as pricing every row.

Tests: the shared table equals `tree_cost` on 2000 random supports of the
19-qubit heavy-hex chip (worked out, then read back), and there is none
above 20 qubits; `synthesize_on` gives the same networks with the shared
table as without it on the small chips and the heavy-hex chip; the
bounded tail chooses exactly as pricing every row in the old loop order
(Pauli exponentials and Clifford circuits, 4 chips, 96 cases).
Mutations caught: a bound 2 too high; the tie-break dropped (it changes
the benchmark Hamiltonian-16 to 1034 CNOTs, another network); a wrong
stored cost.

**Why.** Next item 1 since 2026-11-27: 0.4.17 made the chip Hamiltonians
1.5–1.8× slower (Hamiltonian-16 with CX 2.3 s against Qiskit's 0.1 s), the
weakness the benchmarks state. A callgrind profile of that compilation
(82.9 G instructions) put 79% in the on-chip synthesis and most of that in
the spanning-tree costs: 9 million trees worked out again, and four hash
lookups for every Pauli and pair scored. Speed-ups with identical outputs
can be checked byte for byte, unlike fewer trials (which cost CNOTs in
0.4.17's measurements). Research this run (Pauli Forest, PHOENIX,
annealing-based mapping) found nothing that beats this measured weakness
today.

**Measured** (4-vCPU Xeon VM).
- Outputs: the 112 benchmark compilations (all-to-all at 8 / 16 / 32 and
  on the chip at 8 / 16, CX and CZ) and the 44 held-out ones, compared by
  hash of QASM and permutation between the 0.4.17 wheel and this one: 0
  differ. `device.py` rerun in full: no count in `device.csv` changed;
  `check.py` passes.
- Instructions (callgrind, Hamiltonian-16 with CX): 82.9 → 51.5 G; the
  on-chip synthesis 65.4 → 34.0 G, the tail 9.8 → 3.4 G (146 458 row
  pricings → 60 394).
- Time, paired workers (old wheel against new wheel, alternating, medians
  of 9; held-out medians of 3): chip Hamiltonian-8 / -16 with CX 286 →
  184 ms and 2.50 → 1.16 s, with CZ 622 → 577 ms and 4.42 → 2.93 s;
  `heldout.py` set 14.9 → 8.6 s with CX (0.58× in geometric mean), 35.1 →
  28.4 s with CZ (0.82×); all chip rows 0.89× with CX and 0.98× with CZ in
  geometric mean. The chip Heisenberg chain read 1.04–1.06× (6.0 → 6.4 ms
  at 8 qubits); all-to-all, which this does not touch, 0.995× and 0.979×,
  single rows moving by up to a tenth either way (noise at a few ms).
- `device.py` medians in its run: QCC 24 ms with CX (Qiskit 30), 65 ms
  with CZ (Qiskit 22).
- Core 127 tests (fmt and clippy clean on Rust 1.100.1; the new tests
  also in a debug build), Python 219 passed, wasm builds.

**Variants dropped** (details in experiments.md). The whole table made for
every compilation: 43.0 G instructions and 0.99 s on Hamiltonian-16, but
the chip Heisenberg chain 1.4× slower (6.6 → 9.3 ms) from writing 1 MB
each time. Skipping rows by the bound in the old order: 65 679 skipped,
against 86 064 in bound order with the early stop.

**Learned.** A test that a fast path chooses as the slow one did must run
the slow one in its original order: with both in the new order, dropping
the tie-break passed every test while changing a benchmark output. A
per-compilation fixed cost shows on the small rows, not on the target.

**Next.** See experiments.md: what is left of the chip network time (the
scoring loop; a table kept across compilations of the same chip); a better
placement search; the tail's row order; CZ rounds.

## 2026-11-27 — Placements chosen for the chip network's rotations (0.4.17)

**What.** `core/src/pauli_network.rs` gains `placement`: a layout of a
circuit's logical qubits on the chip, chosen for its Pauli rotations. It
lowers the sum, over the rotations (as `extract` reads them), of each
one's spanning-tree cost once placed (`tree_cost`, what `synthesize_on`
scores), by first-improvement exchanges of two physical qubits (an
unused one too) until none lowers it. It starts from a given layout, or
from a greedy growth (`greedy_placement`): the logical qubit in most
rotations on the most central physical qubit, then, among the free
qubits next to placed ones, the unplaced qubit sharing most rotations
with that qubit's placed neighbours, the placement of Vuorenkoski and
Meijer-van de Griend ("Shortest Path in Pauli Forest — An Algorithm for
Decomposing Pauli Exponentials to Quantum Circuits", arXiv:2605.03545).
`networks_on_chip` (`core/src/device.rs`) now runs its trials from
SABRE's layouts as before, plus each of them improved and the greedy
one; it keeps the best trial of each ending from SABRE's layouts and
from the new ones apart, and all of them are optimized beside the other
candidates, so the candidates of 0.4.16 are all still there and no
result can be costlier.

Tests: placements are injective layouts of the right length on a line, a
2 × 3 grid and a 7-qubit tree, never costlier than their start and
cheaper on most (not vacuous); a shuffled chain of ZZ rotations on a
line is placed along the chain, every rotation's tree costing 2, from
the greedy start and from the identity. Mutation caught: refusing every
exchange fails both.

**Why.** Next item 1 since 2026-11-23: the chip network's trials only
started from layouts SABRE found for the circuit as written, CX ladders
and all, and the layout was known to matter (first layout only 6562
against 6004 held-out CNOTs). The Pauli Forest paper (read this run)
chooses placement together with architecture-aware Pauli-exponential
synthesis; a placement scored with the synthesis's own tree costs could
be checked end to end today on the held-out set.

**Measured** (4-vCPU Xeon VM; `device.py` full run, all outputs
verified; `check.py` passes; held-out script in the run's scratch space).
- Chip with CX: Hamiltonian 187 / 443 → 186 / 430 (8 qubits), 1063 /
  1894 → 1035 / 1957 (16); with CZ 181 / 730 unchanged, 1030 / 3952 →
  1010 / 3833. Every other row of `device.csv` identical. Geometric means
  over Qiskit level 3: CX 0.879× → 0.877× two-qubit, 0.788× all gates;
  CZ 0.858× → 0.857×, 0.805× → 0.803×.
- Held out (random Hamiltonians built as `circuits.hamiltonian`, seeds
  100n + 7 and 100n + 8, n = 6–16, on the chip): CX 10463 / 21300 →
  10068 / 20220 (−3.8% CNOTs), CZ 10214 / 39643 → 9963 / 38571 (−2.5%);
  none more two-qubit gates; 3 CX rows more gates in all, at most 46
  (n = 15 seed 1507, 876 / 1580 → 825 / 1626). All 44 held-out outputs
  verified by state.
- All-to-all and inside Qiskit unchanged (the plugin does not route).
- Time, paired workers (0.4.16 wheel against this wheel, medians of
  five, alternating order): Hamiltonian-8 189 → 279 ms with CX, 504 →
  577 ms with CZ; -16 1.31 → 2.30 s and 2.89 → 4.31 s (Qiskit about
  0.1 s); other rows 0.88–1.08× (noise on unchanged paths); geometric
  means over the 16 chip rows 1.04× CX, 1.03× CZ.
- Core 125 tests (fmt and clippy clean on Rust 1.100), Python 219
  passed; wasm builds.

**Variants dropped** (details in experiments.md). New placements in place
of SABRE's layouts (greedy alone 10936; greedy and improved 10265, worse
at 8 and 16 qubits); fewer trials on the new layouts (every 2nd 10142,
every 3rd 10197); one best of all layouts per ending (a held-out CZ row
258 → 259 CZs).

**Learned.** SABRE's layouts and the rotation placements find different
good networks; neither alone is best, as with the trial portfolios of
2026-11-07. A pool ranked by an estimate can lose a row when it grows:
rank the new group apart.

**Next.** See experiments.md: chip network time (now the main cost);
a better placement objective or search; the tail's row order.

## 2026-11-25 — The chip network's final Clifford, synthesized on the chip (0.4.16)

**What.** `core/src/pauli_network.rs` gains `State::clifford_on`: on a
device, the Clifford a network leaves at the end is synthesized with
every CX on a coupled pair. Row by row of its tableau, the row's two
images are gathered onto one free qubit `t` (`pair_on`, `pair_from`):
the first along a Steiner tree of the free qubits rooted at `t`
(`steiner_tree`: the shortest path to the closest terminal, again and
again, the Takahashi–Matsuyama heuristic; `gather` clears a letter whose
parent has one with one CX, moves one into an empty parent with two),
made X (or Z); the second, which then anticommutes with it on `t`, along
a tree of the free qubits without `t` onto the neighbour of `t` needing
fewest CXs, cleared by one CX that keeps `t`'s letter. Both orders (X
image first, Z image first) are priced and the cheaper kept. Of every row
and every free `t` that is not a cut vertex of the free qubits (so the
rows left stay on one connected piece of the chip), the one needing
fewest CXs, then fewest gates, goes first; signs are fixed at the end as
before (`fix_signs`, shared with `clifford`). This follows the
architecture-aware synthesis of Clifford tableaus of Winderl et al.
("Architecture-Aware Synthesis of Stabilizer Circuits from Clifford
Tableaus", arXiv:2309.08972). `synthesize_on` now returns both endings
of a trial (the Clifford on the chip, and as before synthesized off the
device), sharing all the rotations before; `networks_on_chip`
(`core/src/device.rs`) cleans and routes both, and passes the best trial
of each ending to the physical pipeline beside the other candidates, so
the candidates of 0.4.15 are all still there and no result can be
costlier.

Tests: the chip-network test checks both endings on a line, a 2 × 3 grid
and a 7-qubit tree whose inner qubits are all cut vertices, with Clifford
circuits on any pairs among the Pauli exponentials, every CX of the
on-chip ending on a coupled pair and every output equivalent; random
Clifford circuits alone on the same chips, all CXs coupled, equivalent,
and fewer CXs than the off-device Clifford routed on more than 30 of 60;
Steiner trees through allowed qubits only, parents before children, and
None when cut off; `connected`. Mutations caught: dropping the cut-vertex
rule; dropping the second CX of a move into an empty parent.

**Why.** Next item 1, measured first: with the final Clifford dropped
altogether (a throwaway switch, not equivalent), 22 random Hamiltonians
of 6–16 qubits on the chip needed 9601 CNOTs instead of 10874 (−11.7%),
Hamiltonian-16 1008 instead of 1078: the routed Clifford tail was about a
tenth of the chip network's cost, more than any other single item on the
Next list could show with a measurement today. Architecture-aware
Clifford synthesis is published and exact, and could be verified end to
end in a run.

**Measured** (4-vCPU Xeon VM; `device.py` full run, all outputs
verified; `check.py` passes; held-out script in the run's scratch space).
- Chip with CX: Hamiltonian 189 / 465 → 187 / 443 (8 qubits), 1078 /
  1903 → 1063 / 1894 (16); with CZ 184 / 742 → 181 / 730 and 1095 / 4198
  → 1030 / 3952. Every other row of `device.csv` identical. Geometric
  means over Qiskit level 3: CX 0.880× → 0.879× two-qubit, 0.790× →
  0.788× all gates; CZ 0.862× → 0.858×, 0.809× → 0.805×.
- Held out (random Hamiltonians built as `circuits.hamiltonian`, seeds
  100n + 7 and 100n + 8, n = 6–16, on the chip): CX 10874 / 21675 →
  10463 / 21300 (−3.8% CNOTs), CZ 10589 / 40489 → 10214 / 39643 (−3.5%);
  none more two-qubit gates (21 of 22 fewer with CX, 19 with CZ); 5 and 5
  with more gates in all, at most 56 (n = 14 seed 1408 with CX, 706 / 1373
  → 677 / 1429). All 48 outputs (with the two benchmark Hamiltonians)
  verified by state.
- All-to-all and inside Qiskit unchanged (the plugin does not route;
  `check.py` passes).
- Time, paired workers (0.4.15 wheel from PyPI against this wheel,
  medians of five): Hamiltonian-8 170 → 235 ms with CX, 476 → 640 ms with
  CZ; -16 1.45 → 1.67 s and 3.60 → 3.96 s (Qiskit about 0.1 s); other
  rows 0.84–1.14× (noise on unchanged paths), geometric means 1.07× CX,
  1.03× CZ.
- Core 123 tests (fmt and clippy clean on Rust 1.100), Python 219
  passed; wasm builds.

**Variants dropped** (details in experiments.md). The chip Clifford
alone, X image first (held-out 10488, but Hamiltonian-8 189 → 191); both
endings ranked together with one optimized (10488 again: the chip ending
wins the ranking nearly always, not the optimized result); the Steiner
search weighted by what `gather` pays (1 per terminal, 2 per other qubit:
identical counts, 1.2× slower).

**Learned.** Dropping a stage to measure its bound took one run and
picked the item; the gap left to it (10463 against 9601) says the tail's
greedy order is now the limit, not the trees. `debug_assert!` does not
run under `cargo test --release`: run new tableau code's tests once in
debug.

**Next.** See experiments.md: a layout chosen for the network itself; the
tail's row order with a lookahead; chip network time.

## 2026-11-23 — Pauli networks synthesized on the chip's pairs (0.4.15)

**What.** `core/src/pauli_network.rs` gains `synthesize_on`: the same
greedy network synthesis on the physical qubits of a coupling graph. Every
CX that sets up a rotation is on a coupled pair; candidates are every
coupled pair a first-layer rotation touches (also with a qubit outside its
support, so a CX can grow a rotation towards its other qubits); a Pauli
costs `tree_cost`, one more than the minimum spanning tree of its support
under the chip's distances (its weight when connected), instead of its
weight, with each Pauli's four possible costs per pair kept in a map by
support; the Clifford left counts 0.2 (`DEVICE_TABLEAU_WEIGHT`, 0.1
off a chip); after 32 gates without a rotation (`DEVICE_PATIENCE`, 4 per
qubit off a chip) the first rotation is reduced by force, its two
closest qubits by a CX if coupled, else one letter moved a step along a
shortest path (two CXs). The final Clifford is synthesized as before and
routed. `core/src/device.rs`: `networks_on_chip` runs the 12 usual network
trials from every distinct initial layout of the routed candidates (48 on
the benchmark Hamiltonians), cleans each (rotation merging, phase folding,
commutative cancellation), routes it from the identity layout with SABRE,
and passes the one with fewest CXs plus SWAP cost to the physical
pipeline beside the other routed candidates; the cheapest is kept as
before. `compile_with(.., on_chip)` lets the tests compare with and
without. `pauli_exponentials` moved to `testing.rs` for the three test
modules.

Tests: `tree_cost` on a line and a grid; 24 networks on a line and a
2 × 3 grid keep their unitary (up to the relabelling) with every CX before
the last rotation on a coupled pair (a mutation allowing all pairs is
caught); on an 8-qubit heavy-hex cell with tails, 8 Pauli-exponential
circuits (CX and CZ) are never costlier with the new candidate, at least 4
cheaper, all on coupled pairs and equivalent up to the layouts (a mutation
in the final-layout composition is caught).

**Why.** The largest measured weakness: the chip's Hamiltonians needed 3–4×
their all-to-all CNOTs (16 qubits: 313 all-to-all, 1321 on the chip),
because the network was synthesized as if all qubits were coupled and
routed after, so the direct compilation won there. Architecture-aware
synthesis of Pauli rotations is published (Paulihedral, Li et al., ASPLOS
2022, arXiv:2109.03371; Tetris, Jin et al., ISCA 2024, arXiv:2309.01905,
both along trees on the device); doing it inside QCC's existing network
greedy keeps CX sharing between rotations and was verifiable end to end
today, while the Next list's items 1–2 (incremental CZ rounds) are larger.

**Measured** (4-vCPU Xeon VM; `device.py` full run, `check.py`).
- Chip with CX: Hamiltonian 335 / 634 → 189 / 465 (8 qubits), 1321 / 2089
  → 1078 / 1903 (16); with CZ 307 / 1099 → 184 / 742 and 1231 / 4201 →
  1095 / 4198. Every other row of `device.csv` identical. Geometric means
  over Qiskit level 3: CX 0.924× → 0.880× two-qubit, 0.811× → 0.790× all
  gates; CZ 0.897× → 0.862×, 0.829× → 0.809×. All outputs verified.
- Held out (random Hamiltonians as `circuits.hamiltonian`, seeds 100n+7
  and 100n+8, n = 6–16, chip, CX and CZ): all 24 fewer two-qubit gates
  (15–35%); CX 8145 / 13551 → 6004 / 12032, CZ 7471 / 26601 → 5799 /
  22044; one row 14 gates more in all (CX n = 16 seed 7: 1273 / 1943 →
  1015 / 1957). All verified.
- All-to-all and inside Qiskit unchanged (`check.py` passes; the plugin
  does not route).
- Time, paired workers (0.4.14 wheel against this wheel, medians of 5):
  Hamiltonian-16 0.49 → 1.39 s with CX, 2.05 → 3.00 s with CZ; -8 1.20×
  and 1.16×; geometric mean over the chip rows 1.11× CX, 1.02× CZ, the
  rest noise (0.68–1.28× on rows whose code path did not change).
- Core 121 tests (fmt, clippy clean on Rust 1.100), Python 219; wasm builds.

**Variants dropped** (details in experiments.md). Weight scoring with
pairs restricted to coupled ones (3700+ CXs routed against 1412 for the
direct one); spanning-tree scoring without neighbour pairs (1295–1321 at
16 qubits); Clifford weight 0.1 / 0.15 / 0.25 / 0.3 / 0.5 / 1.0; patience
4–16, 38, 48, 76; ranking trials on raw CX counts (the cleanup removes
two thirds); trials from the first one or two layouts only.

**Learned.** The greedy on a chip leaves about 3000 raw CXs for 1100 kept:
rank its trials after a cheap cleanup, or the one optimized is a poor
pick. Statevector checks of held-out Hamiltonians must use the decomposed
(Trotterized) circuit, not the `PauliEvolutionGate`, whose `Statevector` is
the exact exponential (all failed, and slowly, until fixed). Dense
unitaries of 12 qubits in a unit test take minutes; 8 is the limit.

**Next.** See experiments.md: a Clifford tail synthesized on the chip; a
layout chosen for the network itself; the network on a chip for the
logical-pipeline candidates of the plugin; CZ time.

## 2026-11-21 — Rotation pairs around two-qubit gates (0.4.14)

**What.** `core/src/pauli_pairs.rs` gains `insert_rotation_pairs`, run once
on every final result (`with_rotation_pairs` in `passes.rs`, at the end of
`until_fixed_point`, which all-to-all, plugin and each chip candidate go
through):
- Where a whole axis commutes with a two-qubit gate on one qubit (tested
  on the gate's matrix with a rotation by a generic angle: Z on a CX's
  control and on a CZ, X on a CX's target), any rotation D about it gives
  G = D† G D. The wire DP of Pauli pairs now has, at such a gate, the
  identity, the Pauli and rotations at angles taken from the runs in
  reach: the two nearest non-empty runs on each side that the axis
  reaches through gates of the same axis (`WINDOW`), each offering the
  angle that removes its outer rotation in that axis (from its ZYZ angles
  in that basis), shifted also by π and −π/2 (the other outer angles of
  the {rz, sx} form), or its whole angle if it is a rotation about the
  axis alone. Gates with only some Paulis commuting (ECR) keep those.
- Pauli pairs inside the pipeline are unchanged (same code with rotations
  off; the 234 compilations below are byte-identical to 0.4.13 before the
  last pass). Rotations run only on the final result, so every keep rule
  and candidate choice sees exactly what it saw in 0.4.13; the result is
  kept only if no costlier (a guard; it never triggered).
- Speed: between two Z-axis gates, a run priced with Rz(α) on one side
  and Rz(−β) on the other has ZYZ angles (θ, φ + α, λ − β), and where its
  count is `base + [λ + dλ ≠ 0] + [φ + dφ ≠ 0]` (`Basis1q::split_count`,
  new in `one_qubit.rs`) the best choice before is found once for all
  choices after (K instead of K² prices, same ties). Elsewhere such runs
  are priced from their angles (`count_from_angles`) and the rest by
  matrices. Euler angles once per run, flat choice and DP buffers, and
  predecessors that already cost as much as the best total are skipped.
  QV-32 with CZ: 2.86G → 1.00G instructions over 30 calls; QFT-32 with CX
  (runs bordering CX targets, matrix path) 9.4M per call against 2.7M for
  the Pauli pass. Wall time of the pass on the 32-qubit outputs 0.2–0.8
  ms, Quantum Volume 3.2 ms (CZ) and 5.9 ms (CX).
- Tests: a Z rotation through two CX controls and a CZ into the next run
  (13 → 12 gates; a lone Rz between runs, two fewer), an X rotation hidden
  on both sides of two CX targets is found, 600 random circuits (CX, CZ,
  ECR, {rz, rx, ry}) never costlier than Pauli pairs and cheaper on more
  than 50, the separable pricing gives identical outputs to the generic
  one on 400 circuits (a sign mutation there is caught only by this test),
  and `split_count` equals `count_from_angles` on 1000 samples. The
  pipeline test now asserts that a CX compile is the first pipeline plus
  `with_rotation_pairs`, exactly.

**Why.** Next item 8 (Pauli pairs beyond Paulis). The research turned up
nothing measured to beat QCC's weak spots today (see experiments.md,
Considered); the CZ-time and routing items need much larger work. This one
could be verified end to end in a run and, run last, cannot make any
circuit costlier. Qiskit's `Optimize1qGatesSimpleCommutation` moves gates
one commutation at a time into existing runs; this solves each wire
exactly over a candidate set that contains the Pauli solution.

**Measured** (4-vCPU Xeon VM; `run.py`, `device.py`, `plugin.py`, full runs).
- All-to-all: Clifford+T 274 → 271, 484 → 476, 1009 → 988 (pytket 280,
  495, 1039); QAOA 312 → 310, 615 → 612; Hamiltonian 286 → 284, 786 →
  781, 1504 → 1499. Gates 0.866× → 0.863× of Qiskit, two-qubit gates
  unchanged (0.923×). All outputs verified.
- Chip with CX: adder 151 → 148, 402 → 395, QAOA-16 403 → 401,
  Hamiltonian 636 → 634, 2091 → 2089, Clifford+T 507 → 506, 1207 → 1206;
  with CZ: Clifford+T-16 2668 → 2664, Hamiltonian 1103 → 1099, 4203 →
  4201, adder-16 614 → 612, QV-8 690 → 689. Inside Qiskit: adder 160 →
  157, 405 → 398 (CX), Hamiltonian 1286 → 1283, 4421 → 4415 and QV-16
  4266 → 4259 (CZ). Chip gates against Qiskit 0.813× → 0.811× with CX,
  0.829× with CZ (unchanged at three decimals); inside Qiskit 0.842× →
  0.839× with CX, 0.830× with CZ. All outputs verified.
- Over 234 compilations (the benchmark's 112 and 122 held out: sizes 6–24,
  all-to-all and chip, CX and CZ): 67 with fewer gates (32 / 118 gates on
  the benchmark, 35 / 150 held out), none with more gates, no two-qubit
  count changed.
- Time, paired workers (0.4.13 wheel against this wheel, alternating):
  all-to-all 1.03× in geometric mean (medians of 11); chip 1.00× (medians
  of five). A harness check, old against old, read 1.002×.
- `check.py` passes; core 118 tests (clippy clean on Rust 1.100), Python
  219; wasm builds.

**Variants dropped** (details in experiments.md). Rotations inside the
pipeline (12 rows with more two-qubit gates: the adder lost gathering,
181 → 196 CNOTs at 32 qubits); window 1 (4 rows a gate worse) or 4 (one
gate better, more time); the pass twice (4 gates over 234 compilations);
Z only or X only (each loses most of the other's rows); fewer angle
offsets (14–48 rows worse); a sorted cut-off in the DP (slower).

**Learned.** Run a pass with a strict never-worse guarantee after every
decision, not inside, when its gains would move what keep rules compare.
A fast path that only changes prices passes equivalence and never-worse
tests even when wrong; test it against the slow path directly.

**Next.** CZ device time (incremental rounds) and routing quality stay
first (experiments.md Next); for these pairs, letting rotation gains inform the keep rules
without the fall-back (chip CX Hamiltonian-8 got 333 two-qubit gates that
way, against 335).

## 2026-11-19 — Pauli pairs around two-qubit gates (0.4.13)

**What.** New pass `core/src/pauli_pairs.rs` (`insert_pauli_pairs`), run
in `passes.rs`:
- If a Pauli P on one qubit commutes with a two-qubit gate G (checked on
  G's matrix, up to phase: X on a CX's target, Z on its control, Z on
  either qubit of a CZ), then G = P G P. Putting a P on each side merges
  one into each neighbouring run. Along a wire this carries a Pauli from
  run to run across any number of such gates. Pairs on different wires
  are independent, so each wire is solved exactly: a dynamic programme
  over the wire's chain of runs, four states (I, X, Y, Z) at each gate,
  each run priced by `count_1q` of P_after · R · P_before (as it is when
  both are I). A wire changes only if strictly cheaper; only changed runs
  are resynthesized, and a run is created where a wire had none if that
  pays.
- It runs at the end of `tail` in every pipeline whose result is final
  (`Last::Yes`, `Last::Carrying`), so the gathering keep rule and the
  carrying rule compare circuits that have had it. For CX-like devices
  other than CX it runs instead once after `until_fixed_point`'s rounds.
- Masks of commuting Paulis are cached per gate kind; empty slots use a
  precomputed table (speed only, outputs identical).
- Tests: an X carried through two CX targets to a generic run; no Pauli
  crosses a CX control or a measurement; two Xs cancel and a Z crosses a
  CZ; 450 random native circuits (CX, CZ, ECR) keep their unitary, never
  cost more, keep their two-qubit gates, and more than 50 get cheaper.
  Two mutations (the product's order, a wrong commutation mask) are caught.

**Why.** Next item 7 was the adder's gathered CNOTs (37 / 85 / 181
against 40 / 92 / 196 kept), refused because the gathered circuits had 3,
7 and 15 more gates in all. Counting gate names in the refused circuits
showed the excess was exactly their `x` gates: each an X left by an
elided SWAP, alone after a CX it is the target of. Within a few gates
along the wire there is a run that would absorb it for free, but no pass
looked further than one gate (`shift_through_blocks` trades one lone CX
at a time; Qiskit's `Optimize1qGatesSimpleCommutation` likewise moves one
commutation at a time into existing runs). A Python prototype on QCC's
outputs (20 minutes) showed the same Xs everywhere: the 32-qubit Heisenberg
chain had 66. Exact and cheap, it beat the Next list's other items, which
need a decision on a keep rule (carrying) or large work (incremental rounds).

**Measured** (4-vCPU Xeon VM, `run.py`, `device.py`, `plugin.py`, full runs).
- All-to-all with CX: the adder 40 / 105 → 37 / 104, 92 / 245 → 85 / 244,
  196 / 525 → 181 / 524 (gathering now kept); Clifford+T 278 → 274,
  499 → 484 (pytket 495), 1030 → 1009; Heisenberg 273 → 267, 573 → 559,
  1173 → 1143; QAOA 159 → 156, 317 → 312, 634 → 615; Hamiltonian
  790 → 786, 1511 → 1504. Geometric mean against Qiskit 0.932× / 0.874× →
  0.923× / 0.866×.
- Chip with CX 0.816× → 0.813× of Qiskit's gates (Heisenberg-16 571 →
  559, Hamiltonian-16 2099 → 2091); with CZ 0.830× → 0.829× (Clifford+T-16
  2677 → 2668). Inside Qiskit 0.844× → 0.842× with CX, 0.835× → 0.830× with
  CZ (adder-16 613 → 597). No two-qubit count changed off the adder, and
  no row of any table got costlier.
- Held out (other sizes and seeds, 6–24 qubits, all-to-all and chip, CX
  and CZ): 132 compilations, 6 with fewer two-qubit gates (all adders,
  7–8%), 65 with fewer gates, none worse in either.
- Time, paired workers (0.4.12 wheel against this build, alternating,
  medians): 1.04× all-to-all, 1.03× chip CX, 0.98× chip CZ in geometric
  mean; Clifford+T-32 18.5 → 19.4 ms, Hamiltonian-32 131 → 132 ms.
- `check.py` passes; core 113 tests, Python 219; wasm builds.

**Variants dropped.** Inside the CZ rounds (some rows better, e.g. chip
Clifford+T-16 2649 gates, but others reached worse fixed points: chip
Hamiltonian-16 1226 / 4229 against 1231 / 4208, all-to-all QAOA-8 223
against 213). In every pipeline, also before routing: chip CX adder-16
146 / 402 → 151 / 456, Hamiltonian-16 1321 → 1339 CNOTs.

**Learned.** A refused keep-rule trade can hide a missing pass: count
the gate names of the refused circuit. A pass that never makes its input
costlier can still make the CZ rounds end worse; such passes go after
`until_fixed_point`. A prototype that prices unchanged runs differently
from the real pass (here through a 1-qubit compile) overestimates.

**Next.**
1. Incremental CZ rounds (unchanged; CZ Hamiltonian-16 on the chip 2.0 s).
2. Pauli pairs inside the CZ rounds, with both trajectories compared.
3. Carrying beyond the strict rule: remeasure with Pauli pairs.

## 2026-11-17 — One map update per gate in rotation merging (0.4.12)

**What.** `core/src/pauli_network.rs`:
- `apply_all_to_map`: the Clifford map that rotation merging and the Pauli
  network's extraction keep (`C† X_q C`, `C† Z_q C`) is updated once per
  gate instead of once per Clifford the gate is read as. Appending
  g₁, …, gₖ maps each generator P to `C† g₁† ⋯ gₖ† P gₖ ⋯ g₁ C`, so P is
  conjugated by gₖ† first and g₁† last, and its image read once. √X was
  three updates (H S H), X four, Y six, CZ and SWAP three, Z rotations by
  π/2, π and 3π/2 one to three; each is now one.
- `read` returns its steps inline (`Step::Cliffords([Gate; 6], n)` or
  `Step::Rotation`) instead of a `Vec` per instruction.
- Test: `one_update_per_gate_is_the_same_map` (every multi-step gate
  `read` gives and S², S³, on two qubits of three in both orders, on maps
  scrambled by random Cliffords, against one update per Clifford). A
  mutation that drops the inverses fails it; the step order alone cannot
  be caught, as every gate's steps equal their reverse up to phase.

**Why.** Next item 1 was the CZ chip time (16-qubit Hamiltonian 2.44 s
against Qiskit's 0.11–0.15 s). The suggested remedy, running the rounds
of `until_fixed_point` only on the best routed candidates, was measured
first and does not hold (see **Didn't work** in `experiments.md`): the
first pass does not predict which candidate ends cheapest. A callgrind
profile of one candidate's rounds (the routed circuit dumped from the
device path and run through `passes::compile` in a throwaway example)
was spread out: two-qubit synthesis 28%, gathering 11%, M4 products 10%,
rotation merging 8.9%, of which 7.0% was `apply_to_map`, mostly on the
√X and CZ gates the CZ pipelines are full of. That part could be removed
exactly.

**Measured** (4-vCPU Xeon VM).
- Outputs: 220 compilations byte-identical to 0.4.11 (every circuit
  all-to-all and through the Qiskit plugin with CX and CZ; the chip with
  CX and CZ including 27 held-out circuits per gate set; 31 held-out
  circuits on the chip with CZ and 23 on a 4×5 grid with CX, other seeds).
- Callgrind, one CZ candidate of the 16-qubit Hamiltonian on the chip:
  15.30 → 14.74 G instructions (−3.7%); rotation merging 1.37 → 0.81 G.
- Paired timings (two long-lived workers, 0.4.11 wheel and this build,
  alternating, medians of 9 all-to-all and 5 on the chip): all-to-all
  1.00× with CX and 0.974× with CZ in geometric mean; chip 1.001× with CX
  and 0.983× with CZ, the CZ Hamiltonian-16 2.77 → 2.57 s (0.93×). Single
  circuits of a few milliseconds vary by ±15% between runs here.
- `check.py` passes; core 109 tests, Python 219.

**Learned.**
- Pruning routed candidates on their first-pass cost does not work (97
  CZ compilations, 61 with several candidates): no margin up to 7% keeps
  every result, and at 10%, the first that does, only 10% of the rounds
  go (145 of 1518). Pruning in lockstep after every round is no better
  (15% at 10%). The winner of
  the 14-qubit held-out Hamiltonian started 2.1% behind another
  candidate.
- In the rounds neither pipeline can be dropped: the direct one won 368
  rounds (365 strictly), the one through CX 139.
- `cx_count` in gathering is a full KAK per call (5.3% of a CZ
  candidate's instructions); a memo by the unitary's bits would hit 44%
  of calls, at most 2.3%, not worth a cache passed through gathering.

**Next.**
1. The CZ rounds' time is spread over the whole pipeline; what remains
   large is resynthesis (synthesis misses 28%, `dress` and `kak`) and
   gathering's KAKs. Incremental rounds (re-run only the parts of the
   circuit the last round changed) would cut it by much more than any
   one pass, but need a way to bound where a change can reach.
2. Carrying beyond the strict rule (unchanged).
3. Quantum Volume speed all-to-all (QV-32: 96 ms, the core 78 of it).

## 2026-11-15 — Carrying gates between blocks on the same pair (0.4.11)

**What.**
- `core/src/commuting_blocks.rs`: `carry_through`. For each two-qubit gate,
  the next two-qubit gate on its pair is found, with at most three
  blockers (two-qubit gates on one of the pair's qubits and a third)
  and any single-qubit gates on the pair between. The end of the first
  block, from one of its last three two-qubit gates, is carried forward:
  it crosses each single-qubit gate g as g D g† and each blocker only if
  it commutes with D as it stands there (an exact 8×8 check), and is put
  down before the next block as its own gates between the inverse of the
  single-qubit gates it crossed and those gates again (R† D R), for the
  resynthesis to merge. Likewise the start of the second block, carried
  back. A move is made when the two blocks then need fewer CX-like gates
  (one KAK each, only for parts that cross).
- `core/src/passes.rs`: `pipeline` takes `last: Last` (`No`, `Yes`,
  `Carrying`) instead of a bool. With `Carrying`, `finish` carries after
  block resynthesis, resynthesizes again and finishes both circuits,
  keeping the carried one only if it needs no more two-qubit gates and
  no more gates in all. The choice between gathering and not is now made
  on the costs without carrying (`plain_cost`). For CX-like non-CX
  devices, `until_fixed_point` runs its rounds without carrying until
  they stop shrinking, then with carrying (skipped when nothing in the
  result can be carried); for CX the first final pipeline carries.
  Routing's logical pipeline (`Last::No`) never carries.
- Tests: `a_cx_carried_through_a_hadamard_joins_the_next_block`, its mirror
  backwards, `nothing_is_carried_through_a_gate_it_does_not_commute_with`,
  `carrying_keeps_random_circuits_equivalent` (300 random Clifford+T-like
  circuits, unitaries checked) and, end to end,
  `a_cx_is_carried_to_the_next_block_on_its_pair` (3 CXs → 2 with CX; for
  CZ the rounds already found it).

**Why.** Next item 4 of the last run: a block on {a, b}, a gate on {b, c},
a block on {a, b} again, where part of the first block commutes with the
middle gate once moved through the single-qubit gates between
(CX(15,1) H(1) CX(1,7) CX(15,1) is two CXs, not three). Gathering moves
only whole gates, unchanged. A Python prototype applied the move to
QCC's final outputs and recompiled them: all-to-all it saved 2–6 CNOTs on
QAOA, Clifford+T and the Hamiltonian (with more single-qubit gates on
some); on the chip, where every gate stays on its coupled pair, 29 CNOTs
on Clifford+T-16, 10 on the 8-qubit Hamiltonian, 14 on the 16-qubit one
(CX), 23 with CZ. This beat the other Next items as a measured quality gap
that is coupling-safe, exact and testable today; the speed items (CZ
rounds, Quantum Volume) make no circuit smaller. Searched beforehand:
`ThreeQubitSquash` and phase-polynomial resynthesis were dropped on
2026-11-13; ZX-calculus extraction is not coupling-aware.

**Measured** (4-vCPU Xeon VM; `run.py`, `device.py` and `plugin.py`
rerun in full, every output verified).
- All-to-all: Clifford+T 16 150 / 505 → 148 / 499 (pytket 148 / 495),
  32 310 / 1034 → 308 / 1030 (pytket 310 / 1039); geometric mean over
  Qiskit 0.933× / 0.875× → 0.932× / 0.874×. Every other row unchanged;
  `check.py` passes.
- Chip with CX: QAOA-8 94 / 207 → 92 / 207, adder-16 148 / 405 →
  146 / 402, Hamiltonian-8 345 / 648 → 335 / 639, -16 1336 / 2100 →
  1321 / 2099 (geometric mean 0.928× / 0.818× → 0.924× / 0.816×). With
  CZ: Clifford+T-16 692 / 2677 → 691 / 2677, Hamiltonian-8 310 / 1119 →
  307 / 1103, -16 1256 / 4454 → 1231 / 4208 (0.899× / 0.834× → 0.897× /
  0.830×). Inside Qiskit: adder-16 CX 159 / 409 → 157 / 405; CZ
  Clifford+T-8 242 / 848 → 240 / 840, -16 741 / 2455 → 735 / 2439,
  Hamiltonian-8 388 / 1318 → 354 / 1288, -16 1312 / 4416 → 1294 / 4434
  (18 fewer CZs, 18 more gates in all: the CZ rounds keep a round with
  fewer two-qubit gates). No row has more two-qubit gates.
- Held out: 82 compilations (Hamiltonians of 6–24 qubits, Clifford+T of
  6–24, QAOA 6–18, adders 10–14, QFT 10–12, Heisenberg 10–12;
  all-to-all and on the chip up to 18 qubits, CX and CZ) against 0.4.10:
  fewer two-qubit gates on 22, more on none (124 fewer, 415 fewer gates
  in all); two CZ chip rows have 4–6 fewer CZs and 2–12 more gates in
  all.
- Time, against 0.4.10 side by side, interleaved (medians of 9
  all-to-all, 5 on the chip): 1.05× all-to-all and 1.07× on the chip in
  geometric mean. Where moves are found it costs a second resynthesis
  and finish: Clifford+T-32 all-to-all 13.7 → 26.8 ms, the adder 1.14–
  1.21×, the Hamiltonian 1.15–1.19×; the CZ chip Hamiltonian-16 1.46 →
  2.44 s, where the carrying rounds keep removing CZs (1256 → 1241 →
  1235 → 1231 → 1231 / 4208 over four rounds on the winning routing).
  Before the two speed-ups (KAKs only for parts that cross; no carrying
  rounds when nothing can be carried) it was 1.19× all-to-all, with every
  CZ circuit paying one more round.

**Learned.**
- Placement mattered more than the move. Carrying before routing, or in
  every pipeline, changed what SABRE and the CZ rounds saw and made some
  rows worse; on final results only, after resynthesis, it never did.
- The gathering keep rule ("gathered if it dominates, else not") was not
  monotone under a pass that improves both sides: an all-to-all
  Clifford+T-16 result got 2 more CXs until gathering was judged on the
  costs without carrying.
- The CZ rounds are trajectory-dependent: carrying from the first round
  ended Clifford+T-16 at 695 CZs instead of 692; plain rounds first, then
  carrying rounds, is never worse.
- The biggest wins trade single-qubit gates for CXs (chip CX
  Clifford+T-16: 704 / 1251 against 733 / 1209) and are refused by the
  no-more-of-either rule; judging each move by synthesized gate counts
  did not recover them.

**Next.** Chip CZ time (rounds on every routed candidate), carrying
within the rule with fewer single-qubit gates, Quantum Volume speed.

## 2026-11-13 — Pauli-network scoring from tables, shared KAKs in symmetric blocks (0.4.10)

**What.**
- `core/src/pauli_network.rs`: `candidate_tables()` works out once what
  each of the nine candidate controlled-Pauli gates (σ controlling τ) does
  to the 16 pairs of letters on its two qubits, and how many local
  Cliffords it needs. `best_gate` used to build each candidate's gates
  (three small `Vec`s and a concatenation) and apply them to the 16 pairs
  for every pair of qubits and every gate placed. `State::scored` reads
  each Pauli's weight and discount once per step instead of once per pair,
  and `State::changes` sums the nine candidates' scores in one pass over
  those Paulis, each sum in the old order and from −0.0 as
  `Iterator::sum` does, so every score is the same float. Only the
  winner's gates are built. `Gate::Sx` conjugates in one step (the X bit
  takes the Z bit, the phase gains three Z bits) instead of as H, S, H.
- `core/src/symmetric_blocks.rs`: each pass keeps the KAK decomposition of
  every block core it has seen, by the matrix's bits (`key_2q`, now
  `pub(crate)` in `lower.rs`); and for a lone CX-like block, a side whose
  two runs already cost nothing skips the search for a better angle, which
  could not beat it.
- New tests: `sx_is_h_s_h` (every letter and phase against the three
  gates), `candidate_tables_match_the_gates` (the tables against the gates
  placed on qubits 5 and 2 next to a third letter).

**Why.** Next items 2 and 3 were compile time on Hamiltonians: 0.33 s at
32 qubits against Qiskit's 17 ms. Before choosing, two quality leads were
measured and dropped (see experiments.md): phase-polynomial resynthesis
of CNOT+Rz regions (GraySynth + PMH) saved no CNOT on any benchmark
output, and three-qubit resynthesis (pytket's `ThreeQubitSquash` on QCC's
output) saves 2–3 CNOTs all-to-all and its chip "savings" put most of
their CXs on uncoupled pairs. A callgrind profile of the 32-qubit
Hamiltonian in a Rust driver (14.4 billion instructions) put 83% in the
Pauli network's greedy synthesis, 45% in `Gate::conjugate` called from the
candidate scoring and 20% in allocation, all of it exact work that could
be done once.

**Measured** (4-vCPU Xeon VM). Outputs: 142 compilations (every benchmark
circuit all-to-all with CX and CZ, on the chip with QCC alone and inside
Qiskit, plus 15 held-out random Hamiltonians of 6–24 qubits with CX and
CZ) byte-identical to 0.4.9's; `run.py` and `device.py` rerun in full
give the same counts on all 96 + 96 rows. Instructions (callgrind, core
alone, 32-qubit Hamiltonian, billions), step by step: tables and the
one-step √X 14.4 → 4.9, nine sums in one pass 4.9 → 4.1, weights read
once per step 4.1 → 3.8, KAK memo 3.8 → 3.5, skipping free sides
3.5 → 3.4; the network synthesis itself 12.0 → 1.4.
Time against 0.4.9, side by side, best of two medians of 11, all-to-all:
Hamiltonian 8 / 16 / 32 with CX 31.4 → 18.5, 137.2 → 51.0, 340.2 →
110.2 ms (0.59×, 0.37×, 0.32×); with CZ 51.4 → 36.4, 175.7 → 90.8,
444.8 → 188.8 ms (0.71×, 0.52×, 0.42×); the other 42 rows 0.94× in
geometric mean (three that read 1.12–1.16× were 0.88–0.97× in medians of
101). On the chip (best of two medians of five): 0.96× with CX and with
CZ; Hamiltonian 16 438 → 376 ms with CX, 1.45 → 1.37 s with CZ, where
SABRE (24% of the instructions), the repeated CZ rounds (189 pipelines)
and two-qubit synthesis (20%) dominate.

**Learned.** Profile before choosing among speed items: the Next list
guessed "stop a trial early" and "cache templates' KAK", but the cost
was the scoring loop. Scores are compared with a 1e-9 margin, but keeping
each float sum in its old order made the outputs provably identical
rather than merely very likely so. On the CZ chip path no single pass
dominates: 189 pipeline runs share the time between resynthesis (11%),
moving gates through blocks (7%), single-qubit merging (4%) and rotation
merging (4%), and SABRE takes another 24%.

**Next.** Chip CZ time (pipeline rounds and SABRE), the pyo3 crossing on
Quantum Volume, routing quality (LightSABRE's relative scoring), the
cross-pair rewrite found in the 3-qubit analysis (below in experiments.md).

## 2026-11-11 — Instructions without heap memory, a faster hasher, and no GC storms (0.4.9)

**What.**
- `core/src/ir.rs`: an `Instruction`'s name is a `Name` (a
  `Cow<'static, str>` borrowed from a list of the 50 gate names the
  compiler knows, owned only for opaque gates), and its qubits and
  parameters are `Inline<T, 3>`: up to three items stored inline, a `Vec`
  beyond. Both read, compare, hash and print as the `str` and slice they
  hold, so almost every pass compiled unchanged; `Instruction::gate` takes
  anything that converts (arrays, slices, `Vec`s), and its callers now pass
  arrays. `one_qubit::Op` and the two-qubit synthesizer's gate keys use the
  same types.
- `core/src/hashing.rs`: `FastMap`, a `HashMap` with FxHash (rustc's
  multiply-and-rotate hash), for the internal maps of phase folding,
  two-qubit synthesis, the passes, lowering's memos and SABRE's `Savings`.
- `python/qevedo/compiler/passes/native.py`: `paused_gc()` disables
  Python's cyclic collector while instructions cross to and from the core
  (also around the Qiskit plugin's crossing), and restores it after.

**Why.** Quantum Volume at 32 qubits took 243 ms in the last full run
against Qiskit's 49 ms; Next item 1 named allocation as the main serial
cost. A callgrind profile of the core alone (1.09 billion instructions)
confirmed it: malloc, free and friends were 27% of the instructions, and
two thirds of the allocations came from copying, relabelling and building
instructions (`Instruction::clone` 150 000 times, `relabel` 130 000,
`one_qubit::rot` 107 000). SipHash was another 3.5%. Timing the Python
side piece by piece found that building the tuples and `Instruction`s
cost only about 5 ms each way, but the native pass took 95–103 ms against
75 ms for the bare core call: with the collector disabled it took 75–80.
CPython starts a collection every 700 new objects, and the crossing makes
about 45 000, so some of those collections walk the whole heap (Qiskit's
modules included). Qiskit's own Rust core stores standard gates as an
enum and parameters inline for the same reason. These are exact speed-ups
whose outputs can be compared byte for byte, of the biggest measured
weakness against Qiskit; the quality candidates (three-qubit
resynthesis, routing search) promised less certain gains.

**Measured** (4-vCPU Xeon VM).
- Outputs: 160 compilations (24 circuits all-to-all with CX and CZ, 16
  on the heavy-hex chip with CX and CZ, each also through the Qiskit
  plugin) identical byte for byte to 0.4.8's, including output
  permutations; `run.py`, `device.py` and `plugin.py` rerun in full, every
  gate count unchanged, every output verified; `check.py` passes.
- Core alone, QV-32: 1.09 → 0.91 billion instructions (callgrind);
  allocation 27% → 10% of them; 93 → 59 ms (median of 11, Rust binary).
- End to end against 0.4.8 side by side (best of two medians of 11,
  all-to-all, CX): 0.85× in geometric mean over 24 circuits; QV 8/16/32
  6.9 → 5.6, 30.0 → 22.7, 149 → 92 ms; Clifford+T 32 16.6 → 12.9 ms;
  Heisenberg 32 13.3 → 10.4 ms; Hamiltonian 32 358 → 326 ms; GHZ (0.3–0.6 ms)
  0.96–1.04×, noise.
- Chip (best of two medians of five): 0.93× with CX, 0.83× with CZ; CZ
  Hamiltonian-16 1.79 → 1.42 s, CZ QV-16 424 → 335 ms.
- Full benchmark run: QCC's median 6 ms against Qiskit's 10; faster than
  Qiskit on 20 of 24 circuits (was 18); QV-16 20 against 22 ms, QV-32 89
  against 50 ms (was 243 against 49). Chip medians 24 ms with CX (Qiskit
  31) and 77 ms with CZ (Qiskit 32).

**Learned.**
- The Python wrapper's cost was the garbage collector, not the
  dataclasses: earlier runs (2026-11-01, -03, -06) blamed the 9,000
  `Instruction`s, which cost about 5 ms. Time Python glue with `gc`
  disabled as well as enabled before optimizing it.
- Changing a core type behind `Deref` to the old type's slice or `str`
  kept the diff small: 14 compile errors in the library after the type
  change, all mechanical.
- The callgrind numbers include the worker threads' synthesis; the wall
  time gain on QV-32 (0.62×) was larger than the instruction count's
  (0.83×) because the main thread's serial passes were the allocating
  ones.

**Next.**
1. QV-32 is still 1.8× Qiskit. The crossing itself: the core call takes
   70–75 ms from Python against 59 ms in a Rust binary (pyo3 builds a
   list, a tuple and a string per instruction; interned names or a flat
   array would cut it). Then the synthesis: `dress`, `Shape::of`, 4×4
   products, `hypot` and `sincos` are the top of the profile now.
2. CZ device time (Hamiltonian-16 1.42 s against Qiskit's 0.15 s).
3. Hamiltonian compile time (0.33 s at 32 qubits against 17 ms).

## 2026-11-09 — Faster SABRE, and a wider routing search on devices (0.4.8)

**What.** `core/src/routing/sabre.rs` makes the same routing choices at
2.1–2.9× fewer instructions:
- `Dag`: the dependency graph (as flat successor lists), each node's kind
  and each gate's matrix (and its operands-reversed form) are worked out
  once per circuit and shared by every routing of it: a device search
  routes the same circuit hundreds of times.
- The extended set reuses scratch arrays with generation stamps instead of
  copying the predecessor counts and allocating a `seen` array as long as
  the circuit at every SWAP (15% of the time was `memcpy`).
- A routing is a `Trace` of node indices and SWAPs; only the routing kept
  becomes `Instruction`s (before, every routing cloned every name and
  parameter list: malloc/free were a quarter of the time).
- `Savings`: the CNOTs a SWAP saves after a block (two KAK CNOT counts)
  memoized by the block's unitary, bit for bit, across the routings of
  one start; a single-qubit gate is folded into a block with the two
  nonzero terms of `(g ⊗ I)·m` in the full product's order (`left_1q`),
  and a gate the other way round by permuting entries (`reversed`), so
  the numbers are the same as the full products'.
- SWAP scores read the front's and extended set's physical pairs once per
  SWAP, sum distances as integers (exact, so the same floats), and
  `CouplingGraph` keeps distances in one flat array.

`core/src/device.rs`: `routing_options` now has 16 swap trials per layout
(was the default 4, `USUAL_SWAP_TRIALS`); `layout_and_route_and_first`
also returns the routing the first 4 swap trials of each layout would have
given, when it differs, and `compile_for_device` optimizes both and keeps
the cheaper. Tests: `a_single_qubit_gate_after_a_block_is_the_full_product`,
`a_gate_the_other_way_round_is_conjugated_by_swaps`,
`the_savings_memo_changes_nothing`,
`the_first_swap_trials_choose_as_a_narrower_search`,
`the_wide_search_is_never_worse_than_the_usual_one` (it also requires some
circuit to get strictly cheaper), and the device equivalence check with the
device options on undirected CX and directed CZ chips.

**Why.** The ledger listed QV-8 on the chip (111 CNOTs against Qiskit's 108)
as QCC's only row worse than Qiskit. Investigating it showed that row is
seed luck (Qiskit gives 108 or 111 depending on its seed; QCC's SWAP-cost
estimate is exact there and no search width found 108), but also that
SABRE's results vary widely between tie-breakings (Qiskit: 798–840 on
QV-16) and that routing was most of a chip compilation's time with CX
(QV-16: ~160 of ~210 ms). LightSABRE (Zou et al., arXiv:2409.08368) makes
the same point: cheap routing lets you exploit SABRE's randomness with
more trials. A faster router with byte-identical outputs is verifiable
end to end, and spending the time saved on more trials gives gates on
every family that routes.

**Measured** (4-vCPU Xeon VM). With the old options, all 112 benchmark
compilations (all-to-all, chip and inside Qiskit, CX and CZ) are byte
for byte what 0.4.7 gives, and the multicore example's counts are
unchanged. Callgrind on one device search (32 starts, 4 swap trials) of
the 16-qubit circuits: Quantum Volume 4.01 → 1.58 G instructions,
Hamiltonian 3.90 → 1.54, Clifford+T 2.80 → 1.33, QFT 1.94 → 0.66; with 16
swap trials 4.04, 3.47, 3.14 and 1.42 G, about what 4 used to cost.
`device.py` in full: QCC alone 0.934× → 0.928× Qiskit's two-qubit gates
and 0.820× → 0.818× all gates with CX, 0.904× → 0.899× and 0.839× →
0.834× with CZ; seven rows cheaper, none dearer (QV-16 822 → 783 with CX
and CZ, Clifford+T-16 752 / 1251 → 733 / 1209 CX and 708 / 2790 → 692 /
2677 CZ, Hamiltonian-16 1368 / 2106 → 1336 / 2100 CX and 1292 / 4572 →
1256 / 4454 CZ, QAOA-16 CX 180 / 409 → 179 / 403); every output passes
its state check; Qiskit's and Qiskit + QCC's rows are unchanged (Qiskit
routes there). 40 held-out circuits (QV 10–16 qubits seeds 101/202,
Clifford+T, Hamiltonians and QAOA of 10 and 14 qubits seeds 7/8, CX and
CZ): 19 213 → 18 936 two-qubit gates and 66 134 → 64 817 gates; fewer
two-qubit gates on 19, more on none; three have a few more single-qubit
gates for fewer two-qubit ones. Time against 0.4.7 side by side (best of
two medians of five, interleaved): 0.86× with CX and 0.97× with CZ in
geometric mean; slower where both routings go through the CZ rounds:
Hamiltonian-16 CZ 1.70 → 2.33 s, QV-16 CZ 1.22×. All-to-all compilation
does not route, so `run.py`'s results and `check.py` are unchanged.

**Learned.** Wider search alone was not monotone in the final count (16
swap trials alone: 3 held-out circuits worse; 8 or 32: benchmark rows
worse), because the SWAP-cost estimate ignores single-qubit gates, CZ
rounds and network Cliffords; optimizing the old choice beside the new
makes it monotone. A block-aware lookahead, more layout trials and top-k
routings were tried and dropped (experiments.md). An experiment switch
left in `routing_options` made a later edit miss silently; the
never-worse test caught it because it also demands a strict improvement.

**Next.** All-to-all Quantum Volume speed with the same recipe (record,
write out once); CZ device time (the rounds now run twice on some
circuits); routing quality from LightSABRE's relative scoring and block
routing.

## 2026-11-07 — Pauli-network trials judged one by one, and four that charge more for local Cliffords

**What.** `core/src/passes.rs`: the Pauli network's trials are no longer
reduced to their own cheapest before being compared with the direct
compilation. `through_pauli_network` returns every trial's result, in
order, and `paying_network` keeps the first of the cheapest of those
that need no more two-qubit gates and no more gates in all than the
direct candidates (`network_pays`, unchanged). `network_trials` adds four
trials (seeds 0–3) to the eight there were (seeds 0–7), synthesized with
`FRUGAL_LOCAL_PENALTY` (`core/src/pauli_network.rs`, 0.1): what the
greedy choice charges, in weights, for each single-qubit Clifford a
candidate CX needs. The usual `LOCAL_PENALTY` (0.01) only breaks ties.
`synthesize_seeded` takes the penalty as an argument.

New tests: `networks_are_judged_one_by_one` (the trial with the fewest
CXs that does not pay is passed over for one that does),
`both_penalties_are_tried_and_only_add_candidates`; the serial reference
of `candidates_side_by_side_choose_as_one_after_the_other` now runs every
trial one after the other and applies the new rule, and
`random_circuits_keep_their_unitary` checks both penalties.

**Why.** The log's standing item: on the 32-qubit Hamiltonian the
network saved 10% of the CXs but needed 26 gates too many to be kept.
Printing every trial showed two things. The trial kept for comparison was
the one with the fewest CXs (663 / 1581), so others that might pay were
never looked at; and none of the eight did (the fewest gates in all was
1581, against the direct 1555). A sweep of the local penalty (0.01, 0.05,
0.1, 0.2, 0.3, 0.5) on that circuit gave the best trials 663 / 1581, 666
/ 1563, 687 / 1511, 716 / 1500, 744 / 1472 and 823 / 1483: beyond 0.1
the CXs climb back to the direct compilation's. Both are changes to the
selection among candidates we already make, verifiable end to end today,
and a superset of the old trials, so no circuit can get worse. pytket's
GreedyPauliSimp has no such charge (its knobs are the discount rate,
depth weight, lookahead and trials), so this is ours. Portfolios were
compared on the benchmark's three Hamiltonians and 12 others (seeds
3000+, 8–32 qubits), then checked on 15 held out (seeds 5000+, 6–24
qubits): four trials at 0.01 and four at 0.1 (no more threads) gave 0.987×
the CXs on the tuning set but was worse on one tuning circuit and five
held-out ones; eight and eight was never worse, 0.979× on both sets, at
1.6–2.2× the time; eight and four was never worse, at 1.2–1.3×.

**Measured** (4-vCPU Xeon VM, complete runs of `run.py`, `device.py` and
`plugin.py`). All-to-all, two-qubit / all gates: Hamiltonian 8 107 / 293 →
101 / 286, 32 740 / 1555 → 687 / 1511 (Qiskit 740 / 1789, pytket 737 /
1681); every other row identical. Geometric means over Qiskit 0.938× →
0.933× the two-qubit gates, 0.877× → 0.875× all gates. On the chip, the
8-qubit Hamiltonian with CX 349 / 713 → 345 / 648, with CZ 331 / 1333 →
310 / 1119; no other row changed; QCC alone 0.935× / 0.825× → 0.934× /
0.820× with CX, 0.908× / 0.848× → 0.904× / 0.839× with CZ. Inside Qiskit
nothing changed (the plugin does not try networks). The 15 held-out
Hamiltonians: 0.981× the CXs and 0.980× the gates of 0.4.6, worse on
none. `check.py` passes. Time, 0.4.6 and 0.4.7 side by side, medians of
five, two rounds: Hamiltonian 8 29–30 → 40–44 ms, 16 130–133 → 173–180
ms, 32 325–335 → 402–451 ms (1.3–1.5×); other circuits try no network
and run the same code.

**Learned.** With the usual penalty, the Clifford left at the end of the
32-qubit network costs 29–47 CXs and 235–299 gates before optimization,
and the rotations 1472–1602 gates; the networks of the larger penalty
have 1617–1735 gates before optimization, against 1716–1848. Seeded noise and the
penalty find different networks: no portfolio of eight trials was
better everywhere.

**Next.**
1. Quantum Volume all-to-all speed (243 ms against Qiskit's 49 at 32
   qubits in this run): the serial passes after synthesis.
2. The Hamiltonian's compile time (now 0.4 s at 32 qubits against
   Qiskit's 15 ms): cheaper trials (stopping a trial's pipeline once it
   cannot pay), or a cheaper greedy step.
3. The few extra two-qubit gates against Qiskit on the chip (Quantum
   Volume 8: 111 against 108).

## 2026-11-06 (second change, asked for by the owner) — Shared syntheses and cheaper gathering, the same outputs

**What.** Two exact speed-ups of the pipeline that the CZ rounds repeat:

- `core/src/lower.rs`: `SynthesisCache`, the two-qubit syntheses of one
  compilation, shared by all its lowerings (one map per set of native
  gates, behind a mutex, on every thread). `Lowering::sharing` finds and
  leaves syntheses there; `prefetch_two_qubit` synthesizes only what no
  pipeline of the compilation has. `compile`, `compile_relabelling` and
  `compile_for_device` create one per call, and `passes.rs` and
  `device.rs` pass it down to every pipeline.
- `core/src/commuting_blocks.rs`: `gather_at` reorders indices into the
  circuit instead of copies of the region between the two blocks (it
  copied the region, every qubit's gates, once per cut and split tried),
  and remembers each range's CX count instead of working it out again for
  each cut; `crosses` reads the gates it crosses by reference.
  `pair_matrix` (`passes.rs`) is `Block::matrix` on borrowed gates, with
  the same products in the same order.

New test: `lower::tests::shared_syntheses_are_found_by_other_lowerings_
and_change_nothing`; `candidates_side_by_side_choose_as_one_after_the_
other` now runs every candidate through one cache shared with the earlier
circuits, against a reference that gives each pipeline its own.

**Why.** Picking up "Next" item 1 of the entry below (the CZ rounds' time).
Instrumenting the 16-qubit Hamiltonian on the CZ chip showed eight rounds
of 150–270 ms each, with the four cores already saturated, so only less
work helps. Two thirds of the syntheses (17 374 of 26 156, keyed by
unitary bits, objective and native gates) repeated one an earlier
pipeline or round had done, as most blocks come back unchanged, and
`gather_blocks` was the largest serial stage (17–145 ms per pipeline,
more than block resynthesis). Both can be made cheaper without changing
any choice. A one-pass CX → CZ translation would remove rounds, but it
changes outputs, and the measurements show why it is hard: the
through-CX candidate wins nearly every round on CZs while leaving 100–600
more single-qubit gates than the direct one (round 7: 1292 / 4572 against
1293 / 4451).

**Measured** (4-vCPU Xeon VM). Outputs: the 112 benchmark compilations
are byte-identical to 0.4.4's (and so to 0.4.5's); `check.py` passes;
`device.py`, a complete run, records the same gate counts, every state
checked. Time, 0.4.5 and 0.4.6 side by side, best of two medians of five,
geometric mean: on the chip with CZ 0.83× (0.65–0.99×), inside Qiskit
with CZ 0.82×, all-to-all with CZ 0.94×; with CX 0.96× on the chip, 1.00×
inside Qiskit and 1.02× all-to-all, noise (0.8–1.4× on circuits of a few
milliseconds). The 16-qubit Hamiltonian: on the CZ chip 2137 → 1601 ms,
inside Qiskit with CZ 1376 → 972 ms; Clifford+T 16 on the CZ chip 716 →
462 ms. `gather_blocks` there: 17–145 ms → 4–45 ms per pipeline.
`device.py` medians: QCC 41 ms with CX and 113 ms with CZ, Qiskit 39 and
38 ms in the same run.

**Learned.** With every core busy, the critical path does not set the
time: work removed anywhere counts. Sharing also lets later rounds skip
the threads of `prefetch_two_qubit` when fewer than 32 syntheses remain.

**Next.**
1. The rounds still cost most of the CZ time (1.6 s against Qiskit's
   0.15 s): the through-CX candidate's extra single-qubit gates (100–600
   per round) are what the next round folds; a better translation back to
   CZ, or a final direct pass kept only when cheaper, could end the rounds
   sooner without a worse result.
2. Quantum Volume all-to-all (142 ms against Qiskit's 61 at 32 qubits):
   the serial passes, where instructions allocate four times per copy.
3. Quantum Volume 8 on the chip: 111 two-qubit gates against Qiskit's 108.

## 2026-11-06 — Independent candidates side by side, the same outputs

**What.** `core/src/parallel.rs` (new): `map_ordered` and `join` run
independent work on all cores and return results in the order of the work,
on one thread on WebAssembly. Used in:

- `core/src/routing/sabre.rs`: `layout_and_route`'s trials (32 on the chip),
  each seeded by its number alone, side by side; the first of the cheapest
  is kept, as in the loop.
- `core/src/passes.rs`: `direct_candidates` compiles the direct pipeline and
  the one through CX side by side (for CZ-like devices, in every round of
  `until_fixed_point`); the Pauli networks are synthesized beside them and
  judged after (`beside_network`); below 64 instructions, one thread.
- `core/src/device.rs`: `with_and_without_network` gives the logical
  candidates to route from one compilation of the direct candidates (they
  were compiled twice, once in each `best_pipeline` call), and each
  candidate is routed and optimized on the chip on its own thread.

New tests: `parallel::tests` (order of results), `trials_side_by_side_
choose_as_one_after_the_other` (SABRE against a loop of single trials) and
`candidates_side_by_side_choose_as_one_after_the_other` (`best_pipeline`
and the device candidates against a serial reference of the old choice,
for CX and CZ, with and without networks).

**Why.** 0.4.4's repeated rounds made QCC 1.65× slower on the CZ chip (the
16-qubit Hamiltonian 4.4 s, against Qiskit's 0.13 s), and the log's
speed items were all open. A profile of the device path showed it serial
where the work is independent: 32 SABRE trials one after another, the
direct and through-CX pipelines one after another in each round, and the
direct candidates compiled twice. Running them side by side is exact (the
choice among candidates is unchanged by construction and checked byte for
byte), and could be verified end to end today; making the CZ translation
good in one pass, the other way to win the time back, changes outputs and
was tried before with mixed results (2026-11-03). On Quantum Volume 32
all-to-all, by contrast, the Rust core takes about 100 ms of QCC's 142 and
most of it is serial passes (resynthesis lookups, merging, phase folding),
so the Python wrapper (about 20 ms there, not a third) was left for later.

**Measured** (4-vCPU Xeon VM). Outputs: the 112 compilations of the
benchmark circuits (all-to-all, on the heavy-hex chip and inside Qiskit,
CX and CZ, 8–32 qubits) give byte-identical QASM and permutations against
0.4.4; `check.py` passes; `device.py`, a complete run, records the same
gate counts and every state checked (only its times changed). Time, 0.4.4
and 0.4.5 side by side, best of two medians of five, geometric mean: on
the chip 0.51× with CX (0.29–1.08×) and 0.62× with CZ (0.39–1.05×); inside
Qiskit with CZ 0.82×; all-to-all with CZ 0.85×. The 16-qubit Hamiltonian
on the chip: 1377 → 566 ms with CX, 5583 → 2205 ms with CZ; Clifford+T 16
with CZ 1291 → 700 ms; Quantum Volume 16 with CX 463 → 180 ms. Where
nothing new runs side by side (CX all-to-all, CX inside Qiskit): 1.04× and
1.00× in this run, 0.98× and 0.98× in the one before, individual circuits
of a few milliseconds 0.8–1.4×: noise. `device.py`'s median for QCC with
CX went from 64 ms (0.4.4's run) to 38 ms, Qiskit's 36 ms in the same run.

**Learned.** A thread costs a few tenths of a millisecond: the first
version spawned one for every compilation and made 8-qubit GHZ with CZ
1.2× slower (1.5 → 1.7 ms); hence the 64-instruction threshold and no
thread when there is no second candidate. Under valgrind threads run one
at a time, so callgrind's per-thread totals say nothing about balance.

**Next.**
1. The CZ rounds themselves (the 16-qubit Hamiltonian on the chip is still
   2.2 s against Qiskit's 0.15 s): a one-pass CX → CZ translation, or
   rounds that resynthesize only the blocks the last round changed.
2. Quantum Volume all-to-all (QCC 142 ms against Qiskit's 61 ms at 32
   qubits): the serial passes after synthesis — instructions own a `String`
   and three `Vec`s, so every copy and relabel allocates four times (malloc
   and free are a fifth of the instructions); the two measures' block
   resyntheses and merged costs could run side by side.
3. The few extra two-qubit gates against Qiskit on the chip (Quantum
   Volume 8: 111 against 108).

## 2026-11-03 — Optimizing again until the circuit stops shrinking, for CZ devices

**What.** `core/src/passes.rs`: `until_fixed_point` runs the default
pipeline again on its own result, without relabelling or new pairs, while
that strictly lowers (two-qubit gates, all gates), at most eight times. It
runs only for devices whose two-qubit gate is CX-like but not CX (CZ, ECR,
…), in `compile` (the Qiskit plugin), `compile_relabelling` (all-to-all) and
on the physical qubits after routing (`on_the_same_pairs`, used by
`core/src/device.rs`). New test:
`repeated_rounds_keep_the_unitary_and_the_pairs_and_never_cost_more`
(CZ and ECR circuits get cheaper on some inputs and are never worse, keep
the unitary and the input's pairs; for CX the result is identical).

**Why.** On the heavy-hex chip with CZ, Qiskit routing plus QCC's
optimization left fewer gates in all than QCC alone (16-qubit Hamiltonian
4509 against 5372; Clifford+T 2579 against 2880, where QCC alone used more
gates than Qiskit's 2844). Running QCC's pipeline a second time on its own
CZ output removed more gates every time (5372 → 5205 → … → 4633 over five
rounds), while on CX it was already a fixed point. The cause: for CZ the
pipeline reads the circuit through CX (each CZ as H·CX·H, the H on its
second qubit) for phase folding, then translates it back, and every
translation leaves the single-qubit gates where the next reading finds
parities and blocks the last did not. Repeating to a fixed point is what
Qiskit's level 3 does with its optimization loop (`DoWhileController` with
`MinimumPoint` on depth and size), and alternating cheap rewrites with
resynthesis until nothing improves is the core of GUOQ (Xu, Molavi, Tannu
and Albarghouthi, "Optimizing Quantum Circuits, Fast and Slow", ASPLOS 2025,
arXiv:2411.04104). It is exact (every round is the verified pipeline, kept
only when strictly cheaper) and could be verified end to end today. A
per-CZ choice of which side gets the H (the side whose neighbouring runs
become diagonal, or need fewest √X) was tried as a Python prototype: it won
on some circuits (Hamiltonian 8 on the chip, 1352 → 1206 gates after a
second pass) and lost on others, so it was left out.

**Measured** (4-vCPU Xeon VM; `device.py` and `plugin.py` complete runs,
every output's state checked; `check.py` passes; `run.py` is CX only and
unaffected, its outputs identical by construction and by `check.py`).
With CZ every row got cheaper or stayed the same, none worse; with CX none
changed. On the chip, QCC alone with CZ: 0.917× → 0.908× Qiskit's two-qubit
gates, 0.868× → 0.848× its gates; Hamiltonian 16 1379 / 5372 → 1292 / 4572
(Qiskit 1477 / 5357), Hamiltonian 8 336 / 1378 → 331 / 1333, Clifford+T 16
722 / 2880 → 708 / 2790, 8 234 / 865 → 227 / 826, QAOA 16 182 / 726 →
180 / 704. Inside Qiskit with CZ: 0.947× / 0.861× → 0.936× / 0.837×;
QFT 16 1312 → 1244 gates, Hamiltonian 16 1405 / 4509 → 1312 / 4416,
Heisenberg 8 430 → 391. Time, against 0.4.3 side by side (median of five):
CZ on the chip 1.65× in geometric mean (Hamiltonian 16 1.69 s → 4.37 s,
Clifford+T 16 0.45 → 0.97 s), the plugin's pipeline with CZ 2.5× (tens of
milliseconds; Heisenberg 16 18 → 108 ms); CX 0.99× / 1.00×.

**Learned.** The first physical pass on the CZ Hamiltonian chose the
through-CX candidate for 37 fewer CZs at the price of 768 more gates (1379 /
5372 against the direct 1416 / 4604); the rounds then descend slowly, and
the eighth still removed CZs. The translation from CX back to CZ is where
the single-qubit gates come from.

**Next.**
1. Make the CX → CZ translation good enough in one pass, so the rounds are
   not needed (and the time comes back): choose each CZ's H side with the
   whole run in view, or resynthesize the runs around each CZ with the
   neighbouring blocks.
2. The Python wrapper: about a third of Quantum Volume 32's time (see
   2026-11-01).
3. Win back the adder's gathered CNOTs without the single-qubit cost (see
   2026-10-30).

## 2026-11-01 — Faster compilation, the same gates

**What.** Four exact speed-ups in the Rust core, none changing a gate:

- `core/src/one_qubit.rs`: `count_1q`, the single-qubit gate count that
  two-qubit synthesis calls for every way of moving a rotation across a gate
  (some 650 000 times on the 32-qubit Quantum Volume circuit), no longer
  computes the ZYZ angles. A count only asks whether certain angles are
  multiples of 2π, and those angles are the phases of products of the
  unitary's entries (`e^{i(φ+λ)} ∝ u₁₁² conj(det u)`, `e^{iλ} ∝ u₁₁ conj(u₁₀)`,
  …), which `Shape` tests with products and square roots; θ is compared
  through its tangent or cosine. Where `euler_zyz` drops the phase of
  exactly one tiny entry, φ and λ alone need the square root's sign, and the
  count falls back to the angles.
- `core/src/phase_folding.rs`: parities are sorted lists of variables, not
  bitsets over every variable created (thousands on Quantum Volume, where
  each rotation's key was tens of words to copy and hash).
- `core/src/pauli_network.rs`: rotation merging updates its Clifford's images
  by visiting only the qubits in a generator's support, and a single-qubit
  gate's rows once instead of twice.
- `core/src/passes.rs`: block resynthesis works out each block's unitary and
  whether SWAP·U is worth synthesizing once (`Plan`), instead of three times
  (for the requests and for each measure), and no longer copies blocks.

**Why.** Quantum Volume compile time was the oldest open problem in this
log (named under "Next" twice): 3.2× Qiskit's time at 32 qubits on this
machine (median of five: 250 ms against 77). A profile (callgrind) showed
`atan2`, `hypot` and the complex square root inside `euler_zyz` at a quarter
of all instructions, and rotation merging, phase folding's hashing and
repeated KAK decompositions at most of the serial rest. These are exact
changes whose effect can be checked bit for bit, which a new synthesis
method could not offer.

**Measured** (4-vCPU Xeon VM). Outputs: the 112 compilations of the
benchmark circuits (all-to-all with CX and CZ, the heavy-hex chip with CX and
CZ, inside Qiskit) give byte-identical QASM before and after; `run.py`,
`device.py` and `plugin.py`, complete runs, record the same gate counts.
Time, 0.4.2 and this version side by side, median of 11 compilations per
circuit: every circuit faster, 0.73× in geometric mean (0.56–0.92×); Quantum
Volume 9.3 / 45.0 / 229.5 ms → 7.5 / 29.6 / 154.8 ms at 8 / 16 / 32 qubits;
the Hamiltonian 38 / 132 / 336 → 31 / 121 / 281 ms. The Rust core alone on
Quantum Volume 32: about 165 → 95 ms. Qiskit takes 69 ms there (median of
nine), so QCC is still 2.8× slower on it, a third of that now in the Python
wrapper. The recorded single-run medians: 7 ms against Qiskit's 16.

**Learned.** With four cores the parallel block syntheses were not the
bottleneck: the serial passes were (rotation merging alone was a quarter of
the main thread). A count test at exactly the tolerance (θ − π/2 = 1e-10) can
go either way under rounding in both methods; the new test checks to either
side of it.

**Next.**
1. The Python wrapper: about a third of Quantum Volume 32's time is
   converting and copying instructions (`PassManager.run` copies the circuit,
   `NativePipeline` builds 9 000 dataclasses).
2. Win back the adder's gathered CNOTs without the single-qubit cost (see
   2026-10-30).
3. The Hamiltonian's time (8 Pauli-network trials, 2.4–12× Qiskit): cache
   the templates' KAK per Weyl point, or stop trials early once one is
   clearly worse.

## 2026-10-30 — Gathering blocks through commuting gates, and single-qubit trades through CXs

**What.**
- A new pass, `core/src/commuting_blocks.rs`, before block resynthesis:
  when two two-qubit gates on the same pair are kept apart only by
  two-qubit gates that touch one of their qubits (at most three), those
  gates are moved out of the way, to before the first or after the second,
  or further into the runs around them, wherever the cut leaves the fewest
  CX-like gates. A gate moves only if it commutes exactly with the product
  of the pair's gates it crosses (an 8×8 check, so single-qubit gates count
  together), carrying with it the gates on its third qubit that depend on
  it, and only when the gathered blocks need fewer CX-like gates (counting
  SWAP·U when relabelling is allowed).
- The pipeline finishes the circuit both with and without gathering
  whenever gathering moved a gate, and keeps the gathered one only when it
  needs no more two-qubit gates and no more gates in all (the Pauli
  network's rule).
- `core/src/symmetric_blocks.rs`: a block at the point (a, 0, 0), a lone CX
  for one, trades an X rotation in its canonical frame on each qubit
  separately (a Z rotation on a CX's control, an X rotation on its target),
  chosen to make the runs before and after cheapest. As it turns Z
  rotations into generic runs that phase folding cannot merge, it runs only
  in the last pipeline of a flow (`last` in `best_pipeline`): not before
  routing, nor in the CX stage of compiling for CZ.

**Why.** pytket's Clifford simplification, run on QCC's own output,
still removed CNOTs: on the adder 40 → 37, 92 → 85, 196 → 181, on
Clifford+T 154 → 148. Tracing the smallest window where it did showed
pairs of CXs on one pair kept apart by a CX that commutes with one of
them: QCC's blocks are maximal runs as they stand in the list, so its
resynthesis never saw them together. The technique is published (Fagan
and Duncan, arXiv:1901.10114; tket, Sivarajah et al., arXiv:2003.10611),
is exact, and could be verified end to end today; the other candidates
(Quantum Volume speed, spread over every pass; Pauli-network gates)
promised less.

**Measured** (4-vCPU Xeon VM; `run.py`, `device.py`, `plugin.py`, complete
runs; `check.py` passes, no circuit worse in either count). All-to-all:
Clifford+T 73 / 293 → 73 / 278, 154 / 525 → 150 / 505, 313 / 1074 →
310 / 1034 (pytket 310 / 1039 at 32 qubits, 148 / 495 at 16); Hamiltonian
296 → 293, 792 → 790, 1568 → 1555 gates. Geometric means over Qiskit:
0.938× two-qubit gates (was 0.940×), 0.877× all gates (was 0.882×). On the
heavy-hex chip with CX: 0.935× / 0.825× (was 0.942× / 0.830×); the QFT at
16 qubits 357 → 353 CNOTs (Qiskit 356), QAOA 188 → 180 (Qiskit 187), the
Hamiltonian at 16 1403 → 1368; with CZ 0.917× / 0.868× (was 0.935× /
0.878×). Inside Qiskit: 0.970× / 0.844× with CX (was 0.976× / 0.849×),
0.947× / 0.861× with CZ (was 0.978× / 0.895×). Worse in one count or
both on the chip: CX Clifford+T 16 (752 / 1251 against 751 / 1279); CZ
adder 16 (150 / 616 against 148 / 586), Hamiltonian 8 (336 / 1378 against
337 / 1339), QFT 16 (353 / 1422 against 357 / 1408); inside Qiskit with
CZ, Clifford+T 8 (245 / 885 against 251 / 847) and QAOA 8 (95 / 367
against 97 / 366). Time: Quantum Volume and Heisenberg unchanged; circuits
where gathering moves gates pay for the second finish (Clifford+T and the
adder are a few milliseconds slower, QCC's median stays below Qiskit's:
8 ms against 12).

**Learned.**
- Moving a blocker out of the whole runs around the two gates finds
  little: a √X earlier in the run stops it. Cutting the runs where the
  blocker stops, and carrying the gates on its third qubit that only sit
  between in list order, matched pytket on the adder.
- On the adder gathering gives 37 / 85 / 181 CNOTs but 108 / 252 / 540
  gates in all (pytket's own rewrite: 37 / 115 at 8 qubits). The elided
  SWAPs leave generic single-qubit gates; the CX trades did not win them
  back, so the no-more-of-either rule declines it there.
- The CX trades before routing cost the 8-qubit Clifford+T circuit on the
  chip with CZ 100 more gates (phase folding lost its Z rotations); keeping
  diagonal runs diagonal was not enough, running them last was.

**Next.**
1. Win back the adder's gathered CNOTs without the single-qubit cost:
   choose the outer gates of SWAP·U syntheses with their neighbours in view
   (the elided SWAP's blocks are generic where the rest is Clifford+T).
2. Quantum Volume speed (still several times slower than Qiskit at 32
   qubits in single runs).
3. The routing variance the four worse chip rows show: route the logical
   circuit with and without gathering, as with the Pauli network.

## 2026-10-29 — Pauli networks with fewer single-qubit gates, and seeded trials

**What.** `core/src/pauli_network.rs` and `core/src/passes.rs`:

- The local Cliffords that set up each CX of the network are no longer
  undone after it. The rotations still to come are read in the new frame,
  which changes none of their weights, and the frame is paid for once, by
  the final Clifford.
- Each controlled-Pauli gate is placed whichever way round needs fewer local
  Cliffords (X on `a` controlling Z on `b` is a bare CX(b, a)).
- Basis changes use √X (native on IBM-style devices) instead of H: Y to Z is
  one √X, X to Z is S then √X.
- Eight syntheses run side by side, seed 0 deterministic and seeds 1–7
  adding up to 0.05·seed of noise to each candidate's score, so that they
  break the greedy choice's near-ties differently; the cheapest after the
  pipeline is kept (as pytket's GreedyPauliSimp does with `seed` and
  `trials`). The result does not depend on the threads.
- Scoring a candidate gate applies it to the 16 pairs of letters on its two
  qubits once, instead of to every Pauli it touches: about twice as fast,
  which pays for most of the extra trials.
- The network is kept only when it needs no more two-qubit gates and no
  more gates in all than the direct compilation (it used to be kept when it
  won with a CX counted as ten gates).

**Why.** The Pauli network's single-qubit overhead was a known weakness: on
the 16-qubit Hamiltonian it saved CNOTs but left 1285 gates in all against
Qiskit's 972, and at 32 qubits it never won. Undoing each CX's basis change
nearly doubled the network's single-qubit gates, and the greedy synthesis
swung by ±10% in CNOTs with tie-breaking alone. These are fixes of our own
synthesis, verifiable end to end today, rather than a new method.

**Measured** (4-vCPU Xeon VM, `benchmarks/compilation/run.py` and
`device.py`, complete runs). Hamiltonian, two-qubit / all gates:
8 qubits 108 / 451 → 107 / 296 (Qiskit 191 / 474), 16 qubits 325 / 1285 →
313 / 792 (Qiskit 393 / 972, pytket 390 / 887); 32 unchanged at 740 / 1568.
On the chip with CX, 8 qubits 352 / 796 → 349 / 715; with CZ 353 / 1419 →
337 / 1339. No other circuit changed. Geometric means over Qiskit: 0.940×
two-qubit gates (was 0.942×), 0.882× all gates (was 0.916×). On 15 other
random Hamiltonians (6–24 qubits, not used for tuning), against 0.4.0:
0.934× the CNOTs and 0.779× the gates, worse on neither in any. Time on the
Hamiltonian, same machine: 34 / 150 / 406 ms → 36 / 169 / 449 ms at
8 / 16 / 32 qubits.

**Learned.** Tracking each wire's pending local Clifford to score how a
basis change merges with it did not beat counting local gates. Larger
noise (≥ 0.8) loses to the deterministic run. At 32 qubits the network
finds 663 CNOTs against 740, for 1598 gates in all against 1568: kept out
by the no-more-of-either rule.

**Next.**
1. Fewer single-qubit gates still in the network (the 32-qubit Hamiltonian
   is 30 gates away from being kept), e.g. by choosing the final Clifford's
   frame per qubit, or synthesizing commuting sets diagonalized at once
   (phase-polynomial synthesis of each set, as in pytket's PauliSimp with
   sets).
2. Quantum Volume speed (1.8–5× slower than Qiskit on this 4-core VM):
   cheaper two-qubit block resynthesis.
3. The few extra two-qubit gates against Qiskit on the chip (Quantum
   Volume 8, QAOA 16, QFT 16).
