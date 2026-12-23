"""Idea: Pauli rotations rewritten with what is known about the state.

    python benchmarks/ideas/stabilizer_aware.py

A circuit that starts from |0...0> (or any stabilizer state) keeps, for a
while, Pauli operators S with S|psi> = |psi>. While it does:

- a rotation exp(-i t/2 P) with P = +-S for a known S is a global phase,
  and is dropped;
- any other rotation acts on the state as exp(-i t/2 P S) for every known
  S that commutes with P, so the compiler may pick the product of lowest
  weight;
- after a rotation about P, the known operators that commute with P are
  still known (they commute with the gate); one generator at most is lost.
  A rotation by a multiple of pi/2 is a Clifford gate and loses nothing.

Nothing here needs a simulation: the bookkeeping is a table of Pauli
strings. This script applies it to lists of rotations (the first Trotter
step of the benchmark's random Hamiltonian, a unitary coupled-cluster
ansatz under the Jordan-Wigner mapping on the Hartree-Fock state, a
Heisenberg chain from the Neel state, QAOA on a ring), checks that the
rewritten list prepares the same state, compiles both lists with QCC and
writes results/stabilizer_aware.csv. A measurement of what there is to
gain, not the implementation.
"""

from __future__ import annotations

import csv
import itertools
import sys
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit.library import PauliEvolutionGate
from qiskit.quantum_info import Clifford, Pauli, Statevector
from qiskit.transpiler import CouplingMap

from qevedo.compiler import devices
from qevedo.compiler.qiskit import compile as qcc_compile

HERE = Path(__file__).parent
BASIS = ["rz", "sx", "x", "cx"]

Rotation = tuple[Pauli, float]  # exp(-i angle/2 P)


# --- the bookkeeping -------------------------------------------------------


def bits(p: Pauli) -> int:
    """The string without its sign, as one integer (x bits, then z bits)."""
    n = p.num_qubits
    x = int("".join("1" if b else "0" for b in p.x[::-1]), 2)
    z = int("".join("1" if b else "0" for b in p.z[::-1]), 2)
    return x << n | z


def weight(code: int, n: int) -> int:
    return ((code >> n) | (code & ((1 << n) - 1))).bit_count()


def sign_of(p: Pauli) -> int:
    """+1 or -1 for a Hermitian Pauli (Qiskit keeps a phase i^k Y-aware)."""
    label = p.to_label()
    assert not label.startswith(("i", "-i")), label
    return -1 if label.startswith("-") else 1


def unsigned(p: Pauli) -> Pauli:
    return Pauli(p.to_label().lstrip("-"))


def times(a: Pauli, b: Pauli) -> Pauli:
    return a.dot(b)


def in_group(p: Pauli, group: list[Pauli]) -> int:
    """+1 or -1 when +-p is a product of the generators, else 0."""
    n = p.num_qubits
    # Gaussian elimination over the strings, carrying the products.
    rows = [(bits(g), g) for g in group]
    code, product = bits(p), Pauli("I" * n)
    pivots: list[tuple[int, int, Pauli]] = []
    for row_code, row in rows:
        for pivot, pivot_code, pivot_row in pivots:
            if row_code >> pivot & 1:
                row_code ^= pivot_code
                row = times(row, pivot_row)
        if row_code:
            pivots.append((row_code.bit_length() - 1, row_code, row))
    for pivot, pivot_code, pivot_row in pivots:
        if code >> pivot & 1:
            code ^= pivot_code
            product = times(product, pivot_row)
    if code:
        return 0
    # product is +-p.
    return sign_of(product) * sign_of(p)


def commuting_part(p: Pauli, group: list[Pauli]) -> list[Pauli]:
    """Generators of the subgroup that commutes with p."""
    anti = [g for g in group if g.anticommutes(p)]
    keep = [g for g in group if not g.anticommutes(p)]
    if anti:
        first = anti[0]
        keep += [times(g, first) for g in anti[1:]]
    return keep


def lightest(p: Pauli, group: list[Pauli]) -> Pauli:
    """The product of p with an element of the group (all of it commuting
    with p) of lowest weight: every subset tried, in Gray code order."""
    n = p.num_qubits
    codes = [bits(g) for g in group]
    code = bits(p)
    best, best_mask = weight(code, n), 0
    mask = 0
    for i in range(1, 1 << len(codes)):
        flip = (i & -i).bit_length() - 1
        mask ^= 1 << flip
        code ^= codes[flip]
        w = weight(code, n)
        if w < best:
            best, best_mask = w, mask
    out = p
    for i, g in enumerate(group):
        if best_mask >> i & 1:
            out = times(out, g)
    return out


def rewrite(prep: QuantumCircuit, rotations: list[Rotation]):
    """(new rotations, dropped, generators left at the end)."""
    n = prep.num_qubits
    clifford = Clifford(prep)
    group = [Pauli(label) for label in clifford.to_labels(mode="S")]
    out: list[Rotation] = []
    dropped = 0
    for p, angle in rotations:
        if in_group(p, group):
            dropped += 1
            continue
        commuting = commuting_part(p, group)
        q = lightest(p, commuting)
        out.append((unsigned(q), angle * sign_of(q)))
        quarter = angle / (np.pi / 2)
        if abs(quarter - round(quarter)) < 1e-12:
            # A Clifford gate: carry every generator through it.
            k = round(quarter) % 4
            moved = []
            for g in group:
                if not g.anticommutes(p) or k == 0:
                    moved.append(g)
                elif k == 2:
                    moved.append(-g)
                else:
                    # (cos - i sin P) g, with sin = +-1.
                    moved.append((-1j if k == 1 else 1j) * times(p, g))
            group = moved
        else:
            group = commuting
    return out, dropped, len(group)


# --- circuits ----------------------------------------------------------------


def circuit(prep: QuantumCircuit, rotations: list[Rotation]) -> QuantumCircuit:
    qc = prep.copy()
    for p, angle in rotations:
        qc.append(PauliEvolutionGate(p, time=angle / 2), range(qc.num_qubits))
    return qc


def label(n: int, letters: dict[int, str]) -> Pauli:
    text = ["I"] * n
    for q, letter in letters.items():
        text[n - 1 - q] = letter
    return Pauli("".join(text))


def random_hamiltonian(n: int):
    """The benchmark's `hamiltonian` family, as a list."""
    rng = np.random.default_rng(2000 + n)
    rotations = []
    labels = []
    for _ in range(4 * n):
        qubits = rng.choice(n, rng.integers(2, min(n, 6) + 1), replace=False)
        text = ["I"] * n
        for q in qubits:
            text[q] = "XYZ"[rng.integers(3)]
        labels.append("".join(text))
    for text, c in zip(labels, rng.uniform(-1, 1, len(labels))):
        rotations.append((Pauli(text), 2 * 0.3 * c))
    return QuantumCircuit(n), rotations


def coupled_cluster(n: int):
    """Singles and doubles from the Hartree-Fock state of n/2 electrons in
    n spin orbitals, Jordan-Wigner strings, random amplitudes."""
    rng = np.random.default_rng(3000 + n)
    occupied, virtual = range(n // 2), range(n // 2, n)
    prep = QuantumCircuit(n)
    prep.x(list(occupied))
    rotations = []
    for i, j in itertools.combinations(occupied, 2):
        for a, b in itertools.combinations(virtual, 2):
            t = rng.uniform(-0.2, 0.2)
            between = {q: "Z" for q in list(range(i + 1, j)) + list(range(a + 1, b))}
            for letters, sign in [
                ("XXXY", 1), ("XXYX", 1), ("XYXX", -1), ("YXXX", -1),
                ("YYYX", -1), ("YYXY", -1), ("YXYY", 1), ("XYYY", 1),
            ]:  # fmt: skip
                ends = dict(zip((i, j, a, b), letters))
                rotations.append((label(n, between | ends), sign * t / 4))
    for i in occupied:
        for a in virtual:
            t = rng.uniform(-0.2, 0.2)
            between = {q: "Z" for q in range(i + 1, a)}
            rotations.append((label(n, between | {i: "X", a: "Y"}), t))
            rotations.append((label(n, between | {i: "Y", a: "X"}), -t))
    return prep, rotations


def heisenberg(n: int, steps: int = 4):
    prep = QuantumCircuit(n)
    prep.x(list(range(1, n, 2)))
    rotations = []
    for _ in range(steps):
        for start in (0, 1):
            for q in range(start, n - 1, 2):
                for letter in "XYZ":
                    rotations.append((label(n, {q: letter, q + 1: letter}), 0.2))
    return prep, rotations


def qaoa(n: int, layers: int = 2):
    rng = np.random.default_rng(4000 + n)
    prep = QuantumCircuit(n)
    prep.h(range(n))
    rotations = []
    for _ in range(layers):
        gamma, beta = rng.uniform(0.1, 1.0, 2)
        for q in range(n):
            rotations.append((label(n, {q: "Z", (q + 1) % n: "Z"}), gamma))
        for q in range(n):
            rotations.append((label(n, {q: "X"}), beta))
    return prep, rotations


FAMILIES = {
    "random_hamiltonian": random_hamiltonian,
    "coupled_cluster": coupled_cluster,
    "heisenberg": heisenberg,
    "qaoa": qaoa,
}


def same_state(a: QuantumCircuit, b: QuantumCircuit) -> bool:
    # Decomposed first: a rotation's matrix exponential is slow.
    a, b = a.decompose(reps=3), b.decompose(reps=3)
    return abs(Statevector(a).inner(Statevector(b))) > 1 - 1e-9


def flat(compiled: QuantumCircuit) -> QuantumCircuit:
    out = QuantumCircuit(compiled.num_qubits)
    for item in compiled.data:
        out.append(item.operation, [compiled.find_bit(q).index for q in item.qubits])
    return out


def main() -> None:
    edges = sorted({tuple(sorted(e)) for e in CouplingMap.from_heavy_hex(3).get_edges()})
    chip = devices.DeviceSpec("heavy_hex_19", "coupling_graph", 19, edges, set(BASIS))
    rows = []
    for family, sizes in [
        ("random_hamiltonian", (8, 16)),
        ("coupled_cluster", (8, 12)),
        ("heisenberg", (8, 16)),
        ("qaoa", (8, 16)),
    ]:
        for n in sizes:
            prep, rotations = FAMILIES[family](n)
            new, dropped, left = rewrite(prep, rotations)
            before, after = circuit(prep, rotations), circuit(prep, new)
            assert same_state(before, after), (family, n)
            row = {
                "family": family,
                "qubits": n,
                "rotations": len(rotations),
                "dropped": dropped,
                "known_at_end": left,
                "weight": sum(weight(bits(p), n) for p, _ in rotations),
                "weight_aware": sum(weight(bits(p), n) for p, _ in new),
            }
            for name, device in [("all", devices.all_to_all(n, BASIS)), ("chip", chip)]:
                a = qcc_compile(before, device)
                b = qcc_compile(after, device)
                if name == "all":
                    assert same_state(flat(b), before), (family, n)
                row[f"{name}_cx"] = a.count_ops().get("cx", 0)
                row[f"{name}_cx_aware"] = b.count_ops().get("cx", 0)
            rows.append(row)
            print(row, flush=True)
    with (HERE / "results" / "stabilizer_aware.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for name in ("all", "chip"):
        a = sum(r[f"{name}_cx"] for r in rows)
        b = sum(r[f"{name}_cx_aware"] for r in rows)
        print(f"{name}: {a} -> {b} CXs ({b / a:.3f}x)")


if __name__ == "__main__":
    main()
