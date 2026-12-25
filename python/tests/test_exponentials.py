"""Circuits of many Pauli exponentials, all to all and not measured: the
compiler may not leave their qubits permuted, and must still find the
Pauli networks (whole, or a window at a time)."""

import itertools

import numpy as np
import pytest

qiskit = pytest.importorskip("qiskit")

from qiskit import QuantumCircuit  # noqa: E402
from qiskit.circuit.library import PauliEvolutionGate  # noqa: E402
from qiskit.quantum_info import Operator, Pauli, random_statevector  # noqa: E402

from qevedo.compiler import devices  # noqa: E402
from qevedo.compiler.qiskit import compile  # noqa: E402

BASIS = ["rz", "sx", "x", "cx"]


def _label(n, letters):
    text = ["I"] * n
    for q, letter in letters.items():
        text[n - 1 - q] = letter
    return Pauli("".join(text))


def coupled_cluster(n, seed=0, doubles=None):
    """Double then single excitations of n/2 electrons in n spin orbitals,
    Jordan-Wigner strings, from the Hartree-Fock state."""
    rng = np.random.default_rng(seed)
    occupied, virtual = range(n // 2), range(n // 2, n)
    circuit = QuantumCircuit(n)
    circuit.x(list(occupied))
    rotations = []
    pairs = [
        (i, j, a, b)
        for i, j in itertools.combinations(occupied, 2)
        for a, b in itertools.combinations(virtual, 2)
    ]
    for i, j, a, b in pairs[:doubles]:
        t = rng.uniform(-0.2, 0.2)
        between = {q: "Z" for q in list(range(i + 1, j)) + list(range(a + 1, b))}
        for letters, sign in [
            ("XXXY", 1), ("XXYX", 1), ("XYXX", -1), ("YXXX", -1),
            ("YYYX", -1), ("YYXY", -1), ("YXYY", 1), ("XYYY", 1),
        ]:  # fmt: skip
            ends = dict(zip((i, j, a, b), letters))
            rotations.append((_label(n, between | ends), sign * t / 4))
    for i in occupied:
        for a in virtual:
            t = rng.uniform(-0.2, 0.2)
            between = {q: "Z" for q in range(i + 1, a)}
            rotations.append((_label(n, between | {i: "X", a: "Y"}), t))
            rotations.append((_label(n, between | {i: "Y", a: "X"}), -t))
    for pauli, angle in rotations:
        circuit.append(PauliEvolutionGate(pauli, time=angle / 2), range(n))
    return circuit, len(rotations)


def _same_unitary(a, b):
    """Equal up to one global phase, on three random states (the matrix of
    a circuit of thousands of gates takes minutes)."""
    overlaps = []
    for seed in range(3):
        start = random_statevector(2**a.num_qubits, seed=seed)
        overlaps.append(start.evolve(a).inner(start.evolve(b)))
    return all(abs(o - overlaps[0]) < 1e-7 for o in overlaps) and abs(overlaps[0]) > 1 - 1e-7


def _plain(compiled):
    out = QuantumCircuit(compiled.num_qubits)
    for item in compiled.data:
        out.append(item.operation, [compiled.find_bit(q).index for q in item.qubits])
    return out


def test_a_network_that_would_permute_is_found_again_in_place():
    # 320 rotations: the whole circuit's network is tried. Compiled
    # directly it needed 2082 CXs (Qiskit level 3: 2141); as a network, 449
    # (recorded 2026-12-23).
    circuit, rotations = coupled_cluster(8)
    assert rotations == 320
    compiled = compile(circuit, devices.all_to_all(8, BASIS))
    assert compiled.layout is None  # every qubit where it was
    assert _same_unitary(_plain(compiled), circuit.decompose(reps=3))
    assert compiled.count_ops()["cx"] <= 449


def test_many_rotations_are_synthesized_a_window_at_a_time():
    # 850 rotations, more than a whole network is tried on: the windows.
    # Qiskit's ladders need 8500 CXs, its level 3 6510; QCC 2745 (recorded
    # 2026-12-23).
    circuit, rotations = coupled_cluster(10)
    assert rotations == 850
    compiled = compile(circuit, devices.all_to_all(10, BASIS))
    assert compiled.layout is None
    assert _same_unitary(_plain(compiled), circuit.decompose(reps=3))
    assert compiled.count_ops()["cx"] <= 2745


@pytest.mark.parametrize("seed", range(4))
def test_measured_and_relabelled_results_are_no_worse(seed):
    circuit, _ = coupled_cluster(6, seed, doubles=4)
    device = devices.all_to_all(6, BASIS)
    in_place = compile(circuit, device)
    assert _same_unitary(_plain(in_place), circuit.decompose(reps=3))
    moved = compile(circuit, device, relabel_outputs=True)
    assert moved.count_ops()["cx"] <= in_place.count_ops()["cx"]
    assert Operator.from_circuit(moved).equiv(Operator(circuit.decompose(reps=3)))


def _bits_distribution(qc):
    """The distribution of ``qc``'s classical bits, every measurement final:
    the state's probabilities read through the measurements' qubit-to-bit
    map."""
    from qiskit.quantum_info import Statevector

    unmeasured = QuantumCircuit(qc.num_qubits)
    reads = {}
    for item in qc.data:
        qubits = [qc.find_bit(q).index for q in item.qubits]
        if item.operation.name == "measure":
            reads[qubits[0]] = qc.find_bit(item.clbits[0]).index
        elif item.operation.name != "barrier":
            unmeasured.append(item.operation, qubits)
    probabilities = np.abs(Statevector(unmeasured).data) ** 2
    out = np.zeros(2**qc.num_clbits)
    for index, p in enumerate(probabilities):
        out[sum(1 << c for q, c in reads.items() if index >> q & 1)] += p
    return out


@pytest.mark.parametrize("target", ["all to all", "line"])
def test_measured_circuits_get_the_networks_of_unmeasured_ones(target):
    # Measured, a circuit of Pauli exponentials is no circuit of Pauli
    # exponentials to the network: the core compiles it without its final
    # measurements and puts them back where the states end. The benchmark's
    # 8-qubit Hamiltonian kept 189 CXs measured against 101 unmeasured
    # before (2026-12-25).
    circuit, _ = coupled_cluster(6, 1, doubles=4)
    circuit = circuit.decompose(reps=3)
    measured = circuit.copy()
    measured.measure_all()
    # Bits in reverse order, so that a measurement on the wrong wire shows.
    reversed_bits = QuantumCircuit(6, 6)
    reversed_bits.compose(circuit, inplace=True)
    reversed_bits.barrier()
    reversed_bits.measure(range(6), range(5, -1, -1))
    if target == "all to all":
        device = devices.all_to_all(6, BASIS)
    else:
        device = devices.line(7, BASIS)
    plain = compile(circuit, device).count_ops()["cx"]
    for qc in (measured, reversed_bits):
        for relabel in (False, True):
            out = compile(qc, device, relabel_outputs=relabel)
            assert out.count_ops()["cx"] <= plain
            assert np.allclose(_bits_distribution(out), _bits_distribution(qc), atol=1e-7)
