"""Moving a compiled circuit to a machine's best qubits (calibration.py and
``qevedo.compiler.qiskit.compile(..., noise_aware=True)``)."""

import itertools
import math
import random

import numpy as np
import pytest

from qevedo.compiler.calibration import best_placement, good_regions, placement_cost


def _machine(seed):
    """A small machine: a ring of 7 with a chord, random gate costs, CZ one
    way only on some couplers, one coupler broken."""
    rng = random.Random(seed)
    edges = [(i, (i + 1) % 7) for i in range(7)] + [(0, 3)]
    neighbours = {p: set() for p in range(7)}
    for a, b in edges:
        neighbours[a].add(b)
        neighbours[b].add(a)
    one_way = set(rng.sample(edges, 2))
    broken = rng.choice(edges)
    table = {}
    for p in range(7):
        table[("sx", (p,))] = rng.uniform(1e-4, 1e-2)
        table[("measure", (p,))] = rng.uniform(1e-3, 1e-1)
    for a, b in edges:
        error = rng.uniform(1e-3, 5e-2)
        table[("cz", (a, b))] = error
        if (a, b) not in one_way:
            table[("cz", (b, a))] = error * rng.uniform(0.8, 1.2)
    table[("cz", broken)] = 1.0

    def cost(name, qubits):
        if name == "rz":
            return 0.0
        error = table.get((name, qubits))
        if error is None or error >= 1.0:
            return math.inf
        return -math.log1p(-error)

    return neighbours, cost


def _gates(seed, used):
    """Random gates on `used` qubits of the machine, on its couplers."""
    rng = random.Random(1000 + seed)
    pairs = [(0, 1), (1, 2), (2, 3), (0, 3), (3, 4), (4, 5), (5, 6), (6, 0)]
    pairs = [p for p in pairs if p[0] in used and p[1] in used]
    gates = []
    for _ in range(12):
        if pairs and rng.random() < 0.5:
            a, b = rng.choice(pairs)
            gates.append(("cz", (a, b) if rng.random() < 0.5 else (b, a)))
        else:
            gates.append((rng.choice(["sx", "rz"]), (rng.choice(sorted(used)),)))
    gates += [("measure", (q,)) for q in sorted(used)]
    return gates


def _brute_force(gates, cost, qubits=7):
    used = sorted({q for _, qs in gates for q in qs})
    best = None
    for image in itertools.permutations(range(qubits), len(used)):
        mapping = dict(zip(used, image))
        total = placement_cost(gates, cost, mapping)
        if best is None or total < best:
            best = total
    return best


@pytest.mark.parametrize("seed", range(40))
def test_the_search_finds_the_cheapest_placement(seed):
    neighbours, cost = _machine(seed)
    rng = random.Random(seed)
    # Connected and disconnected circuits, with lone measured qubits.
    used = set(rng.sample(range(7), rng.choice([2, 3, 4, 5])))
    gates = _gates(seed, used)
    here = placement_cost(gates, cost)
    least = _brute_force(gates, cost)
    move = best_placement(gates, neighbours, cost)
    if move is None:
        # Nothing strictly cheaper: the gates are already at the cheapest.
        assert here == pytest.approx(least, abs=1e-12) or here <= least
    else:
        assert sorted(move) == sorted({q for _, qs in gates for q in qs})
        assert len(set(move.values())) == len(move)
        assert placement_cost(gates, cost, move) == pytest.approx(least, abs=1e-12)
        assert placement_cost(gates, cost, move) < here
        for _, qs in gates:
            if len(qs) == 2:
                assert move[qs[1]] in neighbours[move[qs[0]]]


def test_the_search_moves_often_and_never_to_worse():
    """Not vacuous: most random cases move; a search stopped after one step
    keeps the gates where they are or moves them somewhere cheaper."""
    moved = 0
    for seed in range(40):
        neighbours, cost = _machine(seed)
        used = set(random.Random(seed).sample(range(7), 4))
        gates = _gates(seed, used)
        here = placement_cost(gates, cost)
        if best_placement(gates, neighbours, cost) is not None:
            moved += 1
        for limit in (1, 3, 10):
            move = best_placement(gates, neighbours, cost, step_limit=limit)
            assert move is None or placement_cost(gates, cost, move) < here
    assert moved >= 20


def test_a_circuit_at_its_best_stays():
    neighbours = {0: {1}, 1: {0, 2}, 2: {1}}
    # Qubit 2 is the worst: a circuit on 0 and 1 stays; one on 1 and 2
    # moves to 0 and 1, in an order where the gate can run.
    errors = {0: 0.01, 1: 0.01, 2: 0.2}

    def cost(name, qubits):
        if name == "cz":
            return -math.log1p(-0.01) if set(qubits) <= {0, 1, 2} else math.inf
        return -math.log1p(-errors[qubits[0]])

    assert best_placement([("cz", (0, 1)), ("measure", (0,)), ("measure", (1,))], neighbours, cost) is None
    move = best_placement([("cz", (1, 2)), ("measure", (1,)), ("measure", (2,))], neighbours, cost)
    assert set(move.values()) == {0, 1}
    assert best_placement([], neighbours, cost) is None


# --- Through the Qiskit bridge ------------------------------------------------


def _distribution(qiskit, circuit):
    """The distribution of a circuit's classical bits (final measurements),
    simulated on the qubits it uses."""
    from qiskit.quantum_info import Statevector

    used = sorted({circuit.find_bit(q).index for item in circuit.data for q in item.qubits})
    small = {q: i for i, q in enumerate(used)}
    body = qiskit.QuantumCircuit(len(used))
    measured = {}
    for item in circuit.data:
        qs = [small[circuit.find_bit(q).index] for q in item.qubits]
        if item.operation.name == "measure":
            measured[circuit.find_bit(item.clbits[0]).index] = qs[0]
        elif item.operation.name != "barrier":
            body.append(item.operation, qs)
    out = {}
    for bits, p in Statevector(body).probabilities_dict().items():
        key = "".join(bits[len(used) - 1 - measured[c]] for c in sorted(measured))
        out[key] = out.get(key, 0.0) + p
    return out


def _log_success(circuit, target):
    total = 0.0
    for item in circuit.data:
        if item.operation.name == "barrier":
            continue
        qs = tuple(circuit.find_bit(q).index for q in item.qubits)
        assert target.instruction_supported(item.operation.name, qs)
        error = target[item.operation.name][qs].error or 0.0
        assert error < 1.0
        total += math.log(1.0 - error)
    return total


def _relabelled(a, b):
    """Whether b is a, gate for gate, on other qubits (one-to-one)."""
    if len(a.data) != len(b.data):
        return False
    mapping = {}
    for x, y in zip(a.data, b.data):
        if x.operation != y.operation or x.clbits != y.clbits:
            return False
        for p, q in zip(x.qubits, y.qubits):
            if mapping.setdefault(a.find_bit(p).index, b.find_bit(q).index) != b.find_bit(q).index:
                return False
    return len(set(mapping.values())) == len(mapping)


def test_compile_moves_to_better_qubits_and_keeps_the_counts():
    qiskit = pytest.importorskip("qiskit")
    from qiskit.circuit.random import random_circuit
    from qiskit.providers.fake_provider import GenericBackendV2
    from qiskit.transpiler import CouplingMap, InstructionProperties

    from qevedo.compiler.qiskit import compile

    backend = GenericBackendV2(
        10, ["cz", "rz", "sx", "x"], coupling_map=CouplingMap.from_hexagonal_lattice(1, 2), seed=4
    )
    target = backend.target
    # The qubits QCC's layout would pick first are made bad.
    for p in range(target.num_qubits):
        target.update_instruction_properties("measure", (p,), InstructionProperties(error=0.002))
    better = 0
    for seed in range(6):
        circuit = random_circuit(5, 5, max_operands=2, measure=True, seed=seed)
        in_place = compile(circuit, backend, noise_aware=False)
        used = {in_place.find_bit(q).index for item in in_place.data for q in item.qubits}
        for p in used:
            target.update_instruction_properties("sx", (p,), InstructionProperties(error=0.05))
        in_place = compile(circuit, backend, noise_aware=False)
        out = compile(circuit, backend, regions=0)
        assert _relabelled(in_place, out)
        assert _log_success(out, target) >= _log_success(in_place, target)
        better += _log_success(out, target) > _log_success(in_place, target) + 1e-9
        got, want = _distribution(qiskit, out), _distribution(qiskit, circuit)
        for key in set(got) | set(want):
            assert got.get(key, 0) == pytest.approx(want.get(key, 0), abs=1e-7)
        for p in used:
            target.update_instruction_properties("sx", (p,), InstructionProperties(error=0.0002))
    assert better >= 5


def test_the_moved_layout_still_reads_observables():
    qiskit = pytest.importorskip("qiskit")
    from qiskit.circuit.random import random_circuit
    from qiskit.providers.fake_provider import GenericBackendV2
    from qiskit.quantum_info import SparsePauliOp, Statevector
    from qiskit.transpiler import CouplingMap

    from qevedo.compiler.qiskit import compile

    backend = GenericBackendV2(
        10, ["cz", "rz", "sx", "x"], coupling_map=CouplingMap.from_ring(10), seed=11
    )
    moved = 0
    for seed in range(5):
        circuit = random_circuit(5, 5, max_operands=2, seed=200 + seed)
        out = compile(circuit, backend, regions=0)
        moved += not _relabelled(compile(circuit, backend, noise_aware=False), out) or (
            out.layout.initial_index_layout()
            != compile(circuit, backend, noise_aware=False).layout.initial_index_layout()
        )
        observable = SparsePauliOp.from_list([("ZIIXY", 0.7), ("IZZII", -1.1), ("XXIIZ", 0.4)])
        expected = Statevector(circuit).expectation_value(observable)
        assert Statevector(out).expectation_value(observable.apply_layout(out.layout)) == (
            pytest.approx(expected, abs=1e-7)
        )
    assert moved >= 3


def test_compile_on_ibm_snapshots_is_never_less_likely_to_succeed():
    fake = pytest.importorskip("qiskit_ibm_runtime.fake_provider")
    import qiskit
    from qiskit.circuit.random import random_circuit

    from qevedo.compiler.qiskit import compile

    better = 0
    for snapshot in ("FakeFez", "FakeTorino", "FakeSherbrooke"):
        backend = getattr(fake, snapshot)()
        for seed in range(3):
            circuit = random_circuit(6, 6, max_operands=2, measure=True, seed=50 + seed)
            in_place = compile(circuit, backend, noise_aware=False)
            out = compile(circuit, backend, regions=0)
            assert _relabelled(in_place, out)
            before, after = _log_success(in_place, backend.target), _log_success(out, backend.target)
            assert after >= before
            better += after > before
            got, want = _distribution(qiskit, out), _distribution(qiskit, circuit)
            for key in set(got) | set(want):
                assert got.get(key, 0) == pytest.approx(want.get(key, 0), abs=1e-7)
    assert better >= 6


def test_devices_without_calibration_are_left_alone():
    qiskit = pytest.importorskip("qiskit")
    from qiskit.circuit.random import random_circuit
    from qiskit.transpiler import CouplingMap, Target

    from qevedo.compiler import devices
    from qevedo.compiler.qiskit import compile

    circuit = random_circuit(4, 4, max_operands=2, measure=True, seed=3)
    for target in (devices.line(6), "ibm_fez"):
        a = compile(circuit, target)
        b = compile(circuit, target, noise_aware=False)
        assert a == b
    bare = Target.from_configuration(
        ["rz", "sx", "x", "cz"], num_qubits=6, coupling_map=CouplingMap.from_line(6)
    )
    assert compile(circuit, bare) == compile(circuit, bare, noise_aware=False)
    assert np is not None and qiskit is not None


# --- Regions: where else the circuit is compiled ------------------------------


def _grid(rows, columns):
    neighbours = {p: set() for p in range(rows * columns)}
    for r in range(rows):
        for c in range(columns):
            p = r * columns + c
            if c + 1 < columns:
                neighbours[p].add(p + 1)
                neighbours[p + 1].add(p)
            if r + 1 < rows:
                neighbours[p].add(p + columns)
                neighbours[p + columns].add(p)
    return neighbours


def _connected(region, neighbours):
    region = set(region)
    seen, stack = {min(region)}, [min(region)]
    while stack:
        for other in neighbours[stack.pop()] & region:
            if other not in seen:
                seen.add(other)
                stack.append(other)
    return seen == region


@pytest.mark.parametrize("seed", range(20))
def test_regions_are_connected_distinct_and_avoid_what_cannot_run(seed):
    rng = random.Random(seed)
    neighbours = _grid(4, 5)
    qubit_cost = {p: rng.uniform(0.001, 0.05) for p in neighbours}
    coupler_cost = {
        frozenset((a, b)): rng.uniform(0.002, 0.08) for a in neighbours for b in neighbours[a] if a < b
    }
    dead = rng.choice(sorted(neighbours))
    qubit_cost[dead] = math.inf
    cut = rng.choice(sorted(coupler_cost, key=sorted))
    coupler_cost[cut] = math.inf
    size = rng.choice([2, 4, 6, 9])
    found = good_regions(neighbours, qubit_cost, coupler_cost, size, 5)
    assert 1 <= len(found) <= 5
    assert len({tuple(r) for r in found}) == len(found)
    for region in found:
        assert len(region) == size and region == sorted(region)
        assert dead not in region
        # Connected through couplers that can run.
        usable = {
            p: {r for r in neighbours[p] if math.isfinite(coupler_cost[frozenset((p, r))])}
            for p in neighbours
        }
        assert _connected(region, usable)
    assert good_regions(neighbours, qubit_cost, coupler_cost, size, 0) == []


def test_the_best_region_is_where_the_good_qubits_are():
    # A line of 10: qubits 6..9 good, the rest poor.
    neighbours = {p: {q for q in (p - 1, p + 1) if 0 <= q < 10} for p in range(10)}
    qubit_cost = {p: 0.001 if p >= 6 else 0.05 for p in range(10)}
    coupler_cost = {frozenset((p, p + 1)): 0.002 if p >= 6 else 0.03 for p in range(9)}
    assert good_regions(neighbours, qubit_cost, coupler_cost, 4, 1) == [[6, 7, 8, 9]]
    # Five qubits: the good four and the cheaper way into them.
    assert good_regions(neighbours, qubit_cost, coupler_cost, 5, 1) == [[5, 6, 7, 8, 9]]
    # More qubits than there are: nothing.
    assert good_regions(neighbours, qubit_cost, coupler_cost, 11, 1) == []
    # A broken coupler splits the line: no region crosses it.
    coupler_cost[frozenset((3, 4))] = math.inf
    assert good_regions(neighbours, qubit_cost, coupler_cost, 7, 1) == []
    for region in good_regions(neighbours, qubit_cost, coupler_cost, 3, 10):
        assert set(region) <= set(range(4)) or set(region) <= set(range(4, 10))


def test_compile_on_a_region_beats_the_move_where_the_wiring_is_poor():
    qiskit = pytest.importorskip("qiskit")
    from qiskit.circuit.random import random_circuit
    from qiskit.providers.fake_provider import GenericBackendV2
    from qiskit.transpiler import CouplingMap, InstructionProperties

    from qevedo.compiler.qiskit import compile

    # A 4 x 4 grid with one good corner of 6 qubits; everything else poor.
    coupling = CouplingMap.from_grid(4, 4)
    backend = GenericBackendV2(16, ["cz", "rz", "sx", "x"], coupling_map=coupling, seed=7)
    target = backend.target
    good = {0, 1, 2, 4, 5, 6}
    for p in range(16):
        error = 1e-4 if p in good else 2e-2
        target.update_instruction_properties("sx", (p,), InstructionProperties(error=error))
        target.update_instruction_properties("measure", (p,), InstructionProperties(error=error))
    for a, b in coupling.get_edges():
        error = 1e-3 if a in good and b in good else 5e-2
        target.update_instruction_properties("cz", (a, b), InstructionProperties(error=error))
    better = 0
    for seed in range(4):
        circuit = random_circuit(5, 6, max_operands=2, measure=True, seed=300 + seed)
        moved = compile(circuit, backend, regions=0)
        out = compile(circuit, backend)
        assert _log_success(out, target) >= _log_success(moved, target)
        better += _log_success(out, target) > _log_success(moved, target) + 1e-9
        used = {out.find_bit(q).index for item in out.data for q in item.qubits}
        assert len(used & good) >= 5
        got, want = _distribution(qiskit, out), _distribution(qiskit, circuit)
        for key in set(got) | set(want):
            assert got.get(key, 0) == pytest.approx(want.get(key, 0), abs=1e-7)
    assert better >= 2


def test_regions_keep_observables_and_never_lose_on_ibm_snapshots():
    fake = pytest.importorskip("qiskit_ibm_runtime.fake_provider")
    import qiskit
    from qiskit.circuit.random import random_circuit
    from qiskit.quantum_info import SparsePauliOp, Statevector

    from qevedo.compiler.qiskit import compile

    better = 0
    for snapshot in ("FakeTorino", "FakeSherbrooke"):
        backend = getattr(fake, snapshot)()
        for seed in range(3):
            circuit = random_circuit(5, 5, max_operands=2, measure=True, seed=70 + seed)
            moved = compile(circuit, backend, regions=0)
            out = compile(circuit, backend)
            before, after = _log_success(moved, backend.target), _log_success(out, backend.target)
            assert after >= before
            better += after > before
            got, want = _distribution(qiskit, out), _distribution(qiskit, circuit)
            for key in set(got) | set(want):
                assert got.get(key, 0) == pytest.approx(want.get(key, 0), abs=1e-7)
        # Unmeasured: the layout still moves an observable to the right qubits.
        circuit = random_circuit(5, 4, max_operands=2, seed=90)
        out = compile(circuit, backend)
        used = sorted({out.find_bit(q).index for item in out.data for q in item.qubits})
        observable = SparsePauliOp.from_list([("ZIIXY", 0.7), ("IZZII", -1.1), ("XXIIZ", 0.4)])
        expected = Statevector(circuit).expectation_value(observable)
        moved_observable = observable.apply_layout(out.layout)
        # Simulate on the qubits used and the observable's, not all 133.
        acted = {
            i
            for label in moved_observable.paulis
            for i, c in enumerate(reversed(label.to_label()))
            if c != "I"
        }
        keep = sorted(set(used) | acted)
        small = {p: i for i, p in enumerate(keep)}
        body = qiskit.QuantumCircuit(len(keep))
        for item in out.data:
            if item.operation.name != "barrier":
                body.append(item.operation, [small[out.find_bit(q).index] for q in item.qubits])
        reduced = SparsePauliOp.from_list(
            [
                ("".join(label.to_label()[::-1][p] for p in keep)[::-1], coeff)
                for label, coeff in zip(moved_observable.paulis, moved_observable.coeffs)
            ]
        )
        assert Statevector(body).expectation_value(reduced) == pytest.approx(expected, abs=1e-7)
    assert better >= 3


def test_regions_zero_is_the_move_alone():
    pytest.importorskip("qiskit")
    from qiskit.circuit.random import random_circuit
    from qiskit.providers.fake_provider import GenericBackendV2
    from qiskit.transpiler import CouplingMap

    from qevedo.compiler.qiskit import compile

    backend = GenericBackendV2(
        12, ["cz", "rz", "sx", "x"], coupling_map=CouplingMap.from_ring(12), seed=5
    )
    circuit = random_circuit(4, 5, max_operands=2, measure=True, seed=8)
    assert _relabelled(compile(circuit, backend, noise_aware=False), compile(circuit, backend, regions=0))
