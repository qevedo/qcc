"""Compiling for real machines: the device catalogue and the Qiskit bridge."""

import numpy as np
import pytest

from qevedo.compiler import CompileOptions, compile_source, get_device, list_devices
from qevedo.compiler import devices
from qevedo.compiler.cli import main

PROGRAM = """OPENQASM 2.0;
include "qelib1.inc";
qreg q[4];
creg c[4];
h q[0];
cx q[0], q[3];
ccx q[0], q[1], q[2];
rzz(0.3) q[3], q[1];
measure q -> c;
"""


def test_every_shipped_device_loads_and_is_consistent():
    names = list_devices()
    assert {"ibm_fez", "ibm_torino", "ibm_sherbrooke", "ionq_forte", "quantinuum_h2"} <= set(names)
    for name in names:
        device = get_device(name)
        assert device.name.startswith(name)
        assert device.qubits > 0 and device.native_gates
        assert len(set(device.edges)) == len(device.edges)
        for a, b in device.edges:
            assert 0 <= a < device.qubits and 0 <= b < device.qubits and a != b


def test_unknown_devices_and_paths_are_refused():
    with pytest.raises(KeyError, match="ibm_fez"):
        get_device("ibm_nowhere")
    with pytest.raises(KeyError):
        get_device("../profiles/ibm_fez")


def test_layouts():
    assert devices.line(4).edges == [(0, 1), (1, 2), (2, 3)]
    assert sorted(devices.ring(4).edges) == [(0, 1), (0, 3), (1, 2), (2, 3)]
    assert devices.ring(2).edges == [(0, 1)]
    assert sorted(devices.grid(2, 3).edges) == [
        (0, 1), (0, 3), (1, 2), (1, 4), (2, 5), (3, 4), (4, 5),
    ]  # fmt: skip
    assert len(devices.all_to_all(5).edges) == 10
    # One row is a line; two rows of four share one bridge, under column 3.
    assert devices.heavy_hex(1, 4).edges == [(0, 1), (1, 2), (2, 3)]
    assert devices.heavy_hex(2, 4).edges == [
        (0, 1), (1, 2), (2, 3), (3, 4), (4, 8), (5, 6), (6, 7), (7, 8),
    ]  # fmt: skip
    with pytest.raises(ValueError):
        devices.heavy_hex(0, 4)


def test_layouts_are_the_real_machines():
    # IBM's Heron r2 and r3 processors, and Nighthawk's square lattice.
    heron = sorted(devices.heavy_hex(8, 16).edges)
    for name in ["ibm_fez", "ibm_marrakesh", "ibm_kingston", "ibm_pittsburgh"]:
        device = get_device(name)
        assert device.qubits == 156 and sorted(device.edges) == heron
    assert sorted(get_device("ibm_miami").edges) == sorted(devices.grid(12, 10).edges)


@pytest.mark.parametrize("name", ["ibm_fez", "ibm_sherbrooke", "ionq_forte", "quantinuum_helios"])
def test_compiles_for_shipped_devices(name):
    device = get_device(name)
    out = compile_source(PROGRAM, CompileOptions(device=device))
    allowed = set(device.edges)
    if not device.directed_edges:
        allowed |= {(b, a) for a, b in device.edges}
    for inst in out.instructions:
        assert inst.name in device.native_gates | {"measure"}
        if len(inst.qubits) == 2:
            assert (inst.qubits[0].index, inst.qubits[1].index) in allowed
    assert out.gate_counts()["measure"] == 4


def test_cli_takes_device_names(tmp_path, capsys):
    source = tmp_path / "in.qasm"
    source.write_text(PROGRAM)
    target = tmp_path / "out.qasm"
    assert main(["compile", str(source), "-o", str(target), "--device", "ibm_torino"]) == 0
    assert "cz" in target.read_text()
    assert main(["compile", str(source), "-o", str(target), "--device", "ibm_nowhere"]) == 1
    assert "ibm_fez" in capsys.readouterr().err
    assert main(["devices"]) == 0
    listing = capsys.readouterr().out
    assert "ibm_fez" in listing and "156" in listing and "Quantinuum" in listing


# --- Qiskit -----------------------------------------------------------------


def _random_circuit(qiskit, n, seed, measure=False):
    from qiskit.circuit.random import random_circuit

    return random_circuit(n, 6, max_operands=3, measure=measure, seed=seed)


def _same_unitary(a, b):
    """Whether two operators are equal up to a global phase."""
    a, b = np.asarray(a), np.asarray(b)
    overlap = abs(np.vdot(a, b)) / a.shape[0]
    return overlap > 1 - 1e-7


def _distribution(circuit):
    """The exact distribution of a circuit's classical bits (as a string,
    bit 0 first), following every measurement's two outcomes."""
    from qiskit.quantum_info import Statevector

    branches = [(1.0, Statevector.from_int(0, 2**circuit.num_qubits), {})]
    for item in circuit.data:
        wires = [circuit.find_bit(q).index for q in item.qubits]
        if item.operation.name != "measure":
            branches = [(p, state.evolve(item.operation, wires), bits) for p, state, bits in branches]
            continue
        clbit = circuit.find_bit(item.clbits[0]).index
        split = []
        for p, state, bits in branches:
            zero, one = state.probabilities(wires)
            for outcome, chance in ((0, zero), (1, one)):
                if chance < 1e-12:
                    continue
                data = state.data.copy()
                data[(np.arange(data.size) >> wires[0] & 1) != outcome] = 0
                after = Statevector(data / np.sqrt(chance))
                split.append((p * chance, after, {**bits, clbit: outcome}))
        branches = split
    out = {}
    for p, _, bits in branches:
        key = "".join(str(bits.get(c, 0)) for c in range(circuit.num_clbits))
        out[key] = out.get(key, 0.0) + p
    return out


@pytest.mark.parametrize("seed", range(6))
@pytest.mark.parametrize(
    "shape", ["line", "ring", "grid", "directed", "ions", "full", "iqm", "phased"]
)
def test_compile_keeps_the_unitary(shape, seed):
    qiskit = pytest.importorskip("qiskit")
    from qiskit.quantum_info import Operator

    from qevedo.compiler.qiskit import compile

    device = {
        "line": devices.line(5),
        "ring": devices.ring(6, ["rz", "sx", "x", "cz"]),
        "grid": devices.grid(2, 3, ["rz", "rx", "rzz"]),
        "directed": devices.line(5, ["rz", "sx", "x", "ecr"]),
        "ions": devices.all_to_all(4, ["rz", "sx", "x", "rzz"]),
        "full": devices.heavy_hex(2, 4),
        # IQM's gates (phased X rotations and CZ), and the same with rz.
        "iqm": devices.grid(2, 3, ["r", "cz"]),
        "phased": devices.ring(5, ["rz", "r", "cz"]),
    }[shape]
    if shape == "directed":
        device.directed_edges = True
    circuit = _random_circuit(qiskit, 4, seed)
    out = compile(circuit, device, relabel_outputs=seed % 2 == 1)
    assert out.num_qubits == device.qubits
    assert set(out.count_ops()) <= device.native_gates
    # Qiskit undoes the layout: the compiled circuit, read on the input's
    # qubits (and the machine's spare ones, untouched), is the input.
    padded = qiskit.QuantumCircuit(device.qubits)
    padded.compose(circuit, range(4), inplace=True)
    assert _same_unitary(Operator.from_circuit(out).data, Operator(padded).data)


def test_compile_reports_the_layout_for_observables():
    qiskit = pytest.importorskip("qiskit")
    from qiskit.quantum_info import SparsePauliOp, Statevector

    from qevedo.compiler.qiskit import compile

    device = devices.heavy_hex(2, 8)
    for seed in range(5):
        circuit = _random_circuit(qiskit, 5, 100 + seed)
        out = compile(circuit, device)
        observable = SparsePauliOp.from_list([("ZIIXY", 0.7), ("IZZII", -1.1), ("XXIIZ", 0.4)])
        expected = Statevector(circuit).expectation_value(observable)
        moved = observable.apply_layout(out.layout)
        assert moved.num_qubits == device.qubits
        assert Statevector(out).expectation_value(moved) == pytest.approx(expected, abs=1e-7)


def test_compile_keeps_classical_registers_and_counts():
    qiskit = pytest.importorskip("qiskit")
    from qiskit.quantum_info import Statevector

    from qevedo.compiler.qiskit import compile

    a, b = qiskit.QuantumRegister(2, "a"), qiskit.QuantumRegister(2, "b")
    lo, hi = qiskit.ClassicalRegister(3, "lo"), qiskit.ClassicalRegister(1, "hi")
    circuit = qiskit.QuantumCircuit(a, b, lo, hi)
    circuit.h(a[0])
    circuit.cx(a[0], b[1])
    circuit.ry(0.7, a[1])
    circuit.cswap(a[0], a[1], b[0])
    unmeasured = circuit.copy()
    circuit.measure(a[0], hi[0])
    circuit.measure(b, lo[:2])
    circuit.measure(a[1], lo[2])
    for target in ["ibm_torino", devices.all_to_all(4), devices.line(6), devices.grid(2, 3)]:
        out = compile(circuit, target)
        assert [r.name for r in out.cregs] == ["lo", "hi"]
        assert out.count_ops()["measure"] == 4
        if out.num_qubits <= 20:
            got, want = _distribution(out), _distribution(circuit)
            assert len(want) > 2
            for key in set(got) | set(want):
                assert got.get(key, 0) == pytest.approx(want.get(key, 0), abs=1e-7)


def test_device_from_backend():
    qiskit = pytest.importorskip("qiskit")
    from qiskit.providers.fake_provider import GenericBackendV2
    from qiskit.transpiler import CouplingMap, Target

    from qevedo.compiler.qiskit import device_from_backend

    both = GenericBackendV2(5, ["cz", "rz", "sx", "x", "id"], coupling_map=CouplingMap.from_ring(5))
    device = device_from_backend(both, name="ring")
    assert device.name == "ring" and device.qubits == 5 and not device.directed_edges
    assert device.native_gates == {"cz", "rz", "sx", "x"}
    assert device.edges == [(0, 1), (0, 4), (1, 2), (2, 3), (3, 4)]

    one_way = GenericBackendV2(
        3, ["ecr", "rz", "sx", "x"], coupling_map=CouplingMap([(1, 0), (1, 2)])
    )
    device = device_from_backend(one_way)
    assert device.directed_edges and device.edges == [(1, 0), (1, 2)]

    ions = Target.from_configuration(["rz", "rx", "rzz"], num_qubits=4)
    device = device_from_backend(ions)
    assert device.topology == "all_to_all" and len(device.edges) == 6

    # IQM's gate set: phased X rotations and CZ.
    assert device_from_backend(GenericBackendV2(3, ["cz", "r"])).native_gates == {"cz", "r"}
    with pytest.raises(ValueError, match="single-qubit"):
        device_from_backend(GenericBackendV2(3, ["cz", "rz", "x"]))
    with pytest.raises(ValueError, match="two-qubit"):
        device_from_backend(GenericBackendV2(3, ["rz", "sx", "x", "cs"]))
    assert qiskit is not None


def test_compile_for_a_backend_gives_a_circuit_it_accepts():
    qiskit = pytest.importorskip("qiskit")
    from qiskit.providers.fake_provider import GenericBackendV2
    from qiskit.transpiler import CouplingMap

    from qevedo.compiler.qiskit import compile

    backend = GenericBackendV2(
        7, ["cz", "rz", "sx", "x"], coupling_map=CouplingMap.from_line(7), seed=1
    )
    circuit = _random_circuit(qiskit, 5, 7, measure=True)
    out = compile(circuit, backend)
    for item in out.data:
        wires = tuple(out.find_bit(q).index for q in item.qubits)
        assert backend.target.instruction_supported(item.operation.name, wires)
    got, want = _distribution(out), _distribution(circuit)
    for key in set(got) | set(want):
        assert got.get(key, 0) == pytest.approx(want.get(key, 0), abs=1e-7)


def test_compile_for_a_phased_x_backend():
    # A machine whose only single-qubit gate is r(θ, φ), as IQM's are.
    qiskit = pytest.importorskip("qiskit")
    from qiskit.providers.fake_provider import GenericBackendV2
    from qiskit.transpiler import CouplingMap

    from qevedo.compiler.qiskit import compile

    backend = GenericBackendV2(6, ["cz", "r"], coupling_map=CouplingMap.from_ring(6), seed=2)
    for seed in range(4):
        circuit = _random_circuit(qiskit, 5, 20 + seed, measure=True)
        out = compile(circuit, backend)
        assert set(out.count_ops()) <= {"r", "cz", "measure", "barrier"}
        for item in out.data:
            wires = tuple(out.find_bit(q).index for q in item.qubits)
            assert backend.target.instruction_supported(item.operation.name, wires)
        got, want = _distribution(out), _distribution(circuit)
        for key in set(got) | set(want):
            assert got.get(key, 0) == pytest.approx(want.get(key, 0), abs=1e-7)


def test_snapshots_match_ibm_fake_backends():
    fake = pytest.importorskip("qiskit_ibm_runtime.fake_provider")
    from qevedo.compiler.qiskit import compile, device_from_backend

    import qiskit

    for snapshot, name in [("FakeFez", "ibm_fez"), ("FakeSherbrooke", "ibm_sherbrooke")]:
        backend = getattr(fake, snapshot)()
        live, shipped = device_from_backend(backend), get_device(name)
        # The shipped profile is the machine as built; the live device
        # leaves out the couplers this snapshot reports as broken.
        built = {(a, b) for a, b in backend.target.build_coupling_map().get_edges()}
        if not shipped.directed_edges:
            built = {(min(a, b), max(a, b)) for a, b in built}
        assert sorted(built) == sorted(shipped.edges)
        broken = set(shipped.edges) - set(live.edges)
        assert broken and set(live.edges) < set(shipped.edges)
        assert device_from_backend(backend, calibrated=False).edges == sorted(shipped.edges)
        two_qubit = "cz" if "cz" in backend.target.operation_names else "ecr"
        for pair in shipped.edges:
            assert (backend.target[two_qubit][pair].error >= 1.0) == (pair in broken)
        assert live.native_gates == shipped.native_gates
        assert live.directed_edges == shipped.directed_edges
        circuit = _random_circuit(qiskit, 6, 3, measure=True)
        out = compile(circuit, backend)
        for item in out.data:
            wires = tuple(out.find_bit(q).index for q in item.qubits)
            assert backend.target.instruction_supported(item.operation.name, wires)


def _on_used_qubits(qiskit, circuit):
    """The circuit on the qubits it touches only, so a circuit compiled
    for a large machine can be simulated."""
    used = sorted({circuit.find_bit(q).index for item in circuit.data for q in item.qubits})
    small = {q: i for i, q in enumerate(used)}
    out = qiskit.QuantumCircuit(len(used), circuit.num_clbits)
    for item in circuit.data:
        out.append(
            item.operation,
            [small[circuit.find_bit(q).index] for q in item.qubits],
            [circuit.find_bit(c).index for c in item.clbits],
        )
    return out


def test_broken_couplers_are_not_used():
    """A coupler reported with an error of 1 failed its calibration. On
    FakeTorino that also cuts qubit 86 off from the rest."""
    fake = pytest.importorskip("qiskit_ibm_runtime.fake_provider")
    from qevedo.compiler.qiskit import compile

    import qiskit

    for snapshot in ("FakeFez", "FakeTorino", "FakeSherbrooke"):
        backend = getattr(fake, snapshot)()
        target = backend.target
        for seed, qubits in enumerate((5, 12, 30)):
            circuit = _random_circuit(qiskit, qubits, seed, measure=True)
            out = compile(circuit, backend)
            for item in out.data:
                wires = tuple(out.find_bit(q).index for q in item.qubits)
                assert target.instruction_supported(item.operation.name, wires)
                if len(wires) == 2:
                    assert target[item.operation.name][wires].error < 1.0
            if qubits <= 12:
                got, want = _distribution(_on_used_qubits(qiskit, out)), _distribution(circuit)
                for key in set(got) | set(want):
                    assert got.get(key, 0) == pytest.approx(want.get(key, 0), abs=1e-7)


def test_a_machine_in_two_parts_uses_the_larger():
    qiskit = pytest.importorskip("qiskit")
    from qiskit.quantum_info import Operator

    from qevedo.compiler import DeviceSpec
    from qevedo.compiler.qiskit import compile

    # Qubits 0-2 in a line, 3 alone, 4-8 in a line.
    edges = [(0, 1), (1, 2), (4, 5), (5, 6), (6, 7), (7, 8)]
    device = DeviceSpec("split", "coupling_graph", 9, edges, {"rz", "sx", "x", "cz"})
    for seed in range(4):
        circuit = _random_circuit(qiskit, 5, seed)
        out = compile(circuit, device)
        used = {out.find_bit(q).index for item in out.data for q in item.qubits}
        assert used <= {4, 5, 6, 7, 8}
        for item in out.data:
            if len(item.qubits) == 2:
                a, b = (out.find_bit(q).index for q in item.qubits)
                assert (min(a, b), max(a, b)) in edges
        wide = qiskit.QuantumCircuit(9)
        wide.compose(circuit, range(5), inplace=True)
        assert Operator.from_circuit(out).equiv(Operator(wide))
    with pytest.raises(ValueError, match="largest connected part"):
        compile(_random_circuit(qiskit, 6, 2), device)


def test_from_qiskit_refuses_what_it_cannot_compile():
    qiskit = pytest.importorskip("qiskit")
    from qiskit.circuit import Parameter

    from qevedo.compiler.qiskit import compile, from_qiskit, to_qiskit

    circuit = qiskit.QuantumCircuit(2, 1)
    circuit.rx(Parameter("a"), 0)
    with pytest.raises(ValueError, match="unbound"):
        from_qiskit(circuit)
    circuit = qiskit.QuantumCircuit(2, 1)
    circuit.measure(0, 0)
    with circuit.if_test((circuit.clbits[0], 1)):
        circuit.x(1)
    with pytest.raises(ValueError, match="control flow"):
        from_qiskit(circuit)
    with pytest.raises(ValueError, match="has 4"):
        compile(qiskit.QuantumCircuit(5), devices.line(4))
    # A round trip keeps the gates.
    circuit = qiskit.QuantumCircuit(3, 2)
    circuit.h(0)
    circuit.rzz(0.2, 0, 2)
    circuit.barrier()
    circuit.measure([0, 2], [1, 0])
    back = to_qiskit(from_qiskit(circuit))
    assert [(i.operation.name, i.operation.params) for i in back.data] == [
        (i.operation.name, i.operation.params) for i in circuit.data
    ]
