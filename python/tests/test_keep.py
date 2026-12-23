"""Compiling with what is known about a circuit's ends: ``keep="state"`` and
``keep="counts"`` (the core's ``boundary.rs``)."""

import numpy as np
import pytest

from qevedo.compiler import CompileOptions, compile_circuit, emit_qasm
from qevedo.compiler.device import DeviceSpec
from qevedo.compiler.devices import all_to_all
from qevedo.compiler.frontend.qasm import parse_qasm

qiskit = pytest.importorskip("qiskit")
from qiskit import QuantumCircuit  # noqa: E402
from qiskit.synthesis.qft import synth_qft_full  # noqa: E402
from qiskit.circuit.random import random_circuit  # noqa: E402
from qiskit.qasm2 import dumps  # noqa: E402
from qiskit.quantum_info import Statevector  # noqa: E402

BASIS = {"rz", "sx", "x", "cx"}


def line(n, directed=False, native=BASIS):
    return DeviceSpec(
        name="line",
        topology="linear_chain",
        qubits=n,
        edges=[(i, i + 1) for i in range(n - 1)],
        native_gates=set(native),
        directed_edges=directed,
    )


def circuits():
    out = []
    for seed in range(6):
        qc = random_circuit(4 + seed % 2, 6, max_operands=2, seed=seed)
        out.append(qc)
    out.append(synth_qft_full(5))
    heisenberg = QuantumCircuit(5)
    for q in range(5):
        if q % 2:
            heisenberg.x(q)
    for _ in range(2):
        for q in range(4):
            heisenberg.rxx(0.3, q, q + 1)
            heisenberg.ryy(0.3, q, q + 1)
            heisenberg.rzz(0.3, q, q + 1)
    out.append(heisenberg)
    return out


def expected_and_got(qc, device, keep):
    """The input's state laid out where the output leaves each qubit, the
    output's state, and the output."""
    source = dumps(qc)
    reference = compile_circuit(parse_qasm(source=source), CompileOptions(device=device))
    out = compile_circuit(parse_qasm(source=source), CompileOptions(device=device, keep=keep))
    n = qc.num_qubits
    size = out.num_qubits if out.initial_layout else n
    if out.initial_layout:
        final = {q.index: p.index for q, p in out.output_permutation.items()}
    else:
        final = {v: v for v in range(n)}
        final.update({q.index: p.index for q, p in out.output_permutation.items()})
    psi = Statevector(qc).data
    expected = np.zeros(2**size, dtype=complex)
    for index, amplitude in enumerate(psi):
        expected[sum(1 << final[v] for v in range(n) if index >> v & 1)] = amplitude
    got = Statevector(QuantumCircuit.from_qasm_str(emit_qasm(out))).data
    return expected, got, out, reference


@pytest.mark.parametrize("target", ["all to all", "line", "directed line"])
@pytest.mark.parametrize("keep", ["state", "counts"])
def test_states_and_distributions_are_kept(target, keep):
    saved = 0
    for qc in circuits():
        n = qc.num_qubits
        device = {
            "all to all": all_to_all(n, BASIS),
            "line": line(n + 1),
            "directed line": line(n + 1, directed=True),
        }[target]
        expected, got, out, reference = expected_and_got(qc, device, keep)
        if keep == "state":
            assert abs(np.vdot(expected, got)) > 1 - 1e-7
        else:
            assert np.allclose(np.abs(expected) ** 2, np.abs(got) ** 2, atol=1e-7)
        if target == "directed line":
            for inst in out.instructions:
                if len(inst.qubits) == 2:
                    assert inst.qubits[0].index + 1 == inst.qubits[1].index
        two = lambda c: sum(1 for i in c.instructions if len(i.qubits) == 2)  # noqa: E731
        assert (two(out), len(out.instructions)) <= (two(reference), len(reference.instructions))
        saved += two(reference) - two(out)
    assert saved > 0


def test_counts_drop_diagonal_gates_before_measurement():
    qc = QuantumCircuit(2, 2)
    qc.h([0, 1])
    qc.cz(0, 1)
    qc.rz(0.4, 0)
    qc.measure([0, 1], [0, 1])
    source = dumps(qc)
    device = all_to_all(2, BASIS)
    counts = compile_circuit(parse_qasm(source=source), CompileOptions(device=device, keep="counts"))
    names = [i.name for i in counts.instructions]
    assert "cx" not in names and names.count("measure") == 2
    state = compile_circuit(parse_qasm(source=source), CompileOptions(device=device, keep="state"))
    assert "cx" in [i.name for i in state.instructions]


def test_other_values_are_refused():
    with pytest.raises(ValueError):
        compile_circuit(parse_qasm(source=dumps(QuantumCircuit(1))), CompileOptions(keep="phase"))


def test_the_qiskit_bridge_takes_keep():
    from qevedo.compiler.qiskit import compile as qcc_compile

    qc = synth_qft_full(4)
    usual = qcc_compile(qc, all_to_all(4, BASIS))
    kept = qcc_compile(qc, all_to_all(4, BASIS), keep="state")
    assert kept.count_ops().get("cx", 0) < usual.count_ops().get("cx", 0)
    a, b = Statevector(qc).data, Statevector(kept).data
    assert abs(np.vdot(a, b)) > 1 - 1e-7


def distribution(circuit):
    """The distribution of a circuit's bits, its measurements all final."""
    body = circuit.copy_empty_like()
    reads = {}
    for inst in circuit.data:
        if inst.operation.name == "measure":
            reads[circuit.find_bit(inst.qubits[0]).index] = circuit.find_bit(inst.clbits[0]).index
        elif inst.operation.name != "barrier":
            body.append(inst)
    out = np.zeros(2**circuit.num_clbits)
    for index, p in enumerate(np.abs(Statevector(body).data) ** 2):
        out[sum(1 << c for q, c in reads.items() if index >> q & 1)] += p
    return out


@pytest.mark.parametrize("target", ["all to all", "line"])
def test_measured_circuits_keep_their_counts(target):
    for qc in circuits():
        n = qc.num_qubits
        measured = qc.copy()
        measured.measure_all()
        # Only some qubits measured, into other bits.
        partly = qc.copy()
        partly.add_register(qiskit.ClassicalRegister(2, "c"))
        partly.measure([n - 1, 0], [0, 1])
        device = all_to_all(n, BASIS) if target == "all to all" else line(n + 1)
        for source in (measured, partly):
            out = compile_circuit(
                parse_qasm(source=dumps(source)), CompileOptions(device=device, keep="counts")
            )
            got = QuantumCircuit.from_qasm_str(emit_qasm(out))
            assert np.allclose(distribution(got), distribution(source), atol=1e-7)
            unmeasured = compile_circuit(
                parse_qasm(source=dumps(qc)), CompileOptions(device=device, keep="counts")
            )
            assert out.two_qubit_gate_count() <= max(unmeasured.two_qubit_gate_count(), 0) + 3
