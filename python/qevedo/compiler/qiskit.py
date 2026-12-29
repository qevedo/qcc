"""QCC for Qiskit circuits and backends: compile for a real machine.

With ``qevedo-compiler[qiskit]`` installed::

    from qevedo.compiler.qiskit import compile

    isa = compile(circuit, backend)           # a backend of any provider
    job = SamplerV2(mode=backend).run([isa])  # for example, on IBM Quantum

``compile`` does the whole job with QCC: it lowers the circuit to the
machine's gates, places it on the machine's qubits, routes it along the
machine's couplings and optimizes it. The result is a Qiskit circuit on the
machine's physical qubits, with the same classical bits and registers as the
input, so counts read as they would for the input circuit. Its ``layout``
says where each qubit starts and ends, as Qiskit's own ``transpile`` reports
it: ``observable.apply_layout(isa.layout)`` moves an observable onto the
machine's qubits for an Estimator.

The target may also be a Qiskit ``Target``, a :class:`DeviceSpec`, or the name
of a device QCC ships (``compile(circuit, "ibm_fez")``; see
:func:`qevedo.compiler.devices.list_devices`), which needs no account.

:func:`device_from_backend` reads a backend's couplings and gates into a
:class:`DeviceSpec`; :func:`from_qiskit` and :func:`to_qiskit` convert
circuits. To keep Qiskit's own layout and routing and add QCC's optimization
only, use the transpiler plugin instead (:mod:`qevedo.compiler.qiskit_plugin`).
"""

from __future__ import annotations

import dataclasses
import math

from qiskit.circuit import (
    Barrier,
    ControlFlowOp,
    Measure,
    QuantumCircuit,
    QuantumRegister,
    Reset,
)
from qiskit.circuit.library import get_standard_gate_name_mapping
from qiskit.transpiler import Layout, Target, TranspileLayout

from qevedo.compiler.calibration import best_placement, good_regions, placement_cost
from qevedo.compiler.compiler import CompileOptions, compile_circuit
from qevedo.compiler.device import DeviceSpec
from qevedo.compiler.devices import get_device
from qevedo.compiler.ir import Circuit, Clbit, Instruction, Qubit

__all__ = ["compile", "device_from_backend", "from_qiskit", "to_qiskit"]

# Gates the QCC core reads, by Qiskit's names. Anything else is expanded
# through its Qiskit definition.
_KNOWN = {
    "id", "x", "y", "z", "h", "s", "sdg", "t", "tdg", "sx", "sxdg",
    "rx", "ry", "rz", "p", "u1", "u2", "u3", "u", "r",
    "cx", "cy", "cz", "ch", "csx", "swap", "iswap", "dcx", "ecr",
    "cp", "cu1", "crx", "cry", "crz", "rxx", "ryy", "rzz", "rzx", "cu3", "cu",
    "ccx", "cswap",
}  # fmt: skip
# Gates QCC can compile to, among those a backend may offer.
_NATIVE_1Q = {"rz", "p", "u1", "sx", "x", "rx", "ry", "r", "u3", "u"}
_NATIVE_2Q = {"cx", "cz", "cy", "ch", "ecr", "rxx", "ryy", "rzz", "rzx", "iswap"}
# The registers of a circuit read from Qiskit: all its bits, in its order.
_QREG, _CREG = "q", "c"
# How deep a gate's definition may nest before we call it a cycle.
_MAX_DEPTH = 64
# Regions of a calibrated machine the circuit is also compiled for, by how
# many qubits more than the circuit's each has: the best region of each
# size (see `_compiled_where_best`). Measured in
# benchmarks/compilation/calibrated.py.
_REGION_SPARES = (0, 2, 4)
# Single-qubit gates that take time on the machine (Z rotations are frames):
# the ones that price a qubit when regions are chosen.
_PHYSICAL_1Q = {"sx", "x", "rx", "ry", "r", "u3", "u"}


def from_qiskit(circuit: QuantumCircuit) -> Circuit:
    """A Qiskit circuit as a QCC circuit, on one register ``q`` of all its
    qubits and one register ``c`` of all its classical bits, in the circuit's
    order. Gates QCC does not know are expanded through their definitions.

    Raises ``ValueError`` for what QCC cannot compile yet: control flow,
    unbound parameters, delays and gates without a definition.
    """
    out = Circuit(
        num_qubits=circuit.num_qubits,
        num_clbits=circuit.num_clbits,
        qreg_sizes={_QREG: circuit.num_qubits} if circuit.num_qubits else {},
        creg_sizes={_CREG: circuit.num_clbits} if circuit.num_clbits else {},
    )
    qubits = [Qubit(_QREG, i) for i in range(circuit.num_qubits)]
    clbits = [Clbit(_CREG, i) for i in range(circuit.num_clbits)]
    qubit = {bit: qubits[i] for i, bit in enumerate(circuit.qubits)}
    clbit = {bit: clbits[i] for i, bit in enumerate(circuit.clbits)}
    _read(circuit, [qubit[q] for q in circuit.qubits], [clbit[c] for c in circuit.clbits], out, 0)
    return out


def _read(circuit, qubits, clbits, out: Circuit, depth: int) -> None:
    """Append ``circuit``'s instructions to ``out``, its bits being ``qubits``
    and ``clbits``."""
    if depth > _MAX_DEPTH:
        raise ValueError("a gate's definition nests too deeply to expand")
    qubit = {bit: qubits[i] for i, bit in enumerate(circuit.qubits)}
    clbit = {bit: clbits[i] for i, bit in enumerate(circuit.clbits)}
    for item in circuit.data:
        op = item.operation
        name = op.name
        qs = tuple(qubit[q] for q in item.qubits)
        cs = tuple(clbit[c] for c in item.clbits)
        if isinstance(op, ControlFlowOp):
            raise ValueError(f"QCC does not compile control flow yet ('{name}')")
        if name == "delay":
            raise ValueError("QCC does not compile delays yet")
        if name in {"measure", "reset", "barrier"}:
            out.append(Instruction(name, qs, (), cs))
            continue
        if name in _KNOWN:
            try:
                params = tuple(float(p) for p in op.params)
            except TypeError:
                raise ValueError(
                    f"gate '{name}' has an unbound parameter: bind the circuit's "
                    "parameters before compiling"
                ) from None
            out.append(Instruction(name, qs, params))
            continue
        definition = getattr(op, "definition", None)
        if definition is None:
            raise ValueError(f"QCC does not know gate '{name}', and it has no definition")
        _read(definition, list(qs), list(cs), out, depth + 1)


def _operation(name: str, params, num_qubits: int, gates):
    if name == "measure":
        return Measure()
    if name == "reset":
        return Reset()
    if name == "barrier":
        return Barrier(num_qubits)
    if name not in gates:
        raise ValueError(f"Qiskit has no standard gate named '{name}'")
    return type(gates[name])(*params)


def to_qiskit(circuit: Circuit) -> QuantumCircuit:
    """A QCC circuit as a Qiskit circuit, with the same registers."""
    from qiskit.circuit import ClassicalRegister

    qregs = {name: QuantumRegister(size, name) for name, size in circuit.qreg_sizes.items()}
    cregs = {name: ClassicalRegister(size, name) for name, size in circuit.creg_sizes.items()}
    out = QuantumCircuit(*qregs.values(), *cregs.values())
    gates = get_standard_gate_name_mapping()
    for inst in circuit.instructions:
        out.append(
            _operation(inst.name, inst.params, len(inst.qubits), gates),
            [qregs[q.register][q.index] for q in inst.qubits],
            [cregs[c.register][c.index] for c in inst.clbits],
        )
    return out


def _broken_pairs(target: Target, native: set[str]) -> set[tuple[int, int]]:
    """Ordered pairs whose every two-qubit gate QCC could use is reported
    with an error of 1 or more: providers mark a coupler that failed its
    last calibration this way, and a gate on it returns noise."""
    working: set[tuple[int, int]] = set()
    broken: set[tuple[int, int]] = set()
    for gate in native & _NATIVE_2Q:
        for qargs, props in target[gate].items():
            if qargs is None or len(qargs) != 2:
                continue
            error = None if props is None else props.error
            if error is not None and error >= 1.0:
                broken.add(tuple(qargs))
            else:
                working.add(tuple(qargs))
    return broken - working


def device_from_backend(
    backend, name: str | None = None, *, calibrated: bool = True
) -> DeviceSpec:
    """The couplings and gates of a Qiskit backend (or ``Target``), as a
    :class:`DeviceSpec` QCC can compile for.

    Works with any provider's ``BackendV2``: IBM Quantum, IQM, IonQ, Amazon
    Braket, Quantinuum and others, and Qiskit's fake backends. The device
    keeps the gates QCC can compile to; a pair of qubits is coupled when
    the backend has a two-qubit gate on it, and the couplings are directed
    when some pair is coupled one way only. A coupler the backend reports
    with an error of 1 or more (one that failed its last calibration) is
    left out, so compiled circuits do not use it; ``calibrated=False`` keeps
    every coupler, the machine as built. A target without a coupling map is
    all-to-all.

    Raises ``ValueError`` when the backend's gates include none of the
    single-qubit sets or none of the two-qubit gates QCC compiles to.
    """
    target = backend if isinstance(backend, Target) else backend.target
    if name is None:
        name = getattr(backend, "name", None) or "qiskit_target"
    offered = set(target.operation_names)
    native = offered & (_NATIVE_1Q | _NATIVE_2Q)
    qubits = target.num_qubits
    if not native & _NATIVE_2Q and qubits > 1:
        raise ValueError(
            f"{name} offers none of the two-qubit gates QCC compiles to "
            f"({', '.join(sorted(_NATIVE_2Q))}); it has: {', '.join(sorted(offered))}"
        )
    if not _universal_1q(native):
        raise ValueError(
            f"{name} offers no single-qubit gate set QCC compiles to yet (u, r, "
            f"or a Z rotation with sx, rx or ry); it has: {', '.join(sorted(offered))}"
        )
    coupling = target.build_coupling_map()
    if coupling is None:
        edges = [(a, b) for a in range(qubits) for b in range(a + 1, qubits)]
        return DeviceSpec(name, "all_to_all", qubits, edges, native)
    pairs = {(a, b) for a, b in coupling.get_edges() if a != b}
    if calibrated:
        pairs -= _broken_pairs(target, native)
    directed = any((b, a) not in pairs for a, b in pairs)
    if not directed:
        pairs = {(min(a, b), max(a, b)) for a, b in pairs}
    return DeviceSpec(
        name=name,
        topology="coupling_graph",
        qubits=qubits,
        edges=sorted(pairs),
        native_gates=native,
        directed_edges=directed,
    )


def _universal_1q(native: set[str]) -> bool:
    z = native & {"rz", "p", "u1"}
    return bool(
        native & {"u", "u3", "r"}
        or (z and native & {"sx", "rx", "ry"})
        or {"rx", "ry"} <= native
    )


def _resolve(target) -> DeviceSpec:
    if isinstance(target, DeviceSpec):
        return target
    if isinstance(target, str):
        return get_device(target)
    return device_from_backend(target)


def compile(
    circuit: QuantumCircuit,
    target,
    *,
    relabel_outputs: bool = False,
    keep: str = "unitary",
    noise_aware: bool = True,
    regions: int | None = None,
) -> QuantumCircuit:
    """Compile a Qiskit circuit for a machine with QCC: lowering to its
    gates, layout, routing and optimization.

    ``target`` is a Qiskit backend or ``Target``, a :class:`DeviceSpec`, or
    the name of a device QCC ships. See the module's documentation for what
    comes back.

    With ``relabel_outputs``, a circuit for an all-to-all machine may leave
    qubits' states on other wires where that saves SWAP gates, even when
    they are not measured; the result's ``layout`` records where.

    ``keep`` is what the result must keep of the input: ``"unitary"`` (the
    default, as Qiskit's transpiler keeps); ``"state"``, the state reached
    from |0...0>; or ``"counts"``, the distribution of outcomes from
    |0...0>. The last two use that every qubit starts in |0> and is
    measured at the end, and save two-qubit gates at the circuit's ends.

    With ``noise_aware`` (the default) and a backend or ``Target`` that
    reports gate errors, the compiled circuit is then moved, gate for gate,
    to the machine's qubits wired the same way where its estimated success
    (the product of ``1 - error`` over its gates and readouts, idle errors
    left out) is highest; it stays where it is unless that is strictly
    better (:func:`qevedo.compiler.calibration.best_placement`). Before
    that, the circuit is also compiled for a few regions of the machine
    with good qubits and couplers (:func:`qevedo.compiler.calibration.good_regions`):
    the best region with as many qubits as the circuit, and with 2 and 4
    more. Each result is moved to its best qubits in the same way, and
    the one with the highest estimated success is kept, the whole
    machine's on a tie. A region's result can have other gate counts than
    the whole machine's; it is kept only when its estimate is better.
    ``regions`` limits how many regions are tried (``0``: the whole
    machine only, moved gate for gate; ``None``: all of them).
    """
    calibration = _calibration(target) if noise_aware else None
    device = _resolve(target)
    if circuit.num_qubits > device.qubits:
        raise ValueError(
            f"the circuit has {circuit.num_qubits} qubits and {device.name} has {device.qubits}"
        )
    # Compile for the largest connected part of the machine; `physical`
    # gives the machine's qubit for each of that part's.
    part, physical = _connected_part(device)
    if circuit.num_qubits > part.qubits:
        raise ValueError(
            f"the circuit has {circuit.num_qubits} qubits and the largest connected part "
            f"of {device.name} has {part.qubits}"
        )
    options = CompileOptions(device=part, relabel_outputs=relabel_outputs, keep=keep)
    if calibration is not None and part.topology != "all_to_all":
        compiled, physical = _compiled_where_best(
            circuit, options, device, physical, calibration, regions
        )
    else:
        compiled = compile_circuit(from_qiskit(circuit), options)
    gates = get_standard_gate_name_mapping()
    routed = bool(compiled.initial_layout)
    if routed:
        # On the machine's qubits, with the input's classical bits.
        register = QuantumRegister(device.qubits, "q")
        out = QuantumCircuit(register, name=circuit.name, metadata=circuit.metadata)
        out.add_bits(circuit.clbits)
        for creg in circuit.cregs:
            out.add_register(creg)
    else:
        out = circuit.copy_empty_like()
    out.global_phase = 0
    for inst in compiled.instructions:
        out.append(
            _operation(inst.name, inst.params, len(inst.qubits), gates),
            [out.qubits[physical[q.index] if routed else q.index] for q in inst.qubits],
            [out.clbits[c.index] for c in inst.clbits],
        )
    layout = _layout(circuit, out, compiled, routed, physical)
    if layout is not None:
        out._layout = layout
    return out


def _compiled_where_best(
    circuit: QuantumCircuit,
    options: CompileOptions,
    device: DeviceSpec,
    physical: list[int],
    target: Target,
    regions: int | None,
) -> tuple[Circuit, list[int]]:
    """The circuit compiled for the connected part of the machine whose
    qubits ``physical`` lists, and for its best regions, each moved to the
    machine's best qubits for its gates: the one with the highest
    estimated success, with the machine qubit for each of its qubits. The
    whole part wins ties, so with no better region the result is the
    one of 0.4.32."""
    cost = _gate_cost(target)

    def placed(compiled: Circuit, qubits: list[int]) -> tuple[float, list[int]]:
        if not compiled.initial_layout:
            return math.inf, qubits
        moved = _best_qubits(compiled, qubits, device, target)
        gates = [
            (inst.name, tuple(moved[q.index] for q in inst.qubits))
            for inst in compiled.instructions
            if inst.name != "barrier"
        ]
        return placement_cost(gates, cost), moved

    compiled = compile_circuit(from_qiskit(circuit), options)
    best_cost, best_physical = placed(compiled, physical)
    best = compiled
    n = circuit.num_qubits
    if n < 2 or regions == 0 or not math.isfinite(best_cost):
        return best, best_physical
    for qubits in _regions(device, physical, target, n, regions):
        small = {p: i for i, p in enumerate(qubits)}
        edges = [(small[a], small[b]) for a, b in device.edges if a in small and b in small]
        sub = dataclasses.replace(device, qubits=len(qubits), edges=edges)
        candidate = compile_circuit(from_qiskit(circuit), dataclasses.replace(options, device=sub))
        candidate_cost, candidate_physical = placed(candidate, qubits)
        if candidate_cost < best_cost:
            best, best_cost, best_physical = candidate, candidate_cost, candidate_physical
    return best, best_physical


def _regions(
    device: DeviceSpec, physical: list[int], target: Target, n: int, limit: int | None
) -> list[list[int]]:
    """The regions of the machine's connected part (the qubits
    ``physical`` lists) a circuit of ``n`` qubits is also compiled for:
    the best of each size in `_REGION_SPARES`, smaller than the part,
    distinct, at most ``limit`` of them."""
    cost = _gate_cost(target)
    inside = set(physical)
    one = [name for name in target.operation_names if name in _PHYSICAL_1Q]
    two = [name for name in target.operation_names if name in _NATIVE_2Q]
    qubit_cost = {}
    for p in physical:
        singles = [cost(name, (p,)) for name in one]
        typical = sum(singles) / len(singles) if singles else 0.0
        qubit_cost[p] = typical + (cost("measure", (p,)) if "measure" in target.operation_names else 0.0)
    neighbours: dict[int, set[int]] = {p: set() for p in physical}
    coupler_cost: dict[frozenset[int], float] = {}
    for a, b in device.edges:
        if a in inside and b in inside:
            neighbours[a].add(b)
            neighbours[b].add(a)
            key = frozenset((a, b))
            best = min((min(cost(g, (a, b)), cost(g, (b, a))) for g in two), default=math.inf)
            coupler_cost[key] = min(best, coupler_cost.get(key, math.inf))
    chosen: list[list[int]] = []
    for spare in _REGION_SPARES:
        size = n + spare
        if size >= len(physical) or (limit is not None and len(chosen) >= limit):
            break
        for region in good_regions(neighbours, qubit_cost, coupler_cost, size, 2):
            if region not in chosen:
                chosen.append(region)
                break
    return chosen


def _calibration(target) -> Target | None:
    """The backend's ``Target`` when it reports an error for some gate,
    else None (a DeviceSpec, a device's name, or a target without
    calibration data)."""
    if isinstance(target, (DeviceSpec, str)):
        return None
    target = target if isinstance(target, Target) else getattr(target, "target", None)
    if not isinstance(target, Target):
        return None
    for name in target.operation_names:
        for props in (target[name] or {}).values():
            if props is not None and props.error:
                return target
    return None


def _gate_cost(target: Target):
    """``-log(1 - error)`` of a gate on given physical qubits, from the
    target's calibration: 0 where no error is reported, ``inf`` where the
    gate cannot run (not offered there, or an error of 1 or more)."""
    memo: dict[tuple[str, tuple[int, ...]], float] = {}

    def cost(name: str, qubits: tuple[int, ...]) -> float:
        key = (name, qubits)
        if key not in memo:
            memo[key] = _one_gate_cost(target, name, qubits)
        return memo[key]

    return cost


def _one_gate_cost(target: Target, name: str, qubits: tuple[int, ...]) -> float:
    if name not in target.operation_names or not target.instruction_supported(name, qubits):
        return math.inf
    table = target[name]
    props = table.get(qubits) if table else None
    if props is None and table and None in table:
        props = table[None]
    error = None if props is None else props.error
    if not error:
        return 0.0
    if error >= 1.0:
        return math.inf
    return -math.log1p(-error)


def _best_qubits(
    compiled: Circuit, physical: list[int], device: DeviceSpec, target: Target
) -> list[int]:
    """``physical`` (the machine's qubit for each of the compiled circuit's)
    composed with the move to the machine's best qubits for the circuit's
    gates, a permutation of the machine's qubits; ``physical`` itself when
    no other placement is strictly better."""
    gates = [
        (inst.name, tuple(physical[q.index] for q in inst.qubits))
        for inst in compiled.instructions
        if inst.name != "barrier"
    ]
    neighbours: dict[int, set[int]] = {p: set() for p in range(device.qubits)}
    for a, b in device.edges:
        neighbours[a].add(b)
        neighbours[b].add(a)
    move = best_placement(gates, neighbours, _gate_cost(target))
    if move is None:
        return physical
    # The machine's other qubits fill the places left, in order, so the
    # layout stays a permutation of the machine's qubits.
    free_from = sorted(set(range(device.qubits)) - set(move))
    free_to = sorted(set(range(device.qubits)) - set(move.values()))
    move.update(zip(free_from, free_to))
    return [move[p] for p in physical]


def _connected_part(device: DeviceSpec) -> tuple[DeviceSpec, list[int]]:
    """The device itself when its couplings connect every qubit; otherwise
    its largest connected part with the qubits renumbered, and the device's
    qubit for each of the part's. A machine with a broken coupler or qubit
    can fall apart this way."""
    everything = list(range(device.qubits))
    if device.topology == "all_to_all" or device.qubits < 2:
        return device, everything
    neighbours: dict[int, set[int]] = {q: set() for q in everything}
    for a, b in device.edges:
        neighbours[a].add(b)
        neighbours[b].add(a)
    seen: set[int] = set()
    best: list[int] = []
    for root in everything:
        if root in seen:
            continue
        part, stack = {root}, [root]
        while stack:
            for other in neighbours[stack.pop()] - part:
                part.add(other)
                stack.append(other)
        seen |= part
        if len(part) > len(best):
            best = sorted(part)
    if len(best) == device.qubits:
        return device, everything
    small = {q: i for i, q in enumerate(best)}
    edges = [(small[a], small[b]) for a, b in device.edges if a in small and b in small]
    return dataclasses.replace(device, qubits=len(best), edges=edges), best


def _layout(
    circuit, out, compiled: Circuit, routed: bool, physical: list[int]
) -> TranspileLayout | None:
    """Where the input's qubits start and end in ``out``, as Qiskit's
    transpiler reports it. None when nothing moved."""
    n = circuit.num_qubits
    size = out.num_qubits
    if routed:
        start = {q.index: physical[p.index] for q, p in compiled.initial_layout.items()}
        moved = {q.index: physical[p.index] for q, p in compiled.output_permutation.items()}
    else:
        start = {v: v for v in range(n)}
        moved = {q.index: p.index for q, p in compiled.output_permutation.items()}
    end = dict(start)
    end.update(moved)
    if not routed and end == start:
        return None
    # Virtual qubits: the input's, then ancillas for the machine's other
    # qubits, which stay where they are.
    virtual = list(circuit.qubits)
    for v in range(n):
        start.setdefault(v, v)
        end.setdefault(v, start[v])
    if size > n:
        ancillas = QuantumRegister(size - n, "ancilla")
        free_start = sorted(set(range(size)) - set(start.values()))
        free_end = sorted(set(range(size)) - set(end.values()))
        # An ancilla that is not displaced stays; the displaced ones take
        # the places left, in order.
        stay = [p for p in free_start if p in free_end]
        moved_from = [p for p in free_start if p not in free_end]
        moved_to = [p for p in free_end if p not in free_start]
        places = [(p, p) for p in stay] + list(zip(moved_from, moved_to))
        for i, (first, last) in enumerate(sorted(places)):
            virtual.append(ancillas[i])
            start[n + i] = first
            end[n + i] = last
    initial = Layout({virtual[v]: start[v] for v in range(size)})
    final = Layout({out.qubits[start[v]]: end[v] for v in range(size)})
    return TranspileLayout(
        initial_layout=initial,
        input_qubit_mapping={bit: i for i, bit in enumerate(virtual)},
        final_layout=final,
        _input_qubit_count=n,
        _output_qubit_list=list(out.qubits),
    )

