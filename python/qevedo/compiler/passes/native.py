"""The default pipeline, run by the Rust core (``qevedo.compiler._core``).

It does what the Python passes in this package do (lowering, phase folding,
single-qubit merging, commutative cancellation and two-qubit block
resynthesis), the same way, much faster. The Python passes remain as the
reference implementation.

Where qubits may be relabelled (see ``ElideSwaps``), the core's block
resynthesis is also permutation-aware: it may synthesize a block U as SWAP·U
and elide the SWAP, when that is cheaper. The Python passes do not do this.
"""

from __future__ import annotations

import contextlib
import dataclasses
import gc

from qevedo.compiler.device import DeviceSpec, default_device
from qevedo.compiler.ir import Circuit, Clbit, Instruction, Qubit
from qevedo.compiler.passes.base import Pass
from qevedo.compiler.passes.decompose import LoweringError

try:
    from qevedo.compiler import _core
except ImportError:  # pragma: no cover - only without the compiled extension
    _core = None

__all__ = ["NativePipeline", "available", "paused_gc"]


def available() -> bool:
    """Whether the compiled Rust core is installed."""
    return _core is not None


@contextlib.contextmanager
def paused_gc():
    """Pause Python's cyclic garbage collector while instructions cross to and
    from the Rust core.

    The crossing makes tens of thousands of small objects (a tuple, two
    lists and a string per instruction, then an ``Instruction`` each), none
    of them in a cycle. Every 700 new objects (CPython's default threshold)
    start a collection, and every hundredth of those walks every object the
    process holds, Qiskit's modules included: on the 32-qubit Quantum Volume
    circuit, about a sixth of the compilation's time. Reference counting
    still frees everything as usual, and the collector resumes at the end if
    it was running.
    """
    enabled = gc.isenabled()
    gc.disable()
    try:
        yield
    finally:
        if enabled:
            gc.enable()


class NativePipeline(Pass):
    """Lower to the device's native gates and optimize, in Rust.

    With ``relabel_outputs``, qubits' states may end on other wires (recorded
    in ``output_permutation``); without it, only when every moved state is
    measured last. For a device that is not all-to-all and lists its
    couplings, the circuit is laid out and routed onto its physical qubits
    (``initial_layout`` and ``output_permutation`` say where each logical
    qubit starts and ends). ``keep`` is what the result keeps of the input:
    ``"unitary"``, ``"state"`` or ``"counts"`` (see ``CompileOptions.keep``
    and the core's ``boundary.rs``).
    """

    name = "native_pipeline"

    def __init__(self, relabel_outputs: bool = False, keep: str = "unitary"):
        self.relabel_outputs = relabel_outputs
        self.keep = keep

    def run(self, circuit: Circuit, device: DeviceSpec | None = None) -> Circuit:
        if _core is None:
            raise RuntimeError("the qevedo.compiler._core extension is not installed")
        with paused_gc():
            if self.keep != "counts":
                return self._run(circuit, device, self.relabel_outputs)
            # The core compiles a circuit's final measurements apart from the
            # rest (``final_measurements`` in ``permutation.rs``). With
            # "counts", the rewrite of the measured ends sometimes finds
            # more from the circuit compiled with them (chip CX Clifford+T
            # 8 with a product input: 173 CXs, against 187 apart) and from
            # the body compiled without them and without the counts rewrite
            # (chip CX QFT 8 as built: 11 against 24 apart): the candidates
            # of 0.4.30, which no row of ``ends.py`` loses to. Adding the one
            # apart changed one row by a gate for 1.8× the time.
            out = self._run(circuit, device, self.relabel_outputs, whole=True)
            return _cheaper(out, self._without_measurements(circuit, device))

    def _without_measurements(self, circuit: Circuit, device: DeviceSpec | None):
        """With ``keep="counts"``, the circuit compiled without its final
        measurements, which are put back on the wires where their qubits'
        states end; None if it has none, or one is not final.

        Compiled with its measurements (``whole``), a circuit misses the
        passes that work on the whole circuit at once, such as the Pauli
        networks (the 8-qubit Hamiltonian of the benchmark: 189 CXs
        measured, 113 not). Measuring at the end, any wire may hold any
        qubit's state, so the states may move freely here.
        """
        split = _final_measurements(circuit)
        if split is None:
            return None
        body, measurements = split
        best = None
        # Free to move, and as asked: either can end cheaper once the ends
        # are used (the 8-qubit QFT: 2 CXs moved, none in place).
        # The measurements act on wires, where earlier passes (SWAP
        # elision) left the states: they follow only what this compilation
        # moves, and the result's permutation composes both.
        before = circuit.output_permutation
        for relabel in dict.fromkeys((True, self.relabel_outputs)):
            out = self._run(
                dataclasses.replace(circuit, instructions=body, output_permutation={}),
                device,
                relabel,
            )
            moved = out.output_permutation
            out.instructions.extend(
                Instruction(m.name, tuple(moved.get(q, q) for q in m.qubits), m.params, m.clbits)
                for m in measurements
            )
            if not out.initial_layout:
                composed = {}
                for q in set(before) | set(moved):
                    wire = before.get(q, q)
                    if moved.get(wire, wire) != q:
                        composed[q] = moved.get(wire, wire)
                out.output_permutation = composed
            best = out if best is None else _cheaper(best, out)
        return best

    def _run(
        self,
        circuit: Circuit,
        device: DeviceSpec | None,
        relabel_outputs: bool,
        whole: bool = False,
    ) -> Circuit:
        qubits = _Numbering(circuit.qreg_sizes, Qubit)
        clbits = _Numbering(circuit.creg_sizes, Clbit)
        qubit, clbit = qubits.index, clbits.index
        raw = [
            (
                inst.name,
                [qubit(q) for q in inst.qubits],
                list(inst.params),
                [clbit(c) for c in inst.clbits],
            )
            for inst in circuit.instructions
        ]
        device = device or default_device()
        native = sorted(g.lower() for g in device.native_gates)
        if device.topology != "all_to_all" and device.edges:
            return self._on_device(circuit, raw, native, device, qubits, clbits, self.keep, whole)
        if device.topology != "all_to_all":
            relabel = "never"
        else:
            relabel = "always" if relabel_outputs else "if_measured"
        try:
            lowered, wires = _core.compile_relabelling(raw, native, relabel, self.keep, whole)
        except ValueError as error:
            raise LoweringError(str(error)) from None
        # Compose with where earlier passes left each state: every qubit
        # the circuit uses has been numbered by now.
        moved = {}
        for q in list(qubits.bits) + list(circuit.output_permutation):
            w = qubit(circuit.output_permutation.get(q, q))
            final = qubits.bits[wires[w] if w < len(wires) else w]
            if final != q:
                moved[q] = final
        q_bits, c_bits = qubits.bits, clbits.bits
        instructions = [
            Instruction(
                name,
                tuple([q_bits[i] for i in qs]),
                tuple(params),
                tuple([c_bits[i] for i in cs]),
            )
            for name, qs, params, cs in lowered
        ]
        return dataclasses.replace(
            circuit,
            qreg_sizes=dict(circuit.qreg_sizes),
            creg_sizes=dict(circuit.creg_sizes),
            instructions=instructions,
            output_permutation=moved,
        )


    @staticmethod
    def _on_device(circuit, raw, native, device, qubits, clbits, keep, whole=False) -> Circuit:
        """Lay out and route on the device's coupled pairs, on its physical
        qubits: a register ``q`` of ``device.qubits``."""
        try:
            lowered, initial, final = _core.compile_for_device(
                raw,
                native,
                device.qubits,
                list(device.edges),
                device.directed_edges,
                keep=keep,
                whole=whole,
            )
        except ValueError as error:
            raise LoweringError(str(error)) from None
        physical = [Qubit("q", i) for i in range(device.qubits)]
        c_bits = clbits.bits
        instructions = [
            Instruction(
                name,
                tuple([physical[i] for i in qs]),
                tuple(params),
                tuple([c_bits[i] for i in cs]),
            )
            for name, qs, params, cs in lowered
        ]
        logical = qubits.bits[: len(initial)]
        return dataclasses.replace(
            circuit,
            num_qubits=device.qubits,
            qreg_sizes={"q": device.qubits},
            creg_sizes=dict(circuit.creg_sizes),
            instructions=instructions,
            initial_layout={q: physical[p] for q, p in zip(logical, initial)},
            output_permutation={q: physical[p] for q, p in zip(logical, final)},
        )


def _final_measurements(circuit: Circuit):
    """The circuit's instructions without its measurements, and those, if it
    has some and each comes after everything else on its qubit and bit
    (barriers aside); None otherwise."""
    body, measurements = [], []
    done_qubits, done_bits = set(), set()
    for inst in circuit.instructions:
        name = inst.name.lower()
        if name == "measure":
            if inst.qubits[0] in done_qubits or inst.clbits[0] in done_bits:
                return None
            measurements.append(inst)
            done_qubits.add(inst.qubits[0])
            done_bits.add(inst.clbits[0])
            continue
        if name != "barrier" and (
            done_qubits.intersection(inst.qubits) or done_bits.intersection(inst.clbits)
        ):
            return None
        body.append(inst)
    if not measurements:
        return None
    # Barriers after which their qubits only wait for the measurements go
    # too: left at the end, they would keep gates from the ends.
    later: set = set()
    kept = []
    for inst in reversed(body):
        if inst.name.lower() == "barrier" and not later.intersection(inst.qubits):
            continue
        later.update(inst.qubits)
        kept.append(inst)
    return kept[::-1], measurements


def _cheaper(a: Circuit, b: Circuit | None) -> Circuit:
    """The cheaper of two compilations, two-qubit gates first, then all
    gates; ``a`` on ties."""

    def cost(c: Circuit):
        gates = [i for i in c.instructions if i.name.lower() not in ("measure", "barrier")]
        return (sum(1 for i in gates if len(i.qubits) == 2), len(gates))

    return b if b is not None and cost(b) < cost(a) else a


class _Numbering:
    """Numbers the bits of named registers, in declaration order; bits outside
    them follow, in the order they are met."""

    def __init__(self, sizes: dict[str, int], kind: type):
        self.bits: list[Qubit | Clbit] = [
            kind(name, i) for name, size in sizes.items() for i in range(size)
        ]
        self.indices = {bit: i for i, bit in enumerate(self.bits)}

    def index(self, bit: Qubit | Clbit) -> int:
        i = self.indices.get(bit)
        if i is None:
            i = self.indices[bit] = len(self.bits)
            self.bits.append(bit)
        return i
