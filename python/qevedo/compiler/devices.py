"""Devices to compile for: real machines by name, and common layouts.

    from qevedo.compiler import CompileOptions, compile_source, get_device

    compiled = compile_source(source, CompileOptions(device=get_device("ibm_fez")))

:func:`list_devices` names the machines that ship with QCC (the profiles in
``qevedo/compiler/profiles``). The IBM profiles are snapshots of each
machine's couplings; :func:`qevedo.compiler.qiskit.device_from_backend` reads
a live backend instead, of IBM or of any other provider with a Qiskit backend.

:func:`line`, :func:`ring`, :func:`grid`, :func:`heavy_hex` and
:func:`all_to_all` build a layout of any size, for machines that are not
listed or do not exist yet.
"""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path

from qevedo.compiler.device import DeviceSpec

__all__ = [
    "all_to_all",
    "get_device",
    "grid",
    "heavy_hex",
    "line",
    "list_devices",
    "ring",
]

_PROFILES = Path(__file__).resolve().parent / "profiles"
#: The gates of IBM's Eagle-era CX machines, QCC's default.
_DEFAULT_GATES = ("rz", "sx", "x", "cx")


def list_devices() -> list[str]:
    """The names :func:`get_device` knows, in alphabetical order."""
    return sorted(path.stem for path in _PROFILES.glob("*.yaml"))


def get_device(name: str) -> DeviceSpec:
    """The device called ``name`` (see :func:`list_devices`)."""
    path = _PROFILES / f"{name}.yaml"
    # A name, not a path: nothing outside the profiles directory.
    if Path(name).name != name or not path.is_file():
        known = ", ".join(list_devices())
        raise KeyError(f"no device named {name!r}; the known devices are: {known}")
    return DeviceSpec.from_yaml(path)


def _device(name, topology, qubits, edges, native_gates) -> DeviceSpec:
    return DeviceSpec(
        name=name,
        topology=topology,
        qubits=qubits,
        edges=edges,
        native_gates={gate.lower() for gate in native_gates},
    )


def all_to_all(qubits: int, native_gates: Iterable[str] = _DEFAULT_GATES) -> DeviceSpec:
    """``qubits`` qubits, every pair coupled, as in a trapped-ion machine."""
    edges = [(a, b) for a in range(qubits) for b in range(a + 1, qubits)]
    return _device(f"all_to_all_{qubits}", "all_to_all", qubits, edges, native_gates)


def line(qubits: int, native_gates: Iterable[str] = _DEFAULT_GATES) -> DeviceSpec:
    """``qubits`` qubits in a row, each coupled to the next."""
    edges = [(q, q + 1) for q in range(qubits - 1)]
    return _device(f"line_{qubits}", "linear_chain", qubits, edges, native_gates)


def ring(qubits: int, native_gates: Iterable[str] = _DEFAULT_GATES) -> DeviceSpec:
    """A :func:`line` whose last qubit is also coupled to the first."""
    edges = [(q, q + 1) for q in range(qubits - 1)]
    if qubits > 2:
        edges.append((0, qubits - 1))
    return _device(f"ring_{qubits}", "ring", qubits, edges, native_gates)


def grid(rows: int, columns: int, native_gates: Iterable[str] = _DEFAULT_GATES) -> DeviceSpec:
    """A square lattice, numbered row by row: qubit ``r * columns + c`` is
    coupled to its neighbours to the right and below."""
    edges = []
    for r in range(rows):
        for c in range(columns):
            q = r * columns + c
            if c + 1 < columns:
                edges.append((q, q + 1))
            if r + 1 < rows:
                edges.append((q, q + columns))
    name = f"grid_{rows}x{columns}"
    return _device(name, "grid", rows * columns, edges, native_gates)


def heavy_hex(
    rows: int, columns: int, native_gates: Iterable[str] = ("rz", "sx", "x", "cz")
) -> DeviceSpec:
    """A heavy-hex lattice, laid out and numbered like IBM's Heron r2
    processors, which are ``heavy_hex(8, 16)`` (156 qubits).

    ``rows`` rows of ``columns`` qubits, each coupled to the next in its row,
    are joined by bridge qubits: one at every fourth column, between a
    qubit and the one below it. The bridges under rows 0, 2, 4… are at columns
    3, 7, 11…, those under rows 1, 3, 5… at columns 1, 5, 9…. Qubits are
    numbered row by row, each row followed by the bridges below it.
    """
    if rows < 1 or columns < 1:
        raise ValueError("a heavy-hex lattice needs at least one row and one column")
    edges = []
    start = 0  # the first qubit of the current row
    for r in range(rows):
        edges += [(start + c, start + c + 1) for c in range(columns - 1)]
        if r + 1 == rows:
            start += columns
            break
        bridged = range(3 if r % 2 == 0 else 1, columns, 4)
        below = start + columns + len(bridged)
        for i, c in enumerate(bridged):
            bridge = start + columns + i
            edges += [(start + c, bridge), (bridge, below + c)]
        start = below
    edges.sort()
    return _device(f"heavy_hex_{rows}x{columns}", "heavy_hex", start, edges, native_gates)
