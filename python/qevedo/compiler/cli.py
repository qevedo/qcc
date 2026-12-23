"""QCC command-line interface."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from qevedo.compiler.compiler import KEEP, CompileOptions, compile_file
from qevedo.compiler.device import DeviceSpec, default_device
from qevedo.compiler.devices import get_device, list_devices
from qevedo.compiler.emit.qasm import emit_qasm
from qevedo.compiler.frontend.qasm import QasmFrontendError
from qevedo.compiler.passes.decompose import LoweringError


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="qcc", description="Quantum Compiler Collection")
    sub = parser.add_subparsers(dest="command", required=True)

    compile_cmd = sub.add_parser("compile", help="Compile an OpenQASM 2 or 3 circuit")
    compile_cmd.add_argument("input", type=Path, help="Input .qasm file")
    compile_cmd.add_argument("-o", "--output", type=Path, required=True, help="Output .qasm file")
    compile_cmd.add_argument(
        "--device",
        default=None,
        help="A device's name (see `qcc devices`) or a device profile YAML "
        "(default: built-in all-to-all)",
    )
    compile_cmd.add_argument(
        "--qasm-version",
        choices=["2", "3"],
        default="2",
        help="OpenQASM version of the output (default: 2)",
    )
    compile_cmd.add_argument(
        "-I",
        "--include",
        action="append",
        default=[],
        type=Path,
        metavar="DIR",
        help="Directory searched by include statements (repeatable)",
    )
    compile_cmd.add_argument(
        "--relabel-outputs",
        action="store_true",
        help="Elide SWAP gates even when qubits' states then end on other wires "
        "(printed to stderr)",
    )
    compile_cmd.add_argument(
        "--keep",
        choices=KEEP,
        default="unitary",
        help="What the result must keep: the whole unitary (default), the state "
        "reached from |0...0>, or the counts (outcome distribution) from |0...0>",
    )
    compile_cmd.add_argument(
        "--stats",
        action="store_true",
        help="Print gate counts and depth to stderr",
    )

    sub.add_parser("devices", help="List the devices QCC ships profiles for")

    args = parser.parse_args(argv)
    if args.command == "compile":
        return _run_compile(args)
    if args.command == "devices":
        for name in list_devices():
            device = get_device(name)
            gates = ", ".join(sorted(device.native_gates))
            about = device.description or device.topology
            print(f"{name:20} {device.qubits:4} qubits  {gates:18} {about}")
        return 0
    return 1


def _device(spec: str | None) -> DeviceSpec:
    """The device a ``--device`` value names: a profile file, or a shipped device."""
    if spec is None:
        return default_device()
    if Path(spec).is_file():
        return DeviceSpec.from_yaml(spec)
    return get_device(spec)


def _run_compile(args: argparse.Namespace) -> int:
    try:
        device = _device(args.device)
    except KeyError as error:
        print(f"qcc: {error.args[0]}", file=sys.stderr)
        return 1
    try:
        options = CompileOptions(
            device=device,
            include_paths=args.include,
            relabel_outputs=args.relabel_outputs,
            keep=args.keep,
        )
        compiled = compile_file(args.input, options)
    except (QasmFrontendError, LoweringError) as error:
        print(f"qcc: {error}", file=sys.stderr)
        return 1
    output = emit_qasm(compiled, version=f"{args.qasm_version}.0")
    args.output.write_text(output + "\n", encoding="utf-8")
    if compiled.initial_layout:
        placed = ", ".join(
            f"{q.label()} on {p.label()}"
            for q, p in sorted(
                compiled.initial_layout.items(), key=lambda item: (item[0].register, item[0].index)
            )
        )
        print(f"initial layout: {placed}", file=sys.stderr)
    if compiled.output_permutation:
        moved = ", ".join(
            f"{q.label()} on {w.label()}"
            for q, w in sorted(
                compiled.output_permutation.items(), key=lambda item: (item[0].register, item[0].index)
            )
        )
        label = "final layout" if compiled.initial_layout else "output permutation"
        print(f"{label}: {moved}", file=sys.stderr)
    if args.stats:
        counts = compiled.gate_counts()
        print(f"device: {device.name}", file=sys.stderr)
        print(f"depth: {compiled.depth()}", file=sys.stderr)
        print(f"2q_gates: {compiled.two_qubit_gate_count()}", file=sys.stderr)
        print(f"gates: {counts}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
