"""QCC, the Quantum Compiler Collection (`qevedo.compiler`)."""

from importlib.metadata import PackageNotFoundError
from importlib.metadata import version as _version

from qevedo.compiler.compiler import CompileOptions, compile_circuit, compile_file, compile_source
from qevedo.compiler.device import DeviceSpec
from qevedo.compiler.devices import get_device, list_devices
from qevedo.compiler.emit.qasm import emit_qasm
from qevedo.compiler.frontend.qasm import QasmFrontendError, parse_qasm
from qevedo.compiler.ir import Circuit, Instruction
from qevedo.compiler.passes.decompose import LoweringError

__all__ = [
    "Circuit",
    "Instruction",
    "LoweringError",
    "CompileOptions",
    "DeviceSpec",
    "QasmFrontendError",
    "compile_circuit",
    "compile_file",
    "compile_source",
    "emit_qasm",
    "get_device",
    "list_devices",
    "parse_qasm",
]
try:
    __version__ = _version("qevedo-compiler")
except PackageNotFoundError:  # pragma: no cover - a source tree that is not installed
    __version__ = "0+unknown"
