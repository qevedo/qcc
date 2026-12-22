"""Write the IBM device profiles in ``qevedo/compiler/profiles`` from the
device snapshots that ship with ``qiskit-ibm-runtime`` (its fake backends).

    pip install qiskit-ibm-runtime
    python tools/make_ibm_profiles.py

Each profile holds the device's coupled pairs and the gates QCC compiles to.
Couplings of a live device can differ from its snapshot (a pair may be out of
service): ``qevedo.compiler.qiskit.device_from_backend`` reads the live ones.
"""

from __future__ import annotations

from pathlib import Path

import qiskit_ibm_runtime
from qiskit_ibm_runtime import fake_provider

from qevedo.compiler.qiskit import device_from_backend

PROFILES = Path(__file__).resolve().parents[1] / "qevedo" / "compiler" / "profiles"
SNAPSHOTS = [
    "FakeAachen",
    "FakeBoston",
    "FakeFez",
    "FakeKingston",
    "FakeMarrakesh",
    "FakeMiami",
    "FakePittsburgh",
    "FakeSherbrooke",
    "FakeTorino",
]


def main() -> None:
    for snapshot in SNAPSHOTS:
        backend = getattr(fake_provider, snapshot)()
        name = backend.name.replace("fake_", "ibm_")
        device = device_from_backend(backend, name=name, calibrated=False)
        processor = backend.processor_type
        family = f"{processor['family']} r{processor['revision']}"
        lines = [
            f"# Written by tools/make_ibm_profiles.py from {snapshot} of",
            f"# qiskit-ibm-runtime {qiskit_ibm_runtime.__version__}.",
            f"name: {name}",
            f"description: IBM {family}, {device.qubits} superconducting qubits",
            f"topology: {device.topology}",
            f"qubits: {device.qubits}",
            f"directed_edges: {'true' if device.directed_edges else 'false'}",
            f"native_gates: [{', '.join(sorted(device.native_gates))}]",
            "edges:",
        ]
        lines += [f"  - [{a}, {b}]" for a, b in device.edges]
        (PROFILES / f"{name}.yaml").write_text("\n".join(lines) + "\n", encoding="utf-8")
        print(name, device.qubits, len(device.edges), sorted(device.native_gates))


if __name__ == "__main__":
    main()
