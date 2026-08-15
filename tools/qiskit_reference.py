#!/usr/bin/env python3
"""Write a Qiskit state vector in the format host/study/error_study.c reads.

The point of going through a file rather than reimplementing anything is that
both simulators are handed *the same OpenQASM text*. A disagreement is then
about the gates, not about two people transcribing one circuit into two
languages - which is the failure mode a hand-written comparison invites, and the
one that makes a green cross-check worthless.

    tools/qiskit_reference.py --qasm circuits/qft3.qasm --out ref.bin
    build/error_study --qasm circuits/qft3.qasm --compare ref.bin

Two things this comparison has to get right, both of them documented in
CLAUDE.md before Qiskit was ever installed:

  * qubit order. Qiskit prints bitstrings most significant first, but its
    Statevector array is indexed with qubit 0 as the least significant bit,
    which is the convention this project uses. So the arrays line up directly
    and nothing is reversed here. If they did not, every amplitude would be
    permuted and the error would be enormous rather than subtle.

  * global phase. qelib1.inc defines rz(phi) as u1(phi); Qiskit's loader maps rz
    to its RZGate instead, and the two differ by exp(-i*phi/2). That is
    unobservable in any measurement and perfectly visible in an amplitude
    comparison, so error_study reports the distance both raw and after dividing
    out the best-fit global phase. A circuit with rz in it is expected to differ
    in the first and agree in the second.

The dump is little-endian doubles, real parts then imaginary parts, behind a
20-byte header - the same file the double-precision build writes.
"""

import argparse
import struct
import sys

MAGIC = b"QSIMSTATE001"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--qasm", required=True, help="OpenQASM 2.0 circuit")
    parser.add_argument("--out", required=True, help="state vector dump to write")
    parser.add_argument("--print-gates", action="store_true",
                        help="list what Qiskit made of the circuit")
    args = parser.parse_args()

    try:
        from qiskit import qasm2
        from qiskit.quantum_info import Statevector
    except ImportError:
        print("qiskit is not installed; try .venv/bin/python", file=sys.stderr)
        return 2

    try:
        circuit = qasm2.load(
            args.qasm, custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS)
    except Exception as exc:  # qasm2 raises several unrelated types
        print(f"{args.qasm}: {exc}", file=sys.stderr)
        return 1

    if args.print_gates:
        for instruction in circuit.data:
            qubits = [circuit.find_bit(q).index for q in instruction.qubits]
            print(f"  {instruction.operation.name}"
                  f"{list(instruction.operation.params)} {qubits}")

    state = Statevector(circuit)
    data = state.data

    with open(args.out, "wb") as handle:
        handle.write(MAGIC)
        handle.write(struct.pack("<II", circuit.num_qubits, 0))
        # tobytes() on a complex array would interleave the parts; the format
        # keeps them apart, as the simulator does in memory.
        handle.write(data.real.astype("<f8").tobytes())
        handle.write(data.imag.astype("<f8").tobytes())

    print(f"{args.qasm}: {circuit.num_qubits} qubits, "
          f"{len(circuit.data)} instructions, global phase "
          f"{float(circuit.global_phase):.6f} -> {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
