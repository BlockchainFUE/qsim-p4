// qft3.qasm - three-qubit quantum Fourier transform of the basis state |101>.
//
// Written with cu1 and swap, which is what a transpiler emits for a QFT, and
// therefore a fair small sample of the gate mix this simulator has to run.
//
// The property worth testing does not depend on the sign convention: the QFT of
// any basis state is flat, so all eight output amplitudes must have magnitude
// 1/sqrt(8), i.e. probability 0.125 each.

OPENQASM 2.0;
include "qelib1.inc";

qreg q[3];

// prepare |101>: qubit 0 and qubit 2 set
x q[0];
x q[2];

h q[2];
cu1(pi/2) q[1],q[2];
cu1(pi/4) q[0],q[2];

h q[1];
cu1(pi/2) q[0],q[1];

h q[0];

// the QFT reverses the qubit order; undo it so the output reads normally
swap q[0],q[2];
