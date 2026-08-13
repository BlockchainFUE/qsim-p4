// ghz3.qasm - the three-qubit GHZ state (|000> + |111>)/sqrt(2).
//
// Left unmeasured on purpose: it is the example used to check amplitudes rather
// than outcomes, and a state vector dump of it is easy to read by eye.

OPENQASM 2.0;
include "qelib1.inc";

qreg q[3];

h q[0];
cx q[0],q[1];
cx q[1],q[2];
