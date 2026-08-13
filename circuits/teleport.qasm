// teleport.qasm - quantum teleportation, the standard three-qubit protocol.
//
// The one example here that needs everything the parser has: two classical
// registers, mid-circuit measurement, and gates conditioned on what those
// measurements produced. Whichever of the four outcomes a run lands on, q[2]
// ends up in the state q[0] started in.
//
// The state teleported is u3(0.3, 0.2, 0.1)|0>, so qubit 2 must read 1 with
// probability sin(0.15)^2 = 0.02233, and qubits 0 and 1 are left collapsed.

OPENQASM 2.0;
include "qelib1.inc";

qreg q[3];
creg c0[1];
creg c1[1];

// the state to teleport, on q[0]
u3(0.3,0.2,0.1) q[0];

// entangled pair shared between q[1] and q[2]
h q[1];
cx q[1],q[2];

// Bell measurement on q[0] and q[1]
cx q[0],q[1];
h q[0];
barrier q;
measure q[0] -> c0[0];
measure q[1] -> c1[0];

// corrections, driven by the two classical bits
if (c1 == 1) x q[2];
if (c0 == 1) z q[2];
