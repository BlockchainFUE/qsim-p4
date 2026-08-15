// gate_zoo.qasm - every gate the parser supports, in one circuit.
//
// Not a useful computation: a cross-check. Each gate appears at least once, on
// operands chosen so that no two gates commute their way out of a mistake, and
// the register starts in a state where every amplitude is non-zero so that no
// matrix entry goes unexercised.
//
// Its purpose is to be run by two simulators and compared. If our mapping of a
// qelib1 name onto a kernel disagrees with anyone else's, this is the circuit
// where it shows.
//
// No measurement, on purpose: a state vector is only defined for a unitary
// circuit, and comparing two of them is the whole point.

OPENQASM 2.0;
include "qelib1.inc";

qreg q[4];

// spread amplitude everywhere first
h q[0];
h q[1];
h q[2];
h q[3];
t q[1];
ry(0.31) q[2];

// the single-qubit set
u3(0.83,1.17,-0.41) q[0];
u2(0.55,-0.62) q[1];
u1(0.37) q[2];
u0(1) q[3];
id q[0];
x q[1];
y q[2];
z q[3];
s q[0];
sdg q[1];
t q[2];
tdg q[3];
rx(0.83) q[0];
ry(1.17) q[1];
rz(-0.41) q[2];
p(0.55) q[3];

// two-qubit, in both operand orders so the loop nest is covered both ways
cx q[0],q[1];
cx q[3],q[2];
cy q[1],q[2];
cz q[2],q[3];
ch q[3],q[0];
crx(0.83) q[0],q[2];
cry(1.17) q[2],q[0];
crz(-0.41) q[1],q[3];
cu1(0.55) q[3],q[1];
cp(0.29) q[0],q[3];
cu3(0.83,1.17,-0.41) q[1],q[0];
swap q[0],q[2];

// three-qubit
ccx q[0],q[1],q[2];
cswap q[3],q[0],q[1];

// and a user-defined gate, expanded by the parser rather than by qelib1
gate mygate(t1) a,b {
  rz(t1) a;
  cx a,b;
  rz(-t1) b;
  cx a,b;
}
mygate(0.47) q[2],q[3];
