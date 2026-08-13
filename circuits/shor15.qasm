// shor15.qasm - Shor's algorithm factoring 15 with base a = 7.
//
// The quantum half only: phase estimation on the map U|y> = |7y mod 15>. What
// comes out is a measured value y over 4 bits, from which the classical half
// (continued fractions, then gcd) recovers the period and the factors - see
// host/tests/test_shor.c.
//
// Registers
// ---------
//   q[0..3]  counting register, 4 qubits, so phases are estimated as y/16
//   q[4..7]  work register, 4 qubits, holding a number mod 15, LSB at q[4]
//   c[0..3]  the measured counting register, c[j] from q[j], so the value is
//            sum_j c[j] * 2^j
//
// Why a = 7 needs no arithmetic circuit
// ------------------------------------
// Multiplication by 2 mod 15 is a one-place rotation of the four bits, because
// 16 = 1 mod 15. Multiplication by 8 is the rotation the other way, since
// 8 = 2^-1 mod 15. And 7 = -8 mod 15, so multiplying by 7 is that rotation
// followed by taking the complement of all four bits, which is y -> 15 - y.
// Both are permutations of the basis, so the controlled version is three
// Fredkin gates and four CNOTs and nothing here is approximate.
//
// The order of 7 mod 15 is 4: 7, 4, 13, 1. So U^4 is the identity, and the two
// last blocks below (U^4 and U^8) do nothing. They are written out anyway,
// because a phase-estimation circuit that skipped them would be a circuit for
// this particular period rather than an implementation of the algorithm.
//
// Expected outcome: y is 0, 4, 8 or 12, each with probability 1/4, exactly.

OPENQASM 2.0;
include "qelib1.inc";

qreg q[8];
creg c[4];

// Controlled multiplication by 7 mod 15, on the four work qubits w0..w3.
gate cmul7 ctl, w0, w1, w2, w3
{
    cswap ctl,w0,w1;
    cswap ctl,w1,w2;
    cswap ctl,w2,w3;
    cx ctl,w0;
    cx ctl,w1;
    cx ctl,w2;
    cx ctl,w3;
}

// The work register starts at |1>, the identity of the multiplicative group.
x q[4];

h q[0];
h q[1];
h q[2];
h q[3];

barrier q;

// q[0] controls U^1
cmul7 q[0],q[4],q[5],q[6],q[7];

// q[1] controls U^2
cmul7 q[1],q[4],q[5],q[6],q[7];
cmul7 q[1],q[4],q[5],q[6],q[7];

// q[2] controls U^4
cmul7 q[2],q[4],q[5],q[6],q[7];
cmul7 q[2],q[4],q[5],q[6],q[7];
cmul7 q[2],q[4],q[5],q[6],q[7];
cmul7 q[2],q[4],q[5],q[6],q[7];

// q[3] controls U^8
cmul7 q[3],q[4],q[5],q[6],q[7];
cmul7 q[3],q[4],q[5],q[6],q[7];
cmul7 q[3],q[4],q[5],q[6],q[7];
cmul7 q[3],q[4],q[5],q[6],q[7];
cmul7 q[3],q[4],q[5],q[6],q[7];
cmul7 q[3],q[4],q[5],q[6],q[7];
cmul7 q[3],q[4],q[5],q[6],q[7];
cmul7 q[3],q[4],q[5],q[6],q[7];

barrier q;

// Inverse QFT over the counting register. The leading swaps undo the bit
// reversal the transform introduces, so c reads as an ordinary binary number.
swap q[0],q[3];
swap q[1],q[2];

h q[0];
cu1(-pi/2) q[0],q[1];
h q[1];
cu1(-pi/4) q[0],q[2];
cu1(-pi/2) q[1],q[2];
h q[2];
cu1(-pi/8) q[0],q[3];
cu1(-pi/4) q[1],q[3];
cu1(-pi/2) q[2],q[3];
h q[3];

barrier q;

measure q[0] -> c[0];
measure q[1] -> c[1];
measure q[2] -> c[2];
measure q[3] -> c[3];
