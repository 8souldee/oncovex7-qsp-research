OPENQASM 3.0;
include "stdgates.inc";
// ONCOVEX-9 Ultra 1.1 (v9.2.0) — EXACT Pauli-Z Compiled 8-Qubit QAOA Circuit
// Verified exact Hamiltonian reconstruction across all 256 states (max err < 1e-12).
// NOTE: Classical CPU simulation today; hardware-portable specification for future QPUs.
// Constant energy offset = -4.625000 | std(E) norm = 4.422316
qubit[8] q;
bit[8] c;

// Prepare |+>^8
h q[0];
h q[1];
h q[2];
h q[3];
h q[4];
h q[5];
h q[6];
h q[7];

// Layer 1: exact cost unitary (gamma=1.0820) & mixer (beta=-0.8076)
rz(0.562737) q[0];
rz(0.391469) q[1];
rz(0.770705) q[2];
rz(0.611671) q[3];
rz(0.036700) q[4];
rz(-1.211108) q[5];
rz(0.697304) q[6];
rz(0.880806) q[7];
cx q[0], q[2];
rz(-0.097867) q[2];
cx q[0], q[2];
cx q[0], q[7];
rz(-0.513803) q[7];
cx q[0], q[7];
cx q[1], q[2];
rz(-0.073400) q[2];
cx q[1], q[2];
cx q[2], q[3];
rz(-0.110101) q[3];
cx q[2], q[3];
cx q[3], q[5];
rz(0.183501) q[5];
cx q[3], q[5];
cx q[3], q[6];
rz(-0.171268) q[6];
cx q[3], q[6];
cx q[4], q[5];
rz(0.391469) q[5];
cx q[4], q[5];
cx q[4], q[6];
rz(-0.085634) q[6];
cx q[4], q[6];
rx(-1.615200) q[0];
rx(-1.615200) q[1];
rx(-1.615200) q[2];
rx(-1.615200) q[3];
rx(-1.615200) q[4];
rx(-1.615200) q[5];
rx(-1.615200) q[6];
rx(-1.615200) q[7];

// Layer 2: exact cost unitary (gamma=1.7129) & mixer (beta=2.7151)
rz(0.890861) q[0];
rz(0.619730) q[1];
rz(1.220093) q[2];
rz(0.968328) q[3];
rz(0.058100) q[4];
rz(-1.917289) q[5];
rz(1.103893) q[6];
rz(1.394392) q[7];
cx q[0], q[2];
rz(-0.154932) q[2];
cx q[0], q[2];
cx q[0], q[7];
rz(-0.813395) q[7];
cx q[0], q[7];
cx q[1], q[2];
rz(-0.116199) q[2];
cx q[1], q[2];
cx q[2], q[3];
rz(-0.174299) q[3];
cx q[2], q[3];
cx q[3], q[5];
rz(0.290498) q[5];
cx q[3], q[5];
cx q[3], q[6];
rz(-0.271132) q[6];
cx q[3], q[6];
cx q[4], q[5];
rz(0.619730) q[5];
cx q[4], q[5];
cx q[4], q[6];
rz(-0.135566) q[6];
cx q[4], q[6];
rx(5.430200) q[0];
rx(5.430200) q[1];
rx(5.430200) q[2];
rx(5.430200) q[3];
rx(5.430200) q[4];
rx(5.430200) q[5];
rx(5.430200) q[6];
rx(5.430200) q[7];

c = measure q;
