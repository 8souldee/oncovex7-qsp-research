OPENQASM 3.0;
include "stdgates.inc";
// ONCOVEX-9 v9.0.0 — 8-Qubit Drug-Safety QAOA Circuit (Future-QPU Ready)
// NOTE: Classical statevector simulated today; hardware-portable specification.
qubit[8] q;
bit[8] c;

// Prepare uniform superposition |+>^8
h q[0];
h q[1];
h q[2];
h q[3];
h q[4];
h q[5];
h q[6];
h q[7];

// QAOA Layer 1: Cost Unitary (gamma=1.0820) & Mixer (beta=-0.8076)
rz(2.1640) q[0];
rz(2.1640) q[1];
rz(2.1640) q[2];
rz(2.1640) q[3];
rz(2.1640) q[4];
rz(2.1640) q[5];
rz(2.1640) q[6];
rz(2.1640) q[7];
cx q[0], q[7];
rz(-0.9738) q[7];
cx q[0], q[7];
cx q[3], q[6];
rz(-0.7574) q[6];
cx q[3], q[6];
cx q[4], q[5];
rz(1.7312) q[5];
cx q[4], q[5];
cx q[3], q[5];
rz(0.8115) q[5];
cx q[3], q[5];
cx q[2], q[3];
rz(-0.4869) q[3];
cx q[2], q[3];
cx q[0], q[2];
rz(-0.4328) q[2];
cx q[0], q[2];
rx(-1.6152) q[0];
rx(-1.6152) q[1];
rx(-1.6152) q[2];
rx(-1.6152) q[3];
rx(-1.6152) q[4];
rx(-1.6152) q[5];
rx(-1.6152) q[6];
rx(-1.6152) q[7];

// QAOA Layer 2: Cost Unitary (gamma=1.7129) & Mixer (beta=2.7151)
rz(3.4258) q[0];
rz(3.4258) q[1];
rz(3.4258) q[2];
rz(3.4258) q[3];
rz(3.4258) q[4];
rz(3.4258) q[5];
rz(3.4258) q[6];
rz(3.4258) q[7];
cx q[0], q[7];
rz(-1.5416) q[7];
cx q[0], q[7];
cx q[3], q[6];
rz(-1.1990) q[6];
cx q[3], q[6];
cx q[4], q[5];
rz(2.7406) q[5];
cx q[4], q[5];
cx q[3], q[5];
rz(1.2847) q[5];
cx q[3], q[5];
cx q[2], q[3];
rz(-0.7708) q[3];
cx q[2], q[3];
cx q[0], q[2];
rz(-0.6852) q[2];
cx q[0], q[2];
rx(5.4302) q[0];
rx(5.4302) q[1];
rx(5.4302) q[2];
rx(5.4302) q[3];
rx(5.4302) q[4];
rx(5.4302) q[5];
rx(5.4302) q[6];
rx(5.4302) q[7];

c = measure q;
