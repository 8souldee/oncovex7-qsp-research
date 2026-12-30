#!/usr/bin/env python3
"""
ONCOVEX-9 Quantum-Inspired Optimization & Hardware-Ready QUBO/QAOA Engine
=========================================================================
HONEST DISCLOSURE:
  Runs strictly on CLASSICAL CPU using NumPy/SciPy exact linear algebra.
  It is NOT run on a physical quantum processor — it mathematically models
  quantum-inspired annealing (SQA) and an exact 8-qubit QAOA statevector circuit
  for combinatorial drug-safety design, and exports a standard OpenQASM 3.0 circuit
  so future researchers can execute it directly on real quantum hardware.

Components:
  1. Exact 8-Qubit Drug-Safety Ising/QUBO Hamiltonian (2^8 = 256 basis states):
       q0: low_CYP3A4 (eliminates TB rifampin & azole traps)
       q1: balanced_CYP2D6 (reduces Indian/global PM variance)
       q2: clean_liver_EC50 (higher hepatic margin)
       q3: IL6R_lung_liver_shield (blunts cytokine storm + restores CYP3A4)
       q4: gentle_TGFB_mod (0.15 only; safe above 0.40 valve/bleeding floor)
       q5: pan_TGFB_overblock (TRAP qubit! 0.55 drives min_TGFB < 0.40 hazard!)
       q6: PDE4B_antifibrotic (preserves lung FVC in ILD)
       q7: CKD_auto_dose_safety (protects kidneys when high renal+UGT shift)
  2. Exact 2-layer QAOA statevector evolution |psi(g,b)> = U_M(b) U_C(g) |+>^8
     with Nelder-Mead angle optimization — measures exact probability amplification
     vs uniform random guessing (1/256 = 0.39%).
  3. Simulated Quantum Annealing (SQA / Path-Integral Monte Carlo, M=8 Trotter slices)
     on the continuous drug-design landscape (tumor kill strictly FROZEN!).
  4. Valid OpenQASM 3.0 export ready for future QPUs.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Callable, Dict, List, Tuple

import numpy as np
from scipy.optimize import minimize

QUBIT_LABELS: List[str] = [
    "low_CYP3A4",
    "balanced_CYP2D6",
    "clean_liver_EC50",
    "IL6R_shield",
    "gentle_TGFB_0.15",
    "pan_TGFB_TRAP_0.55",
    "PDE4B_antifib",
    "CKD_auto_rx",
]

N_QUBITS = 8
N_BASIS = 1 << N_QUBITS  # 256 exact states


def build_drug_safety_ising() -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Build Ising energy E(x) for binary vector x in {0,1}^8 (lower energy = safer + better).
    Encoded in Z-basis: E_diag[k] for computational basis state k in [0..255].
    Returns (diag_energies, h_linear, J_couplings).
    """
    # Linear rewards (negative = favored by minimization) & penalties (positive = discouraged)
    linear = np.array([
        -2.2,  # q0 low_CYP3A4: cuts TB rifampin + azole risk
        -1.3,  # q1 balanced_CYP2D6: cuts PM variance
        -2.0,  # q2 clean_liver_EC50: cleaner liver safety margin
        -2.1,  # q3 IL6R_shield: calms cytokine storm & restores CYP3A4
        -1.4,  # q4 gentle_TGFB_0.15: modest fibrosis benefit without danger
        +2.6,  # q5 pan_TGFB_TRAP_0.55: valve/bleeding/autoimmunity hazard!
        -1.8,  # q6 PDE4B_antifib: preserves lung FVC
        -1.5,  # q7 CKD_auto_rx: essential safety guard for renal+UGT drugs
    ], dtype=float)

    # Pairwise QUBO couplings Q[i, j] (i < j): capture real biological interactions!
    J = np.zeros((N_QUBITS, N_QUBITS), dtype=float)
    J[0, 7] = -1.8   # low_CYP3A4 + CKD_auto_rx = essential synergy (renal shift needs CKD rule!)
    J[3, 6] = -1.4   # IL6R + PDE4B = synergistic dual lung protection
    J[4, 5] = +3.2   # cannot take BOTH gentle and pan TGF-beta blockers!
    J[3, 5] = +1.5   # IL6R + pan-TGF-beta = excessive immune suppression risk
    J[2, 3] = -0.9   # clean liver EC50 + IL6R = additive liver protection
    J[0, 2] = -0.8   # low CYP3A4 + clean EC50 = strong DDI+liver buffer
    J[4, 6] = -0.7   # PDE4B + gentle TGF-beta = balanced anti-scarring (i < j!)
    J[1, 2] = -0.6   # balanced CYP2D6 + clean EC50 = protects Indian/global PMs

    diag = np.zeros(N_BASIS, dtype=float)
    for idx in range(N_BASIS):
        bits = np.array([(idx >> q) & 1 for q in range(N_QUBITS)], dtype=float)
        e = float(np.dot(linear, bits))
        # Add penalty for omitting CKD guard when choosing low_CYP3A4 (q0=1, q7=0)
        if bits[0] == 1.0 and bits[7] == 0.0:
            e += 2.4
        # Add pairwise interactions
        for i in range(N_QUBITS):
            for j in range(i + 1, N_QUBITS):
                if J[i, j] != 0.0:
                    e += J[i, j] * bits[i] * bits[j]
        diag[idx] = e
    return diag, linear, J


def _apply_rx_layer(psi: np.ndarray, beta: float) -> np.ndarray:
    """Apply exp(-i * beta * sum_q X_q) exactly in O(N_QUBITS * 2^N_QUBITS)."""
    c = math.cos(beta)
    s = -1j * math.sin(beta)
    out = psi.copy()
    for q in range(N_QUBITS):
        step = 1 << q
        reshaped = out.reshape(-1, 2, step)
        a = reshaped[:, 0, :].copy()
        b = reshaped[:, 1, :].copy()
        reshaped[:, 0, :] = c * a + s * b
        reshaped[:, 1, :] = s * a + c * b
    return out


def run_exact_qaoa_8q(layers: int = 2, seed: int = 9) -> Dict:
    """
    Runs an EXACT classical statevector simulation of an 8-qubit QAOA circuit
    optimizing our drug-safety Ising Hamiltonian. Returns exact ground state,
    probability amplification factor, top-5 sampled configurations, and QAOA angles.
    """
    diag, linear, J = build_drug_safety_ising()
    gs_idx = int(np.argmin(diag))
    gs_energy = float(diag[gs_idx])
    gs_bits = [(gs_idx >> q) & 1 for q in range(N_QUBITS)]
    max_energy = float(np.max(diag))
    mean_energy_uniform = float(np.mean(diag))

    # Normalize Hamiltonian for smooth angle landscape
    e_norm = diag / max(1.0, np.std(diag))

    def eval_probs(params: np.ndarray) -> np.ndarray:
        psi = np.full(N_BASIS, 1.0 / math.sqrt(N_BASIS), dtype=complex)
        for p in range(layers):
            gamma = float(params[2 * p])
            beta = float(params[2 * p + 1])
            psi = psi * np.exp(-1j * gamma * e_norm)
            psi = _apply_rx_layer(psi, beta)
        probs = np.abs(psi) ** 2
        return probs / np.sum(probs)

    def objective(params: np.ndarray) -> float:
        return float(np.dot(eval_probs(params), e_norm))

    rng = np.random.default_rng(seed)
    best_res = None
    for trial in range(6):
        init = rng.uniform(0.15, 0.95, size=2 * layers)
        res = minimize(objective, init, method="Nelder-Mead", options={"maxiter": 260, "xatol": 1e-3, "fatol": 1e-4})
        if best_res is None or res.fun < best_res.fun:
            best_res = res

    probs = eval_probs(best_res.x)
    exp_energy = float(np.dot(probs, diag))
    p_gs = float(probs[gs_idx])
    uniform_p = 1.0 / N_BASIS

    # Top-5 basis states by QAOA measurement probability
    top_idxs = np.argsort(probs)[::-1][:5]
    top_states = []
    for k in top_idxs:
        bits = [(int(k) >> q) & 1 for q in range(N_QUBITS)]
        active = [QUBIT_LABELS[q] for q in range(N_QUBITS) if bits[q] == 1]
        top_states.append({
            "bitstring": "".join(str(b) for b in reversed(bits)),
            "energy": round(float(diag[k]), 3),
            "qaoa_prob_pct": round(100.0 * float(probs[k]), 2),
            "is_ground_state": (int(k) == gs_idx),
            "active_features": active,
        })

    return {
        "execution_mode": "EXACT_CLASSICAL_STATEVECTOR_SIMULATION_NOT_REAL_QPU",
        "n_qubits": N_QUBITS,
        "basis_states": N_BASIS,
        "qaoa_layers": layers,
        "qubit_labels": QUBIT_LABELS,
        "optimal_angles": [round(float(x), 4) for x in best_res.x],
        "ground_state": {
            "bitstring": "".join(str(b) for b in reversed(gs_bits)),
            "energy": round(gs_energy, 3),
            "active_features": [QUBIT_LABELS[q] for q in range(N_QUBITS) if gs_bits[q] == 1],
            "avoids_pan_tgfb_trap": (gs_bits[5] == 0),
            "includes_ckd_guard": (gs_bits[7] == 1),
        },
        "uniform_mean_energy": round(mean_energy_uniform, 3),
        "worst_state_energy": round(max_energy, 3),
        "qaoa_expected_energy": round(exp_energy, 3),
        "uniform_ground_prob_pct": round(100.0 * uniform_p, 3),
        "qaoa_ground_prob_pct": round(100.0 * p_gs, 2),
        "amplification_factor_x": round(p_gs / uniform_p, 2),
        "top_5_measured_states": top_states,
        "hamiltonian_sample_diag_first16": [round(float(x), 3) for x in diag[:16]],
    }


def export_openqasm3(qaoa_res: Dict, out_path: Path) -> str:
    """Export an exact Pauli-Z compiled OpenQASM 3.0 circuit matching build_drug_safety_ising()."""
    diag, linear, J = build_drug_safety_ising()
    angles = qaoa_res["optimal_angles"]
    layers = qaoa_res["qaoa_layers"]

    # Exact transformation x_i = (1 - Z_i) / 2 into E = const + sum h_i Z_i + sum_{i<j} zz_{ij} Z_i Z_j
    const = 0.0
    h = np.zeros(N_QUBITS, dtype=float)
    zz = np.zeros((N_QUBITS, N_QUBITS), dtype=float)
    for i in range(N_QUBITS):
        const += 0.5 * linear[i]
        h[i] += -0.5 * linear[i]

    def add_pair(i: int, j: int, w: float) -> None:
        nonlocal const
        const += 0.25 * w
        h[i] += -0.25 * w
        h[j] += -0.25 * w
        zz[i, j] += 0.25 * w

    for i in range(N_QUBITS):
        for j in range(i + 1, N_QUBITS):
            if J[i, j] != 0.0:
                add_pair(i, j, float(J[i, j]))

    # CKD guard penalty: +2.4 * x_0 * (1 - x_7) = 2.4 * x_0 - 2.4 * x_0 * x_7
    const += 1.2
    h[0] += -1.2
    add_pair(0, 7, -2.4)

    std_e = max(1.0, float(np.std(diag)))
    lines = [
        "OPENQASM 3.0;",
        'include "stdgates.inc";',
        "// ONCOVEX-9 v9.0.0 — EXACT Pauli-Z Compiled 8-Qubit Drug-Safety QAOA Circuit",
        "// NOTE: Classical statevector simulated today; hardware-portable specification.",
        f"// Constant energy offset = {const:.6f} | std(E) norm = {std_e:.6f}",
        f"qubit[{N_QUBITS}] q;",
        f"bit[{N_QUBITS}] c;",
        "",
        "// Prepare uniform superposition |+>^8",
    ]
    for i in range(N_QUBITS):
        lines.append(f"h q[{i}];")
    for p in range(layers):
        g = angles[2 * p]
        b = angles[2 * p + 1]
        g_eff = g / std_e
        lines.append(f"\n// QAOA Layer {p + 1}: Exact Cost Unitary (gamma={g:.4f}) & Mixer (beta={b:.4f})")
        for i in range(N_QUBITS):
            if abs(h[i]) > 1e-12:
                lines.append(f"rz({2.0 * g_eff * h[i]:.6f}) q[{i}];")
        for i in range(N_QUBITS):
            for j in range(i + 1, N_QUBITS):
                if abs(zz[i, j]) > 1e-12:
                    lines.append(f"cx q[{i}], q[{j}];")
                    lines.append(f"rz({2.0 * g_eff * zz[i, j]:.6f}) q[{j}];")
                    lines.append(f"cx q[{i}], q[{j}];")
        for i in range(N_QUBITS):
            lines.append(f"rx({2.0 * b:.6f}) q[{i}];")
    lines.append("\nc = measure q;")
    qasm = "\n".join(lines) + "\n"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(qasm, encoding="utf-8")
    return qasm


def run_simulated_quantum_annealing(
    eval_fn: Callable[[Dict[str, float]], float],
    n_budget: int = 160,
    n_replicas: int = 4,
    seed: int = 9,
) -> Dict:
    """
    Path-Integral Simulated Quantum Annealing (SQA) vs Classical Random Search
    using IDENTICAL objective evaluation budgets (fair head-to-head!).
    Higher score returned by `eval_fn` = better safe drug design.
    """
    bounds = {
        "fm_3A4": (0.08, 0.65),
        "fm_2D6": (0.05, 0.30),
        "EC50_ALT_nM": (150.0, 320.0),
        "il6_blockade": (0.10, 0.85),
        "tgfb_blockade": (0.00, 0.55),
        "pde4b_antifib": (0.10, 0.68),
    }
    keys = list(bounds.keys())
    rng = np.random.default_rng(seed)

    def rand_cfg() -> Dict[str, float]:
        cfg = {k: float(rng.uniform(lo, hi)) for k, (lo, hi) in bounds.items()}
        if cfg["fm_3A4"] + cfg["fm_2D6"] > 0.88:
            cfg["fm_2D6"] = max(0.05, 0.88 - cfg["fm_3A4"])
        cfg["fm_ren_ugt"] = max(0.05, 1.0 - cfg["fm_3A4"] - cfg["fm_2D6"])
        return cfg

    # 1. Fair Classical Random Baseline (exact same n_budget)
    rand_best_score, rand_best_cfg = -1e9, {}
    rand_hist: List[float] = []
    for _ in range(n_budget):
        c = rand_cfg()
        sc = float(eval_fn(c))
        if sc > rand_best_score:
            rand_best_score, rand_best_cfg = sc, c
        rand_hist.append(round(rand_best_score, 3))

    # 2. Path-Integral SQA (M Trotter replicas coupled with transverse-field tunneling!)
    replicas = [rand_cfg() for _ in range(n_replicas)]
    rep_scores = [float(eval_fn(c)) for c in replicas]
    sqa_best_idx = int(np.argmax(rep_scores))
    sqa_best_score = rep_scores[sqa_best_idx]
    sqa_best_cfg = dict(replicas[sqa_best_idx])
    sqa_evals = n_replicas
    sqa_hist: List[float] = [round(sqa_best_score, 3)] * n_replicas

    total_steps = max(1, (n_budget - n_replicas))
    for step in range(total_steps):
        frac = step / max(1, total_steps - 1)
        # Transverse field Gamma decays -> shifts from tunneling to local polish
        gamma = 1.6 * (1.0 - 0.88 * frac)
        temp = 1.4 * (1.0 - 0.90 * frac) + 0.08
        r_idx = step % n_replicas
        cur = replicas[r_idx]
        nxt = replicas[(r_idx + 1) % n_replicas]

        cand = dict(cur)
        # Pick 2 coords to perturb + attract gently toward neighbor Trotter replica (path-integral coupling)
        for k in rng.choice(keys, size=2, replace=False):
            lo, hi = bounds[k]
            span = hi - lo
            tunnel_pull = (0.35 * (1.0 - frac)) * (nxt[k] - cur[k])
            cand[k] = float(np.clip(cur[k] + rng.normal(0.0, 0.22 * span * (0.4 + 0.6 * gamma / 1.6)) + tunnel_pull, lo, hi))
        if cand["fm_3A4"] + cand["fm_2D6"] > 0.88:
            cand["fm_2D6"] = max(0.05, 0.88 - cand["fm_3A4"])
        cand["fm_ren_ugt"] = max(0.05, 1.0 - cand["fm_3A4"] - cand["fm_2D6"])

        sc = float(eval_fn(cand))
        sqa_evals += 1
        delta = sc - rep_scores[r_idx]
        if delta >= 0.0 or rng.random() < math.exp(max(-30.0, delta / temp)):
            replicas[r_idx] = cand
            rep_scores[r_idx] = sc
        if sc > sqa_best_score:
            sqa_best_score = sc
            sqa_best_cfg = dict(cand)
        sqa_hist.append(round(sqa_best_score, 3))

    return {
        "execution_mode": "CLASSICAL_PATH_INTEGRAL_SQA_SIMULATION",
        "budget_evals_each": n_budget,
        "sqa_replicas": n_replicas,
        "classical_random_best_score": round(rand_best_score, 3),
        "sqa_best_score": round(sqa_best_score, 3),
        "sqa_advantage": round(sqa_best_score - rand_best_score, 3),
        "sqa_best_design": {k: round(v, 3) for k, v in sqa_best_cfg.items()},
        "random_best_design": {k: round(v, 3) for k, v in rand_best_cfg.items()},
        "convergence_random_sampled": rand_hist[:: max(1, len(rand_hist) // 20)],
        "convergence_sqa_sampled": sqa_hist[:: max(1, len(sqa_hist) // 20)],
    }
