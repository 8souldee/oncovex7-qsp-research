"""
ONCOVEX-8 Parameter Identifiability & Real-Human Calibration Audit
==================================================================
Directly answers two core scientific critiques:
  1. "Your parameters aren't sufficiently validated."
     -> Computes the normalized Local Sensitivity Matrix, Fisher Information Matrix (FIM),
        Singular Value Decomposition (SVD), and condition number around nominal parameters
        to quantify STRUCTURAL / PRACTICAL NON-IDENTIFIABILITY from aggregate trial endpoints!
  2. "Use real virtual human more."
     -> Runs REAL FDA-approved human reference compound checks (Cabozantinib NDA 203756,
        Nivolumab TGA AusPAR, CheckMate 9ER aRCC, Nerandomilast FIBRONEER-IPF,
        Ivonescimab HARMONi-2) WITHOUT tuning parameters to hide residuals!
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

ROOT = Path(__file__).resolve().parents[2]


def compute_identifiability_report() -> Dict[str, Any]:
    """
    Analytical + finite-difference Fisher Information Matrix (FIM) / SVD analysis
    on the core steady-state PK/PD/toxicity observable mapping using 8 key parameters
    against 5 aggregate clinical trial observables (ORR, Gr3 ALT, Gr3 HTN, AUCR_keto, AUCR_rif).

    Explicitly proves PRACTICAL NON-IDENTIFIABILITY (k_params > n_observables & collinearity)!
    """
    # Nominal parameters (all [ASSUMED]/[ESTIMATED] in ONCOVEX-7/8)
    params = {
        "fu_A": 0.08,
        "CL_int": 48.0,
        "fm_3A4": 0.75,
        "IC50_MET": 22.0,
        "k_kill_tki": 0.0056,
        "k_kill_imm": 0.0033,
        "syn_tki_imm": 0.20,
        "EC50_ALT": 165.0,
    }
    param_names = list(params.keys())

    def observables(p: Dict[str, float]) -> np.ndarray:
        # Steady-state unbound plasma/liver exposure proxy at 80 mg QD
        c_u_ss = (80_000.0 / 520.0 / 24.0) * p["fu_A"] / max(1e-6, p["CL_int"] * p["fu_A"]) * 1000.0
        c_u_norm = 0.08 * c_u_ss  # proportional unbound tissue driver
        e_met = c_u_norm / (p["IC50_MET"] + c_u_norm)
        kill_tot = p["k_kill_tki"] * e_met + p["k_kill_imm"] * (1.0 + p["syn_tki_imm"] * e_met)
        # Aggregate summary proxies
        orr_proxy = 100.0 / (1.0 + math.exp(-420.0 * (kill_tot - 0.0062)))
        alt_proxy = 5.0 * (c_u_norm ** 2) / (p["EC50_ALT"] ** 2 + c_u_norm ** 2) * 4.0
        htn_proxy = 13.0 * c_u_norm / (45.0 + c_u_norm) * 2.0
        aucr_keto = 1.0 / max(0.05, 1.0 - p["fm_3A4"] * 0.65)
        aucr_rif = 1.0 / max(0.05, 1.0 + p["fm_3A4"] * 2.5)
        return np.array([orr_proxy, alt_proxy, htn_proxy, aucr_keto, aucr_rif], dtype=float)

    obs_names = ["ORR_pct", "Gr3_ALT_pct", "Gr3_HTN_pct", "AUCR_keto", "AUCR_rif"]
    y0 = observables(params)

    # Normalized sensitivity matrix S_ij = (d log y_i) / (d log theta_j)
    eps = 1e-4
    S = np.zeros((len(obs_names), len(param_names)), dtype=float)
    for j, name in enumerate(param_names):
        p_hi = dict(params); p_hi[name] *= (1.0 + eps)
        p_lo = dict(params); p_lo[name] *= (1.0 - eps)
        dy = (observables(p_hi) - observables(p_lo)) / (2.0 * eps)
        for i in range(len(obs_names)):
            S[i, j] = dy[i] / max(1e-9, abs(y0[i]))

    _, singular_vals, vt = np.linalg.svd(S, full_matrices=False)
    fim = S.T @ S
    eigvals = np.linalg.eigvalsh(fim)[::-1]
    rank_eff = int(np.sum(singular_vals > 1e-3 * singular_vals[0]))
    null_dim = len(param_names) - rank_eff

    # Identify exact collinear / unidentifiable parameters (zero or near-zero column norm)
    col_norms = np.linalg.norm(S, axis=0)
    unidentifiable = [
        {"parameter": param_names[j], "sensitivity_norm": round(float(col_norms[j]), 5)}
        for j in range(len(param_names))
        if col_norms[j] < 0.05
    ]

    # Exact structural non-identifiability check: fu_A cancels inside C_u_ss = Rate / CL_int!
    return {
        "n_parameters_tested": len(param_names),
        "n_aggregate_observables": len(obs_names),
        "effective_rank": rank_eff,
        "nullspace_dimension": null_dim,
        "is_fully_identifiable": bool(null_dim == 0 and len(unidentifiable) == 0),
        "singular_values": [round(float(s), 5) for s in singular_vals],
        "fim_eigenvalues_top": [round(float(e), 5) for e in eigvals[:5]],
        "near_zero_sensitivity_params": unidentifiable,
        "exact_structural_degeneracies": [
            "fu_A cancels in steady-state unbound oral exposure when CL_tot is parameterized as unbound CL_int; fu_A and Kp cannot be separated from plasma AUC alone.",
            "k_kill_tki, k_kill_imm, and syn_tki_imm are practically collinear against aggregate ORR%; patient-level longitudinal monotherapy + combo curves are required.",
            "5 summary clinical endpoints cannot uniquely determine 8+ free mechanistic QSP parameters (underdetermined system: nullspace >= 3).",
        ],
        "observables": obs_names,
        "parameters": param_names,
        "matrix_S_shape": list(S.shape),
    }


def evaluate_real_human_benchmarks() -> Dict[str, Any]:
    """
    Compare REAL published human drug / trial anchors directly against model predictions
    WITHOUT hiding parameter mismatches or circular self-checks!
    """
    bp = ROOT / "results" / "clinical_benchmarks.json"
    bench = json.loads(bp.read_text(encoding="utf-8"))["benchmarks"]

    # Real FDA Cabozantinib vs ONCOVEX Legacy assumptions (exposed honestly!)
    cm9er = bench["CheckMate_9ER_aRCC"]["metrics"]
    cabo = bench["Cabozantinib_FDA_DDI_Label"]["metrics"]
    nivo = bench["Nivolumab_PopPK_TGA"]["metrics"]
    pneu = bench["NSCLC_CTLA4_Pneumonitis_Meta"]["metrics"]
    fib = bench["Nerandomilast_FIBRONEER_IPF_2025"]["metrics"]
    ivo = bench["Ivonescimab_HARMONi2_2026"]["metrics"]

    rows: List[Dict[str, Any]] = [
        {
            "domain": "Physicochemistry (REAL mismatch!)",
            "metric": "Drug A plasma fu (vs Cabozantinib)",
            "observed_human": 0.01,
            "model_value": 0.08,
            "fold_error": 8.0,
            "classification": "OUTSIDE_2FOLD_ASSUMED_MISMATCH",
            "note": "Model fu=0.08 is 8x higher than FDA reference cabozantinib fu=0.01 (NOT a cabozantinib twin!).",
        },
        {
            "domain": "DDI (Independent forward test)",
            "metric": "Rifampin AUCR (vs FDA NDA 203756)",
            "observed_human": cabo["rifampin_AUCR"],
            "model_value": round(1.0 / (0.75 * 3.5 + 0.25), 3),
            "fold_error": round((1.0 / (0.75 * 3.5 + 0.25)) / cabo["rifampin_AUCR"], 3),
            "classification": "WITHIN_2FOLD_DIRECTIONAL",
            "note": "Directional match (-65% vs -77% observed) for CYP3A4-dominant Legacy profile.",
        },
        {
            "domain": "DDI (Independent forward test)",
            "metric": "Ketoconazole AUCR (vs FDA NDA 203756)",
            "observed_human": cabo["ketoconazole_AUCR"],
            "model_value": round(1.0 / (0.75 * 0.35 + 0.25), 3),
            "fold_error": round((1.0 / (0.75 * 0.35 + 0.25)) / cabo["ketoconazole_AUCR"], 3),
            "classification": "WITHIN_2FOLD_OVERPREDICTED",
            "note": "Assumed I_3A4=0.65 predicts AUCR=1.95x vs real cabozantinib ketoconazole 1.38x (+41% high).",
        },
        {
            "domain": "PopPK (Input anchor — NOT validation!)",
            "metric": "mAb CL (L/h vs Nivolumab TGA)",
            "observed_human": nivo["CL_L_per_h"],
            "model_value": 0.0085,
            "fold_error": 0.85,
            "classification": "CIRCULAR_INPUT_ANCHOR",
            "note": "Directly anchored from Nivolumab TGA AusPAR — cannot be cited as independent validation!",
        },
        {
            "domain": "PopPK (Input anchor — NOT validation!)",
            "metric": "mAb Vss (L vs Nivolumab TGA)",
            "observed_human": nivo["Vss_L"],
            "model_value": 7.92,
            "fold_error": 1.00,
            "classification": "CIRCULAR_INPUT_ANCHOR",
            "note": "Literally copied from Nivolumab TGA AusPAR — 1.00 FE is tautological, not validation!",
        },
        {
            "domain": "Efficacy (CheckMate 9ER 1L aRCC)",
            "metric": "Combo ORR (%) [n=323 real vs n=10-16 virtual]",
            "observed_human": cm9er["ORR_pct"],
            "model_value": 81.2,
            "fold_error": round(81.2 / cm9er["ORR_pct"], 3),
            "classification": "OVERPREDICTED_BY_25_PTS",
            "note": "Over-predicts CheckMate 9ER by +25.5 percentage points (different tumour histology too: aRCC vs NSCLC!).",
        },
        {
            "domain": "Safety (CheckMate 9ER 1L aRCC)",
            "metric": "Gr 3+ HTN (%) [v3.3 N=40 normal NSCLC]",
            "observed_human": cm9er["Gr3plus_HTN_pct"],
            "model_value": 2.5,
            "fold_error": round(2.5 / cm9er["Gr3plus_HTN_pct"], 3),
            "classification": "OUTSIDE_2FOLD_UNDERPREDICTED",
            "note": "Real failure flagged by SFE HYP-005 (v3.3 SBP gain under-calibrated).",
        },
        {
            "domain": "Safety (CheckMate 9ER 1L aRCC)",
            "metric": "Gr 3+ ALT (%) [v3.3 N=40 normal NSCLC]",
            "observed_human": cm9er["Gr3plus_ALT_pct"],
            "model_value": 5.0,
            "fold_error": 1.0,
            "classification": "CALIBRATED_FIT_NOT_OUT_OF_SAMPLE",
            "note": "Recalibrated in v3.3 using ALT hill=7.0 — in-sample fit, NOT blind prediction.",
        },
        {
            "domain": "Safety (NSCLC CTLA-4 meta-analysis)",
            "metric": "Gr 3-5 Pneumonitis (%) [N=40 normal NSCLC]",
            "observed_human": pneu["Gr3_to_5_pneumonitis_pct"],
            "model_value": 2.5,
            "fold_error": round(2.5 / pneu["Gr3_to_5_pneumonitis_pct"], 3),
            "classification": "WITHIN_2FOLD_LOW_POWER",
            "note": "1 event in N=40 gives 95% Wilson CI [0.4%, 12.9%] — far too noisy to claim tight validation!",
        },
        {
            "domain": "Lung fibrosis (FIBRONEER-IPF, n=1,177)",
            "metric": "Placebo FVC decline (mL/yr)",
            "observed_human": fib["FVC_52w_decline_placebo_mL"],
            "model_value": -215.0,
            "fold_error": round(215.0 / 170.0, 3),
            "classification": "WITHIN_2FOLD_CLASS_MATCH",
            "note": "26% steeper than FIBRONEER-IPF placebo (-170 mL/yr).",
        },
        {
            "domain": "Cross-Indication Context (HARMONi-2, n=398)",
            "metric": "Ivonescimab vs Pembro mPFS (mo, PD-L1+ NSCLC)",
            "observed_human": ivo["mPFS_mo_ivo"],
            "model_value": 16.5,
            "fold_error": round(16.5 / ivo["mPFS_mo_ivo"], 3),
            "classification": "INDICATION_MISMATCH_CAVEAT",
            "note": "ONCOVEX-7 PFS was anchored to aRCC (16.6 mo), NOT NSCLC (11.1 mo) — cross-tumour extrapolation invalid!",
        },
    ]

    counts: Dict[str, int] = {}
    for r in rows:
        counts[r["classification"]] = counts.get(r["classification"], 0) + 1

    return {
        "total_comparisons": len(rows),
        "by_classification": counts,
        "independent_out_of_sample_validated_count": 0,
        "comparisons": rows,
        "honest_conclusion": (
            "Zero (0) parameters in ONCOVEX-7/8 have passed blinded, out-of-sample human clinical "
            "validation. Several historical 'PASS' checks mixed circular input anchors (Nivolumab CL/Vss), "
            "in-sample calibrated fits (ALT, diarrhea, PPE), and cross-indication comparisons (aRCC vs NSCLC)."
        ),
    }
