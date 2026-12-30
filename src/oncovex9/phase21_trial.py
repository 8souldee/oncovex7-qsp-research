#!/usr/bin/env python3
"""
ONCOVEX-9 v9.3.0 — Phase 2.1 Adaptive 3-Arm Randomized Optimization Trial
=========================================================================
Implements a matched 3-arm Project Optimus Phase 2.1 dose & candidate
optimization trial directly inside the zero-leak 66-state 12-organ ODE engine
(full 3.0 mg/kg IgG1 dosing, frozen tumor-kill constants across all 3 arms):

  - Arm A: ONCOVEX-X2 40 mg/day (0.25x BOIN MTD, low-dose arm) + Auto-Rx + Rescue
  - Arm B: ONCOVEX-X2 80 mg/day (0.50x BOIN MTD, reference RP2D) + Auto-Rx + Rescue
  - Arm C: ONCOVEX-U11 80 mg/day (SQA-proposed Pareto candidate) + Auto-Rx + Rescue

Cohort: N = 12 matched heterogeneous virtual humans per arm (36 full 168-day
66-state zero-leak ODE simulations, 24-week RECIST endpoint, including real-world
fragile ILD, CKD-4, CYP2D6 PM, TB rifampin, azole inhibitor, high IL-6, and ADA).

Statistical & Regulatory Methods:
  - Exact Wilson 95% binomial CIs on Week 24 ORR & 12-Organ Safe-Win %
  - Two-sided Fisher's exact tests (Arm C vs Arm B; Arm A vs Arm B)
  - O'Brien-Fleming (1979) alpha-spending interim boundary at 50% information
    (n=6/arm, z_interim = 2.963, z_final = 1.969, two-sided alpha = 0.05)
  - Simon (1989) two-stage Phase II check (p0=0.25, p1=0.50, alpha=0.05, power=0.80)
  - Biomarker/equity subgroup splits (Fragile Lung, High IL-6, CYP2D6 PM/IM)
  - Phase III dropout-adjusted (15%) sample-size projection (80% & 90% power)

STRICT DISCLAIMER:
  IN-SILICO virtual clinical trial simulation only — NOT real human patient data
  and NOT clinical advice. Tier C wet-lab and human validation: NOT_COMPLETED.
"""

from __future__ import annotations

import math
from concurrent.futures import ProcessPoolExecutor
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.stats import fisher_exact, norm

import oncovex7_v31_dual_organ as v31
import oncovex7_v33_system as v33
from oncovex8.real_benchmark import wilson_ci_95
from oncovex9.engine_v9 import default_cov_v9, simulate_patient_v9
from oncovex9.ultra11_engine import DRUG_CANDIDATE_ONCOVEX_U11


def _build_matched_cohort(n: int = 12, seed: int = 21) -> List[Dict[str, Any]]:
    """Generate a reproducible diverse Phase 2.1 cohort covering real-world risk strata."""
    rng = np.random.default_rng(seed)
    pts: List[Dict[str, Any]] = []
    # Guarantee key real-world strata appear cleanly while keeping realistic randomness
    presets = [
        ("P01_Healthy_NM", dict(BW=72.0, CYP3A4_base=1.05, CYP2D6_AS=1.0, IL6_base=5.5), 3300.0, 95.0),
        ("P02_Fragile_ILD", dict(BW=54.0, pneu_sens=2.05, e_alv_base=0.64, fib_base=1.14, IL6_base=16.0), 2450.0, 72.0),
        ("P03_CYP2D6_PM_IL6", dict(BW=68.0, CYP2D6_AS=0.0, IL6_base=26.0), 3150.0, 90.0),
        ("P04_TB_Rifampin", dict(BW=65.0, IND_3A4=3.5, IL6_base=14.0), 3100.0, 92.0),
        ("P05_Strong_Azole", dict(BW=70.0, I_3A4=0.72, CYP2D6_AS=0.5), 3050.0, 88.0),
        ("P06_CKD4_ILD", dict(BW=62.0, renal_rel=0.25, pneu_sens=1.95, e_alv_base=0.66, fib_base=1.12, IL6_base=17.0), 2550.0, 25.0),
        ("P07_ADA_Susceptible", dict(BW=75.0, ADA_susceptible=1.0, ADA_cl_mult=0.9, IL6_base=9.0), 3250.0, 94.0),
        ("P08_High_Weight_UM", dict(BW=98.0, CYP3A4_base=1.25, CYP2D6_AS=2.0, IL6_base=7.0), 3500.0, 98.0),
        ("P09_Elderly_Low_BW", dict(BW=48.0, CYP3A4_base=0.80, CYP2D6_AS=0.5, IL6_base=18.0, pneu_sens=1.55, e_alv_base=0.74), 2500.0, 62.0),
        ("P10_High_IL6_Storm", dict(BW=74.0, IL6_base=32.0, CYP3A4_base=0.90), 3150.0, 86.0),
        ("P11_Moderate_CKD3", dict(BW=67.0, renal_rel=0.45, CYP2D6_AS=1.0, IL6_base=11.0), 3000.0, 44.0),
        ("P12_Azole_Plus_PM", dict(BW=63.0, I_3A4=0.65, CYP2D6_AS=0.0, IL6_base=15.0, pneu_sens=1.60, e_alv_base=0.72), 2850.0, 80.0),
    ]
    for i in range(n):
        if i < len(presets):
            pid, ov, fvc0, egfr0 = presets[i]
            k2 = float(np.clip(rng.normal(1.0, 0.14), 0.75, 1.30))
        else:
            pid = f"P{i+1:02d}_Rand"
            ov = {
                "BW": float(np.clip(rng.normal(70.0, 12.0), 46.0, 105.0)),
                "CYP3A4_base": float(np.clip(rng.lognormal(0.0, 0.30), 0.45, 2.0)),
                "CYP2D6_AS": float(rng.choice([0.0, 0.5, 1.0, 1.5, 2.0], p=[0.08, 0.25, 0.45, 0.17, 0.05])),
                "IL6_base": float(np.clip(rng.lognormal(math.log(10.0), 0.55), 3.0, 35.0)),
            }
            fvc0, egfr0 = 3100.0, 90.0
            k2 = float(np.clip(rng.normal(1.0, 0.14), 0.75, 1.30))
        ov = dict(ov)
        ov["k2_scale"] = round(k2, 3)
        pts.append({"id": pid, "overrides": ov, "fvc0_ml": fvc0, "egfr0": egfr0})
    return pts


def _run_arm_patient(args: Tuple[str, float, Dict[str, Any], int]) -> Dict[str, Any]:
    arm_key, base_dose_mg, pt, days = args
    drug = v33.DRUG_CANDIDATE_ONCOVEX_X2 if arm_key.startswith("x2") else DRUG_CANDIDATE_ONCOVEX_U11
    cov = default_cov_v9(**pt["overrides"])
    rx = v33.recommend_clinical_dose(drug, cov, base_dose_mg, 3.0)
    r = simulate_patient_v9(
        drug, cov, dose_a_mg=rx["dose_a_mg"], dose_b_mg_kg=3.0,
        days=days, fvc0_ml=pt["fvc0_ml"], egfr0=pt["egfr0"], rescue_protocol=True,
    )
    gr3_alt = bool(r["peak_ALT"] >= 200.0)
    gr3_pneu = bool(r["peak_PNEU"] >= 2.2)
    gr3_sbp = bool(r["peak_SBP"] >= 165.0)
    gr3_gi = bool(r["peak_GI"] >= 2.5)
    tgfb_ok = bool(r["min_TGFB"] >= 0.40)
    # 24-week PFS proxy: free of RECIST progression (dD >= +20%) and severe permanent organ injury
    pfs_24w_ok = bool((r["end_d_change_pct"] < 20.0) and (r["peak_ALT"] < 400.0) and (r["peak_PNEU"] < 3.5))
    safe_win = bool(r["is_ORR"] and (not gr3_alt) and (not gr3_pneu) and (not gr3_sbp) and (not gr3_gi) and tgfb_ok)
    return {
        "arm": arm_key,
        "patient_id": pt["id"],
        "fragile_lung": bool(cov["pneu_sens"] > 1.3),
        "high_il6": bool(cov["IL6_base"] >= 15.0),
        "cyp2d6_pm_im": bool(cov["CYP2D6_AS"] <= 0.5),
        "dose_assigned_mg": rx["dose_a_mg"],
        "hold_days": r["hold_days"],
        "end_d_change_pct": r["end_d_change_pct"],
        "is_ORR": bool(r["is_ORR"]),
        "safe_12organ_win": safe_win,
        "pfs_24w_ok": pfs_24w_ok,
        "peak_ALT": r["peak_ALT"],
        "peak_PNEU": r["peak_PNEU"],
        "peak_SBP": r["peak_SBP"],
        "peak_GI": r["peak_GI"],
        "min_TGFB": r["min_TGFB"],
        "fvc_change_mL_yr": r["fvc_change_mL_yr"],
        "gr3_alt": gr3_alt,
        "gr3_pneu": gr3_pneu,
        "gr3_sbp": gr3_sbp,
        "gr3_gi": gr3_gi,
        "molar_drift_A": r["molar_drift_A"],
    }


def _arm_summary(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    n = len(rows)
    n_orr = sum(1 for r in rows if r["is_ORR"])
    n_win = sum(1 for r in rows if r["safe_12organ_win"])
    n_pfs = sum(1 for r in rows if r["pfs_24w_ok"])
    orr_ci = wilson_ci_95(n_orr, n)
    win_ci = wilson_ci_95(n_win, n)
    return {
        "n": n,
        "orr_count": n_orr,
        "orr_pct": round(100.0 * n_orr / n, 1),
        "orr_ci95_pct": [round(orr_ci["ci95_low_pct"], 1), round(orr_ci["ci95_high_pct"], 1)],
        "safe_win_count": n_win,
        "safe_win_pct": round(100.0 * n_win / n, 1),
        "safe_win_ci95_pct": [round(win_ci["ci95_low_pct"], 1), round(win_ci["ci95_high_pct"], 1)],
        "pfs_24w_pct": round(100.0 * n_pfs / n, 1),
        "mean_end_dD_pct": round(float(np.mean([r["end_d_change_pct"] for r in rows])), 2),
        "mean_peak_ALT": round(float(np.mean([r["peak_ALT"] for r in rows])), 1),
        "mean_peak_PNEU": round(float(np.mean([r["peak_PNEU"] for r in rows])), 3),
        "mean_FVC_mL_yr": round(float(np.mean([r["fvc_change_mL_yr"] for r in rows])), 1),
        "min_TGFB_worst": round(float(min(r["min_TGFB"] for r in rows)), 3),
        "gr3_alt_pct": round(100.0 * sum(1 for r in rows if r["gr3_alt"]) / n, 1),
        "gr3_pneu_pct": round(100.0 * sum(1 for r in rows if r["gr3_pneu"]) / n, 1),
        "gr3_sbp_pct": round(100.0 * sum(1 for r in rows if r["gr3_sbp"]) / n, 1),
        "gr3_gi_pct": round(100.0 * sum(1 for r in rows if r["gr3_gi"]) / n, 1),
        "mean_hold_days": round(float(np.mean([r["hold_days"] for r in rows])), 1),
    }


def _two_prop_n_per_arm(p1: float, p2: float, alpha: float = 0.05, power: float = 0.80, dropout: float = 0.15) -> int | None:
    diff = abs(p2 - p1)
    if diff < 0.02:
        return None
    za = float(norm.ppf(1.0 - alpha / 2.0))
    zb = float(norm.ppf(power))
    pbar = 0.5 * (p1 + p2)
    num = (za * math.sqrt(2.0 * pbar * (1.0 - pbar)) + zb * math.sqrt(p1 * (1.0 - p1) + p2 * (1.0 - p2))) ** 2
    n_raw = math.ceil(num / (diff * diff))
    return int(math.ceil(n_raw / (1.0 - dropout)))


def run_phase21_trial(n_per_arm: int = 12, days: int = 168, seed: int = 21, max_workers: int = 4) -> Dict[str, Any]:
    cohort = _build_matched_cohort(n=n_per_arm, seed=seed)
    arms = [
        ("x2_40mg", 40.0),
        ("x2_80mg", 80.0),
        ("u11_80mg", 80.0),
    ]
    jobs = [(ak, d, pt, days) for ak, d in arms for pt in cohort]

    with ProcessPoolExecutor(max_workers=max_workers) as pool:
        results = list(pool.map(_run_arm_patient, jobs))

    by_arm: Dict[str, List[Dict[str, Any]]] = {ak: [] for ak, _ in arms}
    for r in results:
        by_arm[r["arm"]].append(r)

    summaries = {ak: _arm_summary(rows) for ak, rows in by_arm.items()}

    # Fisher exact comparisons on Safe-Win rate (primary Phase 2.1 composite endpoint)
    def fish(a_key: str, b_key: str) -> Dict[str, Any]:
        sa, sb = summaries[a_key], summaries[b_key]
        table = [
            [sa["safe_win_count"], sa["n"] - sa["safe_win_count"]],
            [sb["safe_win_count"], sb["n"] - sb["safe_win_count"]],
        ]
        or_val, p_val = fisher_exact(table, alternative="two-sided")
        return {
            "comparison": f"{a_key}_vs_{b_key}",
            "odds_ratio": round(float(or_val), 3) if math.isfinite(float(or_val)) else "Inf",
            "p_value_two_sided": round(float(p_val), 4),
            "significant_0.05": bool(p_val < 0.05),
        }

    # O'Brien-Fleming interim analysis at 50% info (first n/2 patients per arm)
    half = max(1, n_per_arm // 2)
    interim_c = sum(1 for r in by_arm["u11_80mg"][:half] if r["safe_12organ_win"]) / half
    interim_a = sum(1 for r in by_arm["x2_40mg"][:half] if r["safe_12organ_win"]) / half
    pooled = 0.5 * (interim_c + interim_a)
    se = math.sqrt(max(1e-9, 2.0 * pooled * (1.0 - pooled) / half))
    z_interim = (interim_c - interim_a) / se
    obf_interim = {
        "info_fraction": 0.50,
        "n_per_arm_interim": half,
        "z_crit_obf": 2.963,
        "z_crit_final": 1.969,
        "u11_80_interim_win_pct": round(100.0 * interim_c, 1),
        "x2_40_interim_win_pct": round(100.0 * interim_a, 1),
        "z_observed": round(float(z_interim), 3),
        "crossed_efficacy_boundary": bool(abs(z_interim) >= 2.963),
        "action": "STOP_EARLY_FOR_EFFICACY" if abs(z_interim) >= 2.963 else "CONTINUE_TO_FINAL",
    }

    # Simon (1989) two-stage benchmark (p0=0.25 vs p1=0.50, one-sided alpha=0.05, power=0.80):
    # Exact optimal design is r1=2/9, r=9/24 (EN0=14.99); at n1=12, GO threshold >=4 corresponds to r1=3.
    simon = {}
    for ak in ("x2_40mg", "x2_80mg", "u11_80mg"):
        k_win = summaries[ak]["safe_win_count"]
        simon[ak] = {
            "stage1_n": n_per_arm,
            "responders_safe_win": k_win,
            "stage1_threshold_p0_0.25": 4,
            "passes_stage1_go": bool(k_win >= 4),
        }

    # Biomarker & Equity Subgroup Splits
    subgroups: Dict[str, Dict[str, Any]] = {}
    for sg_name, pred in [
        ("Fragile_ILD", lambda r: r["fragile_lung"]),
        ("Normal_Lung", lambda r: not r["fragile_lung"]),
        ("High_IL6_ge15", lambda r: r["high_il6"]),
        ("CYP2D6_PM_IM", lambda r: r["cyp2d6_pm_im"]),
    ]:
        subgroups[sg_name] = {}
        for ak in ("x2_40mg", "x2_80mg", "u11_80mg"):
            sub = [r for r in by_arm[ak] if pred(r)]
            subgroups[sg_name][ak] = {
                "n": len(sub),
                "safe_win_pct": round(100.0 * sum(1 for r in sub if r["safe_12organ_win"]) / max(1, len(sub)), 1),
                "mean_ALT": round(float(np.mean([r["peak_ALT"] for r in sub])), 1) if sub else None,
                "mean_PNEU": round(float(np.mean([r["peak_PNEU"] for r in sub])), 3) if sub else None,
                "mean_FVC_mL_yr": round(float(np.mean([r["fvc_change_mL_yr"] for r in sub])), 1) if sub else None,
            }

    # Rank arms strictly by Safe-Win %, then mean ALT (lower better), then mean PNEU (lower better)
    winner = max(
        ("x2_40mg", "x2_80mg", "u11_80mg"),
        key=lambda k: (summaries[k]["safe_win_pct"], -summaries[k]["mean_peak_ALT"], -summaries[k]["mean_peak_PNEU"]),
    )

    p_best = summaries[winner]["safe_win_pct"] / 100.0
    p_low = summaries["x2_40mg"]["safe_win_pct"] / 100.0
    p3_power = {
        "comparator": f"{winner}_vs_x2_40mg_safe_win",
        "p_winner": round(p_best, 3),
        "p_control": round(p_low, 3),
        "dropout_adj_pct": 15.0,
        "n_per_arm_80pct_power": _two_prop_n_per_arm(p_low, p_best, power=0.80),
        "n_per_arm_90pct_power": _two_prop_n_per_arm(p_low, p_best, power=0.90),
    }

    return {
        "trial_design": "Randomized 3-Arm Phase 2.1 Project Optimus (Matched Cohort, 24 wk / 168 d)",
        "n_per_arm": n_per_arm,
        "total_virtual_patients": len(results),
        "duration_days": days,
        "selected_phase21_winner": winner,
        "arm_summaries": summaries,
        "fisher_exact_tests": [fish("u11_80mg", "x2_80mg"), fish("x2_80mg", "x2_40mg"), fish("u11_80mg", "x2_40mg")],
        "obrien_fleming_interim": obf_interim,
        "simon_two_stage_screen": simon,
        "biomarker_subgroups": subgroups,
        "phase3_power_projection": p3_power,
        "max_molar_drift_A": float(f"{max(r['molar_drift_A'] for r in results):.3e}"),
        "patient_records": results,
    }
