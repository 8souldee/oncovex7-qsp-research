#!/usr/bin/env python3
"""
ONCOVEX-9 v9.1.0 — Phase 0.5 Exploratory Microdose & Pre-IND Translation Bridge
===============================================================================
Bridges ONCOVEX-8 v8.7 Virtual Preclinical Assays (LAB-01..LAB-05) and Phase I
3+3 escalation using FDA Exploratory IND / ICH M3(R2) Phase 0 microdosing
principles inside the zero-leak 66-state 12-organ engine (ONCOVEX-9 v9.0).

Four core modules:
  1. Phase 0 Microdose Cohort (ICH M3(R2) cap: <= 100 ug = 0.1 mg & 1/100th = 0.8 mg):
     Single oral dose, 72 h PK/RO/toxicity across 6 sentinel virtual humans.
  2. Phase 0.5 Sub-Therapeutic Sentinel Ramp (0.1 mg -> 0.8 -> 8 -> 20 -> 40 -> 80 mg):
     Checks PK linearity (AUC/Dose ratio), VEGFR2/c-MET target engagement proxy,
     TGF-beta floor (>= 0.40), and 12-organ safety across Legacy vs ONCOVEX-X2.
  3. Assay-Noise Translation Bridge:
     Reads v8.7 LAB-01 (fu_A) & LAB-02 (fm_3A4) noisy assay emulations and checks
     whether bench measurement noise flips microdose exposure predictions > 1.5x.
  4. Automated Phase 0.5 -> Phase I Go / No-Go Readiness Gate (6 strict criteria).

STRICT SCIENTIFIC DISCLAIMER:
  All microdose simulations, synthetic assays, and sentinel humans are IN-SILICO
  computational models ONLY — NOT real human data, NOT an FDA filing, and NOT
  clinical advice. Independent Tier C wet-lab & human validation: NOT_COMPLETED.
"""

from __future__ import annotations

import json
import math
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.integrate import solve_ivp

import oncovex7_v31_dual_organ as v31
import oncovex7_v33_system as v33
from oncovex8.whole_body_v83 import (
    S_A_ART,
    S_A_GI_LUM,
    S_A_LIV,
    S_GI_TOX,
    S_HRT_QTCF,
    S_KID_KIM1,
    S_TME_TGFB,
    S_TOX_ALT,
    S_TOX_PNEU,
    S_TOX_SBP,
    make_initial_state_66,
)
from oncovex9.engine_v9 import default_cov_v9, rhs_ode_v9


SENTINEL_PROFILES: List[Tuple[str, Dict[str, Any], float]] = [
    ("Healthy_NM_70kg", {}, 1.0),
    ("CYP2D6_PM_70kg", {"CYP2D6_AS": 0.0}, 1.0),
    ("High_IL6_Inflam", {"IL6_base": 28.0}, 1.0),
    ("Frail_48kg_ILD", {"BW": 48.0, "pneu_sens": 2.1, "e_alv_base": 0.62, "fib_base": 1.15, "IL6_base": 16.0}, 1.0),
    ("CKD4_eGFR24", {"renal_rel": 0.25}, 0.25),
    ("Strong_Azole_Inh", {"I_3A4": 0.75}, 1.0),
]


def _single_dose_72h(args: Tuple[str, str, Dict[str, Any], float, float, float]) -> Dict[str, Any]:
    drug_key, label, overrides, renal_rel, dose_mg, hours = args
    drug = v31.DRUG_LEGACY_ONCOVEX7 if drug_key == "legacy" else v33.DRUG_CANDIDATE_ONCOVEX_X2
    cov = default_cov_v9(**{"support_active": 1.0 if dose_mg >= 8.0 else 0.0, **overrides})
    flows, vols = v31.get_flows_and_volumes(cov["BW"])
    y = make_initial_state_66(
        v0_cm3=35.0,
        il6_base=cov["IL6_base"],
        cyp3a4_base=cov["CYP3A4_base"],
        e_alv_base=cov["e_alv_base"],
        fvc0_ml=3250.0,
        fib_base=cov.get("fib_base", 1.0),
        renal_rel=renal_rel,
    )
    dose_umol = (dose_mg * 1000.0) / drug.MW_A
    y[S_A_GI_LUM] += dose_umol
    t_eval = np.linspace(0.0, hours, int(hours) + 1)
    sol = solve_ivp(
        rhs_ode_v9, (0.0, hours), y, t_eval=t_eval,
        args=(drug, cov, flows, vols), method="BDF", rtol=1e-5, atol=1e-9,
    )
    if not sol.success:
        raise RuntimeError(f"Phase 0.5 ODE failed ({label}, {dose_mg} mg): {sol.message}")

    # Arterial unbound plasma concentration (nM)
    c_art_u_nM = 1000.0 * drug.fu_A * np.maximum(0.0, sol.y[S_A_ART]) / vols["ART"]
    c_max_nM = float(np.max(c_art_u_nM))
    t_max_h = float(sol.t[int(np.argmax(c_art_u_nM))])
    auc_nM_h = float(np.trapezoid(c_art_u_nM, sol.t))
    c_end = float(c_art_u_nM[-1])
    # Terminal half-life proxy from peak->end slope when decay is clean
    dt_tail = max(1.0, float(sol.t[-1]) - t_max_h)
    t_half_h = (math.log(2.0) * dt_tail / math.log(c_max_nM / c_end)) if (c_end > 1e-12 and c_max_nM > c_end * 1.1) else 0.0

    # Peak receptor occupancy proxies (Hill, n=1)
    ro_vegfr2_pct = 100.0 * c_max_nM / (drug.IC50_VEGFR2_nM + c_max_nM)
    ro_met_pct = 100.0 * c_max_nM / (drug.IC50_MET_nM + c_max_nM)

    # Mass conservation across states 0..16
    drift_a = abs(float(np.sum(sol.y[0:17, -1])) - dose_umol) / max(1e-12, dose_umol)

    # Organ safety maxima (baseline ALT=24, PNEU=0.5, SBP=122, QTcF=0, GI=0.5, KIM1=1.0, TGFb=1.0)
    return {
        "drug": drug_key,
        "sentinel": label,
        "dose_mg": dose_mg,
        "ich_m3r2_microdose_ok": bool(dose_mg <= 0.1),
        "c_max_u_nM": round(c_max_nM, 4),
        "t_max_h": round(t_max_h, 1),
        "auc_0_72_u_nM_h": round(auc_nM_h, 4),
        "auc_per_mg": round(auc_nM_h / max(1e-9, dose_mg), 4),
        "t_half_est_h": round(t_half_h, 1),
        "peak_RO_VEGFR2_pct": round(ro_vegfr2_pct, 2),
        "peak_RO_MET_pct": round(ro_met_pct, 2),
        "peak_ALT": round(float(np.max(sol.y[S_TOX_ALT])), 2),
        "peak_PNEU": round(float(np.max(sol.y[S_TOX_PNEU])), 3),
        "peak_SBP": round(float(np.max(sol.y[S_TOX_SBP])), 2),
        "peak_dQTcF_ms": round(float(np.max(sol.y[S_HRT_QTCF])), 2),
        "peak_GI_TOX": round(float(np.max(sol.y[S_GI_TOX])), 3),
        "peak_KIM1": round(float(np.max(sol.y[S_KID_KIM1])), 3),
        "min_TGFB": round(float(np.min(sol.y[S_TME_TGFB])), 3),
        "molar_drift_A": float(f"{drift_a:.3e}"),
        "zero_injury_ok": bool(
            float(np.max(sol.y[S_TOX_ALT])) < 35.0
            and float(np.max(sol.y[S_TOX_PNEU])) < 0.70
            and float(np.max(sol.y[S_TOX_SBP])) < 130.0
            and float(np.max(sol.y[S_HRT_QTCF])) < 3.0
            and float(np.max(sol.y[S_GI_TOX])) < 0.65
            and float(np.min(sol.y[S_TME_TGFB])) >= 0.90
        ),
    }


def run_phase05_assay_bridge(v87_path: Path) -> Dict[str, Any]:
    """
    Propagate v8.7 noisy synthetic bench assays (LAB-01 fu_A, LAB-02 fm_3A4) into
    Phase 0 microdose (0.1 mg) and Azole DDI prediction to test whether assay
    noise flips the Go/No-Go decision (>1.5x shift).
    """
    nom_drug = v33.DRUG_CANDIDATE_ONCOVEX_X2
    if not v87_path.exists():
        return {"status": "SKIPPED_NO_V87_FILE"}

    v87 = json.loads(v87_path.read_text(encoding="utf-8"))
    assays = {a["id"]: a for a in v87["virtual_laboratory"]["assays"]}
    meas_fu = float(assays["LAB-01"]["measured_mean"]["fu_A"])
    meas_fm3 = float(assays["LAB-02"]["measured_mean"]["fm_3A4"])
    # Preserve sum(fm) = 1.0 by putting residual difference into renal/UGT
    rem = max(0.05, 1.0 - meas_fm3 - nom_drug.fm_2D6)
    fm_sum = meas_fm3 + nom_drug.fm_2D6 + rem
    noisy_drug = v31.DrugCandidateProfile(
        name="ONCOVEX-X2_LAB_NOISY",
        description="v8.7 synthetic assay-emulated parameters",
        MW_A=nom_drug.MW_A, fu_A=meas_fu,
        fm_3A4=meas_fm3 / fm_sum, fm_2D6=nom_drug.fm_2D6 / fm_sum, fm_ren_ugt=rem / fm_sum,
        CL_tot_NM_int=nom_drug.CL_tot_NM_int, E_gut_base=nom_drug.E_gut_base,
        EC50_ALT_nM=nom_drug.EC50_ALT_nM,
        il6_blockade=nom_drug.il6_blockade, tgfb_blockade=nom_drug.tgfb_blockade,
        pde4b_antifib=nom_drug.pde4b_antifib,
        k_kill_tki_d=nom_drug.k_kill_tki_d, k_kill_imm_d=nom_drug.k_kill_imm_d,
        syn_tki_imm=nom_drug.syn_tki_imm, IC50_VEGFR2_nM=nom_drug.IC50_VEGFR2_nM,
        IC50_MET_nM=nom_drug.IC50_MET_nM, MW_B=nom_drug.MW_B,
        CL_lin_B=nom_drug.CL_lin_B, V_c_B=nom_drug.V_c_B, V_p_B=nom_drug.V_p_B,
        Q_dist_B=nom_drug.Q_dist_B, Kd_PD1_nM=nom_drug.Kd_PD1_nM, Kd_CTLA4_nM=nom_drug.Kd_CTLA4_nM,
        status="SYNTHETIC_ASSAY_PROPAGATED",
    )

    def micro_auc(drug: v31.DrugCandidateProfile, i_3a4: float) -> float:
        cov = default_cov_v9(I_3A4=i_3a4, support_active=0.0)
        flows, vols = v31.get_flows_and_volumes(70.0)
        y = make_initial_state_66(v0_cm3=35.0, il6_base=5.0, cyp3a4_base=1.0, e_alv_base=0.85, fvc0_ml=3250.0, fib_base=1.0, renal_rel=1.0)
        y[S_A_GI_LUM] += (0.1 * 1000.0) / drug.MW_A
        t_eval = np.linspace(0.0, 72.0, 73)
        sol = solve_ivp(rhs_ode_v9, (0.0, 72.0), y, t_eval=t_eval, args=(drug, cov, flows, vols), method="BDF", rtol=1e-5, atol=1e-9)
        if not sol.success:
            raise RuntimeError(f"Phase 0.5 assay bridge ODE failed (I_3A4={i_3a4}): {sol.message}")
        c_u = 1000.0 * drug.fu_A * np.maximum(0.0, sol.y[S_A_ART]) / vols["ART"]
        return float(np.trapezoid(c_u, sol.t))

    nom_ctrl = micro_auc(nom_drug, 0.0)
    noi_ctrl = micro_auc(noisy_drug, 0.0)
    nom_az = micro_auc(nom_drug, 0.75)
    noi_az = micro_auc(noisy_drug, 0.75)
    ratio_ctrl = noi_ctrl / max(1e-12, nom_ctrl)
    ratio_az = noi_az / max(1e-12, nom_az)

    return {
        "source_file": "results/oncovex8_v87_virtual_trials.json",
        "origin_flag": "SYNTHETIC_ASSAY_PROPAGATED_NOT_REAL_WET_LAB",
        "true_vs_noisy_params": {
            "fu_A_true": nom_drug.fu_A,
            "fu_A_lab01": round(meas_fu, 4),
            "fm_3A4_true": nom_drug.fm_3A4,
            "fm_3A4_lab02": round(meas_fm3, 4),
        },
        "microdose_0.1mg_auc_nominal": round(nom_ctrl, 4),
        "microdose_0.1mg_auc_lab_noisy": round(noi_ctrl, 4),
        "ctrl_noisy_over_nominal_ratio": round(ratio_ctrl, 3),
        "azole_noisy_over_nominal_ratio": round(ratio_az, 3),
        "decision_robust_within_1.5x": bool((1.0 / 1.5 <= ratio_ctrl <= 1.5) and (1.0 / 1.5 <= ratio_az <= 1.5)),
    }


def run_phase05_suite(v87_path: Path, max_workers: int = 4) -> Dict[str, Any]:
    """Run complete Phase 0 / 0.5 Exploratory IND microdose & sentinel ramp suite."""
    jobs: List[Tuple[str, str, Dict[str, Any], float, float, float]] = []
    tags: List[Tuple[str, str, float]] = []

    # A. Phase 0 Microdose (0.1 mg = 100 ug ICH M3(R2) cap) across 6 sentinels (X2 & Legacy)
    for label, ov, r_rel in SENTINEL_PROFILES:
        jobs.append(("x2", label, ov, r_rel, 0.1, 72.0))
        tags.append(("micro", f"x2:{label}", 0.1))
        jobs.append(("legacy", label, ov, r_rel, 0.1, 72.0))
        tags.append(("micro", f"legacy:{label}", 0.1))

    # B. Phase 0.5 Sentinel Dose-Linearity & TE Ramp (0.1 -> 0.8 -> 8 -> 20 -> 40 -> 80 mg, healthy NM)
    ramp_doses = [0.1, 0.8, 8.0, 20.0, 40.0, 80.0]
    for d in ramp_doses:
        jobs.append(("x2", "Healthy_NM_70kg", {}, 1.0, d, 72.0))
        tags.append(("ramp_x2", "Healthy_NM_70kg", d))
        jobs.append(("legacy", "Healthy_NM_70kg", {}, 1.0, d, 72.0))
        tags.append(("ramp_leg", "Healthy_NM_70kg", d))

    with ProcessPoolExecutor(max_workers=max_workers) as pool:
        results = list(pool.map(_single_dose_72h, jobs))

    micro_x2, micro_leg, ramp_x2, ramp_leg = [], [], [], []
    for (kind, key, d), res in zip(tags, results):
        if kind == "micro" and key.startswith("x2:"):
            micro_x2.append(res)
        elif kind == "micro":
            micro_leg.append(res)
        elif kind == "ramp_x2":
            ramp_x2.append(res)
        else:
            ramp_leg.append(res)

    # PK Linearity check: max/min of (AUC_0_72 / Dose) across 0.1 -> 80 mg
    aucd_x2 = [r["auc_0_72_u_nM_h"] / r["dose_mg"] for r in ramp_x2]
    lin_ratio_x2 = max(aucd_x2) / max(1e-12, min(aucd_x2))
    aucd_leg = [r["auc_0_72_u_nM_h"] / r["dose_mg"] for r in ramp_leg]
    lin_ratio_leg = max(aucd_leg) / max(1e-12, min(aucd_leg))

    max_drift = max(r["molar_drift_A"] for r in results)
    all_micro_zero_inj = all(r["zero_injury_ok"] for r in micro_x2)
    az_x2 = next(r for r in micro_x2 if r["sentinel"] == "Strong_Azole_Inh")
    nm_x2 = next(r for r in micro_x2 if r["sentinel"] == "Healthy_NM_70kg")
    az_leg = next(r for r in micro_leg if r["sentinel"] == "Strong_Azole_Inh")
    nm_leg = next(r for r in micro_leg if r["sentinel"] == "Healthy_NM_70kg")
    az_aucr_x2 = az_x2["auc_0_72_u_nM_h"] / max(1e-12, nm_x2["auc_0_72_u_nM_h"])
    az_aucr_leg = az_leg["auc_0_72_u_nM_h"] / max(1e-12, nm_leg["auc_0_72_u_nM_h"])
    min_ramp_tgfb = min(r["min_TGFB"] for r in ramp_x2)

    # C. Assay-Noise Translation Bridge
    assay_bridge = run_phase05_assay_bridge(v87_path)

    # D. Automated Phase 0.5 -> Phase I Go / No-Go Readiness Gate
    checks = [
        {"criterion": "ICH M3(R2) 100 µg microdose zero injury (6/6 X2 sentinels)", "pass": all_micro_zero_inj, "detail": f"{sum(r['zero_injury_ok'] for r in micro_x2)}/6 sentinels within strict baseline"},
        {"criterion": "PK dose-linearity (0.1 → 80 mg AUC/Dose ratio ≤ 1.50×)", "pass": lin_ratio_x2 <= 1.50, "detail": f"X2 ratio={lin_ratio_x2:.3f}× (Legacy={lin_ratio_leg:.3f}×)"},
        {"criterion": "Closed-system molar mass balance (< 1e-6)", "pass": max_drift < 1e-6, "detail": f"Max drift across 24 runs = {max_drift:.2e}"},
        {"criterion": "Sub-therapeutic & target TGF-β homeostasis (min ≥ 0.40)", "pass": min_ramp_tgfb >= 0.40, "detail": f"X2 min_TGFB = {min_ramp_tgfb:.3f}"},
        {"criterion": "Microdose strong-azole sentinel DDI AUCR < 1.50×", "pass": az_aucr_x2 < 1.50, "detail": f"X2 AUCR={az_aucr_x2:.3f}× (Legacy={az_aucr_leg:.3f}×)"},
        {"criterion": "Lab-assay noise robustness (LAB-01/02 ratio within 1.50×)", "pass": bool(assay_bridge.get("decision_robust_within_1.5x", False)), "detail": f"Ctrl={assay_bridge.get('ctrl_noisy_over_nominal_ratio')}×, Azole={assay_bridge.get('azole_noisy_over_nominal_ratio')}×"},
    ]
    n_pass = sum(1 for c in checks if c["pass"])
    return {
        "phase0_microdose_0.1mg": {
            "regulatory_reference": "FDA Exploratory IND / ICH M3(R2) microdose cap <= 100 ug (0.1 mg)",
            "oncovex_x2_sentinels": micro_x2,
            "legacy_sentinels": micro_leg,
            "azole_microdose_aucr_x2": round(az_aucr_x2, 3),
            "azole_microdose_aucr_legacy": round(az_aucr_leg, 3),
        },
        "phase05_dose_ramp_0.1_to_80mg": {
            "pk_linearity_ratio_x2": round(lin_ratio_x2, 3),
            "pk_linearity_ratio_legacy": round(lin_ratio_leg, 3),
            "oncovex_x2_ramp": ramp_x2,
            "legacy_ramp": ramp_leg,
        },
        "assay_noise_translation_bridge": assay_bridge,
        "phase05_to_phase1_gate": {
            "in_silico_decision": "GO_TO_VIRTUAL_PHASE_1" if n_pass == len(checks) else "HOLD_AND_REVIEW",
            "passed": n_pass,
            "total": len(checks),
            "real_human_clearance": "BLOCKED_UNTIL_TIER_C_WET_LAB_AND_IRB_APPROVAL",
            "checks": checks,
        },
        "max_molar_drift_A": float(f"{max_drift:.3e}"),
    }
