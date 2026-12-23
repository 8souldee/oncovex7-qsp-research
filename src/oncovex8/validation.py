"""
ONCOVEX-8 Independent Validation Framework
==========================================
Strictly separates the three scientific validation categories and reports
EXACT completion status (never exaggerating unperformed lab/clinical validation):

  A. Computational Verification (code/math/conservation/stability/reproducibility)
  B. Biological Validation      (qualitative/mechanistic consistency vs published biology)
  C. Experimental Validation    (independent wet-lab / external clinical datasets — NOT COMPLETED)
"""

from __future__ import annotations

from typing import Any, Dict, List

import numpy as np

import oncovex7_v31_dual_organ as v31
import oncovex7_v33_system as v33

from oncovex8.multi_organ_pbpk import simulate_patient_v8, verify_v8_conservation_and_activity
from oncovex8.virtual_patient import PopulationGenerator


def run_computational_verification() -> Dict[str, Any]:
    """Tier A: Live computational verification checks."""
    checks: List[Dict[str, Any]] = []

    # 1. 56/56 active states, exact flow closure, 72-h molar conservation
    gate = verify_v8_conservation_and_activity()
    checks.append({
        "check": "flow_closure_0_L_h",
        "passed": gate["flow_closure_error_L_h"] < 1e-12,
        "detail": f"error = {gate['flow_closure_error_L_h']:.3e} L/h",
    })
    checks.append({
        "check": "molar_conservation_72h",
        "passed": gate["molar_drift_72h"] < 1e-11,
        "detail": f"drift = {gate['molar_drift_72h']:.3e} (threshold < 1e-11)",
    })
    checks.append({
        "check": "all_56_ode_states_active",
        "passed": gate["active_states"] == 56,
        "detail": f"{gate['active_states']}/56 active (inactive={gate['inactive_states']})",
    })

    # 2. Allometric flow closure across body weights 45..130 kg
    bw_errs = []
    for bw in (45.0, 60.0, 70.0, 95.0, 130.0):
        f, _ = v31.get_flows_and_volumes(bw)
        err = abs(f["Q_CO"] - (
            f["Q_liv_art"] + f["Q_gut"] + f["Q_kid"] + f["Q_brn"]
            + f["Q_mus"] + f["Q_adi"] + f["Q_skn"] + f["Q_bon"] + f["Q_car_base"]
        ))
        bw_errs.append(err)
    checks.append({
        "check": "allometric_flow_closure_45_130kg",
        "passed": max(bw_errs) < 1e-12,
        "detail": f"max error = {max(bw_errs):.3e} L/h",
    })

    # 3. Deterministic reproducibility (same seed -> identical cohort)
    p1 = [p.to_dict() for p in PopulationGenerator(seed=12345).generate(5)]
    p2 = [p.to_dict() for p in PopulationGenerator(seed=12345).generate(5)]
    checks.append({
        "check": "seed_reproducibility",
        "passed": p1 == p2,
        "detail": "Identical synthetic cohort emitted for seed=12345",
    })

    # 4. Numerical solver tolerance convergence (rtol=1e-4 vs 1e-7 over 28 days)
    cov = PopulationGenerator(seed=7).generate(1, ild_fraction=0.0, tb_rifampin_fraction=0.0, azole_fraction=0.0, ckd_fraction=0.0)[0].to_v33_covariates()
    r_std = simulate_patient_v8(v33.DRUG_CANDIDATE_ONCOVEX_X2, cov, days=28, rtol=1e-4, atol=1e-7)
    r_tight = simulate_patient_v8(v33.DRUG_CANDIDATE_ONCOVEX_X2, cov, days=28, rtol=1e-7, atol=1e-10)
    dd_diff = abs(r_std["end_d_change_pct"] - r_tight["end_d_change_pct"])
    checks.append({
        "check": "solver_tolerance_convergence_28d",
        "passed": dd_diff < 0.25,
        "detail": f"|dD(1e-4) - dD(1e-7)| = {dd_diff:.4f}%",
    })

    passed_all = all(c["passed"] for c in checks)
    return {
        "tier": "A_COMPUTATIONAL_VERIFICATION",
        "status": "COMPLETED_PASS" if passed_all else "COMPLETED_WITH_FAILURES",
        "passed": sum(1 for c in checks if c["passed"]),
        "total": len(checks),
        "checks": checks,
    }


def run_biological_validation() -> Dict[str, Any]:
    """Tier B: Mechanistic & directional biological plausibility checks."""
    checks: List[Dict[str, Any]] = []
    base_cov = {
        "BW": 70.0, "CYP3A4_base": 1.0, "CYP2D6_AS": 1.0, "I_3A4": 0.0, "IND_3A4": 1.0,
        "ADA_susceptible": 0.0, "ADA_cl_mult": 0.0, "k2_scale": 1.0, "pneu_sens": 1.0,
        "IL6_base": 6.0, "F_abs_gut": 0.86, "e_alv_base": 0.85, "chemo_boost": 0.0,
        "fib_base": 1.0, "renal_rel": 1.0, "qtcf_sensitivity": 1.0, "bm_reserve": 1.0,
        "gi_sensitivity": 1.0, "bbb_integrity": 1.0, "sbp_baseline": 122.0,
    }

    # 1. Rifampin reduces Legacy CYP3A4-cleared TKI exposure (FDA NDA 203756 direction)
    r_leg_norm = simulate_patient_v8(v31.DRUG_LEGACY_ONCOVEX7, base_cov, days=56)
    cov_rif = dict(base_cov, IND_3A4=3.5)
    r_leg_rif = simulate_patient_v8(v31.DRUG_LEGACY_ONCOVEX7, cov_rif, days=56)
    checks.append({
        "check": "rifampin_lowers_cyp3a4_exposure",
        "passed": r_leg_rif["pk_exposure"]["auc_unbound_art_nM_h"] < 0.65 * r_leg_norm["pk_exposure"]["auc_unbound_art_nM_h"],
        "detail": f"AUC {r_leg_norm['pk_exposure']['auc_unbound_art_nM_h']} -> {r_leg_rif['pk_exposure']['auc_unbound_art_nM_h']} nM*h",
    })

    # 2. Azole inhibitor elevates Legacy TKI ALT (FDA NDA 203756 / DDI direction)
    cov_azole = dict(base_cov, I_3A4=0.65)
    r_leg_az = simulate_patient_v8(v31.DRUG_LEGACY_ONCOVEX7, cov_azole, days=56)
    checks.append({
        "check": "azole_increases_hepatotoxicity",
        "passed": r_leg_az["peak_ALT"] > r_leg_norm["peak_ALT"],
        "detail": f"ALT {r_leg_norm['peak_ALT']} -> {r_leg_az['peak_ALT']} U/L",
    })

    # 3. CKD Stage 4 increases exposure/ALT more on renal-cleared X2 than hepatic-cleared Legacy
    cov_ckd = dict(base_cov, renal_rel=0.25)
    r_x2_norm = simulate_patient_v8(v33.DRUG_CANDIDATE_ONCOVEX_X2, base_cov, days=56)
    r_x2_ckd = simulate_patient_v8(v33.DRUG_CANDIDATE_ONCOVEX_X2, cov_ckd, days=56)
    r_leg_ckd = simulate_patient_v8(v31.DRUG_LEGACY_ONCOVEX7, cov_ckd, days=56)
    x2_rel_rise = (r_x2_ckd["peak_ALT"] - r_x2_norm["peak_ALT"]) / max(1.0, r_x2_norm["peak_ALT"])
    leg_rel_rise = (r_leg_ckd["peak_ALT"] - r_leg_norm["peak_ALT"]) / max(1.0, r_leg_norm["peak_ALT"])
    checks.append({
        "check": "ckd4_impairs_renal_tki_more_than_hepatic",
        "passed": x2_rel_rise > leg_rel_rise,
        "detail": f"ALT rise X2={x2_rel_rise*100:.1f}% vs Legacy={leg_rel_rise*100:.1f}%",
    })

    # 4. Uncapped overdose causes severe liver & lung failure even with IL-6R shield
    r_od = simulate_patient_v8(v33.DRUG_CANDIDATE_ONCOVEX_X2, base_cov, dose_a_mg=800.0, days=56)
    checks.append({
        "check": "overdose_10x_breaks_organ_shields",
        "passed": r_od["peak_ALT"] > 800.0 and r_od["peak_PNEU"] > 2.2 and r_od["peak_SBP"] >= 180.0,
        "detail": f"10x ALT={r_od['peak_ALT']} U/L, PNEU={r_od['peak_PNEU']}, SBP={r_od['peak_SBP']} mmHg",
    })

    # 5. Pan-TGF-beta blockade (0.55) pushes trough below 0.40 safety floor
    r_x = simulate_patient_v8(v31.DRUG_CANDIDATE_ONCOVEX_X, base_cov, days=56)
    checks.append({
        "check": "pan_tgfb_triggers_trough_safety_flag",
        "passed": r_x["min_TGFB"] < 0.40 and r_x2_norm["min_TGFB"] >= 0.60,
        "detail": f"min_TGFB X={r_x['min_TGFB']} vs X2={r_x2_norm['min_TGFB']}",
    })

    # 6. Placebo tumour progresses (positive volume growth)
    r_pbo = simulate_patient_v8(v33.DRUG_CANDIDATE_ONCOVEX_X2, base_cov, dose_a_mg=0.0, dose_b_mg_kg=0.0, schedule="placebo", days=56)
    checks.append({
        "check": "placebo_tumour_progresses",
        "passed": r_pbo["end_d_change_pct"] > 0.0 and not r_pbo["is_ORR"],
        "detail": f"placebo 56d dD = +{r_pbo['end_d_change_pct']}%",
    })

    passed_all = all(c["passed"] for c in checks)
    return {
        "tier": "B_BIOLOGICAL_VALIDATION",
        "status": "PARTIAL_DIRECTIONAL_PASS" if passed_all else "PARTIAL_WITH_FLAGS",
        "passed": sum(1 for c in checks if c["passed"]),
        "total": len(checks),
        "caveat": (
            "Directional mechanistic consistency and published-benchmark alignment are checked; "
            "known quantitative discrepancy remains (v3.3 HTN 2.5% vs CheckMate 9ER 13.0%)."
        ),
        "checks": checks,
    }


def experimental_validation_status() -> Dict[str, Any]:
    """Tier C: Honest status report of unperformed experimental & clinical validation."""
    return {
        "tier": "C_EXPERIMENTAL_VALIDATION",
        "status": "NOT_COMPLETED",
        "passed": 0,
        "total": 5,
        "message": (
            "NO independent wet-lab, animal, organoid, or external patient-level clinical "
            "validation has been performed for ONCOVEX-8 or any hypothetical ONCOVEX compound."
        ),
        "pending_requirements": [
            {"id": "EXP-01", "name": "HLM/hepatocyte CYP phenotyping & intrinsic CL assay", "status": "NOT_STARTED"},
            {"id": "EXP-02", "name": "Biochemical IC50/Kd & plasma protein binding (fu) measurement", "status": "NOT_STARTED"},
            {"id": "EXP-03", "name": "In-vitro multi-organ cytotoxicity (hepatocyte, alveolar, renal, hERG)", "status": "NOT_STARTED"},
            {"id": "EXP-04", "name": "Independent public omics dataset (TCGA/CPTAC/DepMap) external fit", "status": "NOT_STARTED"},
            {"id": "EXP-05", "name": "Patient-level clinical trial IPD validation & prospective study", "status": "NOT_STARTED"},
        ],
    }


def run_validation_dashboard() -> Dict[str, Any]:
    """Assemble full 3-tier Independent Validation Framework report."""
    tier_a = run_computational_verification()
    tier_b = run_biological_validation()
    tier_c = experimental_validation_status()
    return {
        "framework": "ONCOVEX-8 Independent Validation Framework (ASME V&V 40-oriented)",
        "tier_A_computational": tier_a,
        "tier_B_biological": tier_b,
        "tier_C_experimental": tier_c,
        "overall_maturity": "COMPUTATIONAL_PROTOTYPE_AND_HYPOTHESIS_ENGINE (NOT CLINICALLY VALIDATED)",
    }
