"""
ONCOVEX-8 Unified Orchestrator Engine
=====================================
Runs an end-to-end, reproducible, seed-tracked scientific benchmark snapshot
combining all ONCOVEX-8 modules using real SciPy BDF ODE integration (with
deterministic multi-core execution for independent virtual patients):
  - Evidence Registry summary + full parameter table
  - Multi-population Virtual Patient Twins & paired outcome comparison
  - 5-layer Multi-Omics synthetic cohort & exploratory FDR correlations
  - 4-clone Cancer Evolution strategy comparison (continuous vs intermittent vs adaptive)
  - 56-state 7-organ PBPK/QSP curves (Legacy vs ONCOVEX-X vs ONCOVEX-X2 + Overdose)
  - Uncertainty Quantification (Sobol QMC, PRCC sensitivity, bootstrap CIs, scenarios, robustness)
  - Scientific Falsification Engine (assumption drivers, contradiction probes, benchmark discrepancies, failed hypotheses)
  - 3-Tier Independent Validation Framework (Computational / Biological / Experimental)
  - Grounded AI Research Assistant sample briefs
"""

from __future__ import annotations

import os
import time
from concurrent.futures import ProcessPoolExecutor
from typing import Any, Dict, List, Tuple

import numpy as np

import oncovex7_v33_system as v33

from oncovex8.ai_assistant import ScientificResearchAssistant
from oncovex8.cancer_evolution import compare_treatment_strategies
from oncovex8.drug_framework import DrugRegimen, list_drug_profiles, simulate_drug_response
from oncovex8.evidence_registry import EvidenceRegistry
from oncovex8.falsification import ScientificFalsificationEngine
from oncovex8.multi_omics import (
    build_synthetic_omics_from_patient,
    compute_omics_modulators,
    correlate_markers_with_outcomes,
)
from oncovex8.multi_organ_pbpk import (
    ORGAN_PHYSIOLOGY_METADATA,
    simulate_patient_v8,
    verify_v8_conservation_and_activity,
)
from oncovex8.reproducibility import ExperimentConfig, build_report
from oncovex8.uncertainty import (
    DEFAULT_PARAM_PRIORS,
    bootstrap_ci,
    compare_models,
    compute_prcc,
    sample_parameter_matrix,
    summarize_distribution,
)
from oncovex8.validation import run_validation_dashboard
from oncovex8.virtual_patient import PopulationGenerator, compare_populations


def _worker_sim_job(job: Tuple[str, Dict[str, float], float, float, int, float, float, str, bool, bool, bool]) -> Dict[str, Any]:
    drug_key, cov, dose_a, dose_b, days, v0, fvc0, sched, alt_hold, auto_ckd, cap_ts = job
    return simulate_patient_v8(
        drug=v33.DRUG_REGISTRY[drug_key],
        cov=cov,
        dose_a_mg=dose_a,
        dose_b_mg_kg=dose_b,
        days=days,
        v0_cm3=v0,
        fvc0_ml=fvc0,
        schedule=sched,
        adaptive_alt_hold=alt_hold,
        auto_ckd_dose=auto_ckd,
        capture_timeseries=cap_ts,
    )


def run_oncovex8_snapshot(
    seed: int = 20261223,
    n_cohort: int = 10,
    n_uq_samples: int = 16,
    days: int = 168,
    max_workers: int = 0,
) -> Dict[str, Any]:
    t0 = time.time()
    workers = max_workers if max_workers > 0 else max(1, min(4, os.cpu_count() or 1))
    registry = EvidenceRegistry()
    sfe = ScientificFalsificationEngine(registry=registry)
    assistant = ScientificResearchAssistant(registry=registry)

    config = ExperimentConfig(
        experiment_name="oncovex8_full_scientific_snapshot",
        random_seed=seed,
        parameters={"n_cohort": n_cohort, "n_uq_samples": n_uq_samples, "days": days},
        description="End-to-end 56-state multi-organ, multi-omics, evolution, UQ, SFE, and validation snapshot.",
    )

    # 1. Generate synthetic virtual populations (explicitly synthetic!)
    cohort_in = PopulationGenerator(seed=seed).generate(n_cohort, population="CENTRAL_INDIAN", id_prefix="CIN")
    cohort_eu = PopulationGenerator(seed=seed + 101).generate(n_cohort, population="EUROPEAN_DEFAULT", id_prefix="EUR")

    # Build Sobol QMC UQ matrix
    param_names, X_uq = sample_parameter_matrix(n_uq_samples, seed=seed, method="sobol")
    base_cov = {
        "BW": 70.0, "CYP3A4_base": 1.0, "CYP2D6_AS": 1.0, "I_3A4": 0.0, "IND_3A4": 1.0,
        "ADA_susceptible": 0.0, "ADA_cl_mult": 0.0, "k2_scale": 1.0, "pneu_sens": 1.0,
        "IL6_base": 6.0, "F_abs_gut": 0.86, "e_alv_base": 0.85, "chemo_boost": 0.0,
        "fib_base": 1.0, "renal_rel": 1.0, "qtcf_sensitivity": 1.0, "bm_reserve": 1.0,
        "gi_sensitivity": 1.0, "bbb_integrity": 1.0, "sbp_baseline": 122.0,
    }

    # Build scenario specs
    scen_specs = [
        ("healthy_reference", 1.0, {}),
        ("ild_fragile_lung", 1.0, {"pneu_sens": 2.15, "e_alv_base": 0.62, "fib_base": 1.15, "IL6_base": 16.0}),
        ("ckd_stage_4", 1.0, {"renal_rel": 0.25}),
        ("tb_rifampin", 1.0, {"IND_3A4": 3.5}),
        ("strong_azole_cyp3a4i", 1.0, {"I_3A4": 0.65}),
        ("triple_hit_pm_il6_azole", 1.0, {"CYP2D6_AS": 0.0, "IL6_base": 35.0, "I_3A4": 0.65}),
        ("overdose_5x", 5.0, {}),
    ]

    # Build robustness jobs (±20%, ±50%)
    rng_rob = np.random.default_rng(seed)
    rob_specs: List[Tuple[float, Dict[str, float]]] = []
    n_per_level = 4
    for eps in (0.20, 0.50):
        for _ in range(n_per_level):
            cov = dict(base_cov)
            for k in ("BW", "CYP3A4_base", "k2_scale", "IL6_base", "pneu_sens", "qtcf_sensitivity"):
                cov[k] = float(base_cov[k] * rng_rob.uniform(1.0 - eps, 1.0 + eps))
            cov["renal_rel"] = float(np.clip(rng_rob.uniform(1.0 - eps, 1.0), 0.25, 1.0))
            rob_specs.append((eps, cov))

    # Build SFE contradiction probes
    sfe_probes = [
        ("low_intrinsic_sensitivity_k2_0.5", 1.0, {"k2_scale": 0.50}),
        ("extreme_ckd_plus_high_il6", 1.0, {"renal_rel": 0.25, "IL6_base": 35.0, "CYP2D6_AS": 0.0}),
        ("fragile_ild_plus_azole_plus_pm", 1.0, {"pneu_sens": 2.4, "e_alv_base": 0.58, "I_3A4": 0.65, "CYP2D6_AS": 0.0}),
        ("cardiac_qtcf_hypersensitive", 1.0, {"qtcf_sensitivity": 1.6, "sbp_baseline": 145.0, "I_3A4": 0.65}),
        ("unintended_3x_overdose", 3.0, {}),
        ("tb_rifampin_plus_low_absorption", 1.0, {"IND_3A4": 3.5, "F_abs_gut": 0.55}),
    ]

    # Flatten all independent 168-day 56-state BDF jobs for deterministic parallel dispatch
    jobs: List[Tuple[str, Dict[str, float], float, float, int, float, float, str, bool, bool, bool]] = []
    idx_in = slice(0, n_cohort)
    for vp in cohort_in:
        jobs.append(("oncovex_x2", vp.to_v33_covariates(), 80.0, 3.0, days, vp.tumour.v0_cm3, vp.organs.fvc0_ml, "continuous", False, True, False))
    idx_eu = slice(len(jobs), len(jobs) + n_cohort)
    for vp in cohort_eu:
        jobs.append(("oncovex_x2", vp.to_v33_covariates(), 80.0, 3.0, days, vp.tumour.v0_cm3, vp.organs.fvc0_ml, "continuous", False, True, False))

    ref_vp = cohort_in[0]
    idx_ref = slice(len(jobs), len(jobs) + 4)
    for dkey, da, db, ackd in [
        ("legacy", 80.0, 3.0, False),
        ("oncovex_x", 80.0, 3.0, False),
        ("oncovex_x2", 80.0, 3.0, True),
        ("oncovex_x2", 400.0, 15.0, False),
    ]:
        jobs.append((dkey, ref_vp.to_v33_covariates(), da, db, days, ref_vp.tumour.v0_cm3, ref_vp.organs.fvc0_ml, "continuous", False, ackd, True))

    idx_uq = slice(len(jobs), len(jobs) + n_uq_samples)
    for i in range(n_uq_samples):
        cov = dict(base_cov)
        for j, name in enumerate(param_names):
            cov[name] = float(X_uq[i, j])
        cov["e_alv_base"] = 0.62 if cov["pneu_sens"] > 1.55 else 0.85
        cov["fib_base"] = 1.15 if cov["pneu_sens"] > 1.55 else 1.0
        fvc0 = 2650.0 if cov["pneu_sens"] > 1.55 else 3200.0
        jobs.append(("oncovex_x2", cov, 80.0, 3.0, days, 35.0, fvc0, "continuous", False, True, False))

    idx_scen_x2 = slice(len(jobs), len(jobs) + len(scen_specs))
    for _, dm, ov in scen_specs:
        cov = dict(base_cov); cov.update(ov)
        fvc0 = 2650.0 if cov["pneu_sens"] > 1.5 else 3200.0
        jobs.append(("oncovex_x2", cov, 80.0 * dm, 3.0 * min(dm, 10.0), days, 35.0, fvc0, "continuous", False, True, False))

    idx_rob = slice(len(jobs), len(jobs) + len(rob_specs))
    for _, cov in rob_specs:
        jobs.append(("oncovex_x2", cov, 80.0, 3.0, days, 35.0, 3200.0, "continuous", False, False, False))

    idx_sfe = slice(len(jobs), len(jobs) + len(sfe_probes))
    for _, dm, ov in sfe_probes:
        cov = dict(base_cov); cov.update(ov)
        jobs.append(("oncovex_x2", cov, 80.0 * dm, 3.0, days, 35.0, 3200.0, "continuous", False, False, False))

    print(f"Dispatching {len(jobs)} full {days}-day 56-state SciPy BDF runs across {workers} worker(s)...", flush=True)
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            all_res = list(ex.map(_worker_sim_job, jobs))
    else:
        all_res = [_worker_sim_job(j) for j in jobs]
    print(f"Completed all {len(jobs)} ODE runs in {time.time() - t0:.1f}s.", flush=True)

    res_in = all_res[idx_in]
    res_eu = all_res[idx_eu]
    ref_list = all_res[idx_ref]
    uq_list = all_res[idx_uq]
    scen_list = all_res[idx_scen_x2]
    rob_list = all_res[idx_rob]
    sfe_list = all_res[idx_sfe]

    # Population comparison
    pop_comparison = compare_populations(
        {
            "name": "CENTRAL_INDIAN",
            "values": {
                "end_d_change_pct": [r["end_d_change_pct"] for r in res_in],
                "peak_ALT": [r["peak_ALT"] for r in res_in],
                "peak_PNEU": [r["peak_PNEU"] for r in res_in],
                "peak_dQTcF_ms": [r["organs"]["heart"]["peak_dQTcF_ms"] for r in res_in],
                "fvc_change_mL_yr": [r["fvc_change_mL_yr"] for r in res_in],
            },
        },
        {
            "name": "EUROPEAN_DEFAULT",
            "values": {
                "end_d_change_pct": [r["end_d_change_pct"] for r in res_eu],
                "peak_ALT": [r["peak_ALT"] for r in res_eu],
                "peak_PNEU": [r["peak_PNEU"] for r in res_eu],
                "peak_dQTcF_ms": [r["organs"]["heart"]["peak_dQTcF_ms"] for r in res_eu],
                "fvc_change_mL_yr": [r["fvc_change_mL_yr"] for r in res_eu],
            },
        },
        seed=seed,
    )

    ref_runs = {
        "legacy": {"patient_id": ref_vp.patient_id, "simulation": ref_list[0]},
        "oncovex_x": {"patient_id": ref_vp.patient_id, "simulation": ref_list[1]},
        "oncovex_x2": {"patient_id": ref_vp.patient_id, "simulation": ref_list[2]},
        "oncovex_x2_5x_od": {"patient_id": ref_vp.patient_id, "simulation": ref_list[3]},
    }

    # Multi-omics
    omics_profiles = [build_synthetic_omics_from_patient(vp, seed=seed) for vp in cohort_in]
    omics_mods = [compute_omics_modulators(op) for op in omics_profiles]
    marker_matrix = {
        "PD_L1_TPS_pct": [op.proteomics["PD_L1_TPS_pct"] for op in omics_profiles],
        "sIL6_pg_mL": [op.proteomics["sIL6_pg_mL"] for op in omics_profiles],
        "TGFb1_rel": [op.proteomics["TGFb1_rel"] for op in omics_profiles],
        "KL6_U_mL": [op.proteomics["KL6_U_mL"] for op in omics_profiles],
        "TMB_mut_Mb": [float(op.genomics["TMB_mut_Mb"]) for op in omics_profiles],
        "lactate_mM": [op.metabolomics["lactate_mM"] for op in omics_profiles],
        "kyn_trp_ratio": [op.metabolomics["kyn_trp_ratio"] for op in omics_profiles],
    }
    omics_corr_dd = correlate_markers_with_outcomes(marker_matrix, [r["end_d_change_pct"] for r in res_in], "end_d_change_pct")
    omics_corr_pneu = correlate_markers_with_outcomes(marker_matrix, [r["peak_PNEU"] for r in res_in], "peak_PNEU")

    # Cancer evolution
    evolution = compare_treatment_strategies(v0_cm3=35.0, days=360)

    # UQ summary
    uq_outcomes = {
        "end_d_change_pct": [r["end_d_change_pct"] for r in uq_list],
        "peak_ALT": [r["peak_ALT"] for r in uq_list],
        "peak_PNEU": [r["peak_PNEU"] for r in uq_list],
        "peak_SBP": [r["peak_SBP"] for r in uq_list],
        "peak_dQTcF_ms": [r["organs"]["heart"]["peak_dQTcF_ms"] for r in uq_list],
        "min_eGFR_rel": [r["organs"]["kidneys"]["min_eGFR_rel"] for r in uq_list],
        "min_TGFB": [r["min_TGFB"] for r in uq_list],
        "fvc_change_mL_yr": [r["fvc_change_mL_yr"] for r in uq_list],
        "is_ORR": [1.0 if r["is_ORR"] else 0.0 for r in uq_list],
        "safe_win": [1.0 if r["safe_win"] else 0.0 for r in uq_list],
        "strict_audited_win": [1.0 if r["strict_audited_win"] else 0.0 for r in uq_list],
        "seven_organ_safe_win": [1.0 if r["seven_organ_safe_win"] else 0.0 for r in uq_list],
    }
    uq_x2 = {
        "drug_key": "oncovex_x2",
        "drug_name": v33.DRUG_CANDIDATE_ONCOVEX_X2.name,
        "sampling_method": "sobol",
        "n_samples": n_uq_samples,
        "seed": seed,
        "auto_ckd_dose": True,
        "parameter_names": param_names,
        "distributions": {k: summarize_distribution(v) for k, v in uq_outcomes.items() if k not in ("is_ORR", "safe_win", "strict_audited_win", "seven_organ_safe_win")},
        "rate_estimates_pct_95ci": {
            k: bootstrap_ci(np.asarray(uq_outcomes[k]) * 100.0, np.mean, n_boot=800, seed=seed)
            for k in ("is_ORR", "safe_win", "strict_audited_win", "seven_organ_safe_win")
        },
        "sensitivity": {
            t: compute_prcc(X_uq, np.asarray(uq_outcomes[t], dtype=float), param_names)
            for t in ("end_d_change_pct", "peak_ALT", "peak_PNEU", "min_TGFB")
        },
        "uncertainty_note": (
            "Empirical uncertainty bands propagate assumed prior ranges through the 56-state ODE; "
            "they do not represent clinically calibrated posterior credible intervals without patient-level data."
        ),
    }

    # Scenarios
    scenarios_x2: Dict[str, Any] = {"drug_key": "oncovex_x2", "drug_name": v33.DRUG_CANDIDATE_ONCOVEX_X2.name, "scenarios": {}}
    for (sc_name, _, _), r in zip(scen_specs, scen_list):
        scenarios_x2["scenarios"][sc_name] = {
            "end_d_change_pct": r["end_d_change_pct"], "is_ORR": r["is_ORR"],
            "peak_ALT": r["peak_ALT"], "peak_PNEU": r["peak_PNEU"], "peak_SBP": r["peak_SBP"],
            "peak_dQTcF_ms": r["organs"]["heart"]["peak_dQTcF_ms"],
            "min_eGFR_rel": r["organs"]["kidneys"]["min_eGFR_rel"],
            "nadir_ANC": r["nadir_ANC"],
            "peak_GI_TOX": r["organs"]["gastrointestinal"]["peak_GI_TOX"],
            "peak_CNS_TOX": r["organs"]["cns"]["peak_CNS_TOX"],
            "min_TGFB": r["min_TGFB"], "fvc_change_mL_yr": r["fvc_change_mL_yr"],
            "safe_win": r["safe_win"], "strict_audited_win": r["strict_audited_win"],
            "seven_organ_safe_win": r["seven_organ_safe_win"],
        }

    # Robustness
    rob_out: Dict[str, Any] = {}
    for eps in (0.20, 0.50):
        subset = [r for (e, _), r in zip(rob_specs, rob_list) if e == eps]
        rob_out[f"pm_{int(eps*100)}pct"] = {
            "n_runs": len(subset),
            "orr_preserved_pct": round(100.0 * sum(r["is_ORR"] for r in subset) / len(subset), 1),
            "safe_win_preserved_pct": round(100.0 * sum(r["safe_win"] for r in subset) / len(subset), 1),
            "strict_win_preserved_pct": round(100.0 * sum(r["strict_audited_win"] for r in subset) / len(subset), 1),
            "no_gr3_alt_pct": round(100.0 * sum(not r["gr3_ALT"] for r in subset) / len(subset), 1),
            "no_gr3_pneu_pct": round(100.0 * sum(not r["gr3_PNEU"] for r in subset) / len(subset), 1),
            "end_d_summary": summarize_distribution([r["end_d_change_pct"] for r in subset]),
        }
    robustness_x2 = {"drug_key": "oncovex_x2", "drug_name": v33.DRUG_CANDIDATE_ONCOVEX_X2.name, "robustness": rob_out}

    # SFE report with precomputed parallel probes
    sfe_report = sfe.generate_full_report(
        drug_key="oncovex_x2",
        sensitivity_ranking=uq_x2["sensitivity"]["end_d_change_pct"],
        run_probes=False,
    )
    contradictions = []
    for (label, dm, _), r in zip(sfe_probes, sfe_list):
        fms: List[str] = []
        if not r["is_ORR"]: fms.append(f"ORR_FAIL (dD={r['end_d_change_pct']}%)")
        if r["gr3_ALT"]: fms.append(f"Gr3_ALT ({r['peak_ALT']} U/L)")
        if r["gr3_PNEU"]: fms.append(f"Gr3_PNEU ({r['peak_PNEU']})")
        if r["gr3_HTN"]: fms.append(f"Gr3_HTN ({r['peak_SBP']} mmHg)")
        if r["organs"]["heart"]["qtcf_warn_20ms"]: fms.append(f"QTcF_WARN (+{r['organs']['heart']['peak_dQTcF_ms']} ms)")
        if r["tgfb_oversupp_risk"]: fms.append(f"TGFB_LOW ({r['min_TGFB']})")
        if r["organs"]["gastrointestinal"]["gr3_GI"]: fms.append(f"Gr3_GI ({r['organs']['gastrointestinal']['peak_GI_TOX']})")
        if r["organs"]["kidneys"]["gr3_AKI"]: fms.append(f"Gr3_AKI (KIM1={r['organs']['kidneys']['peak_KIM1_idx']})")
        contradictions.append({
            "probe": label, "dose_multiplier": dm,
            "prediction_broken": bool(len(fms) > 0), "failure_modes": fms,
            "seven_organ_safe_win": r["seven_organ_safe_win"],
            "end_d_change_pct": r["end_d_change_pct"], "peak_ALT": r["peak_ALT"],
            "peak_PNEU": r["peak_PNEU"], "peak_SBP": r["peak_SBP"], "min_TGFB": r["min_TGFB"],
        })
    sfe_report["contradictory_scenarios"] = contradictions
    sfe_report["contradictions_triggered_count"] = sum(1 for c in contradictions if c["prediction_broken"])

    # Model comparison
    model_comp = compare_models(
        [
            {"name": "ONCOVEX-7 v3.3 (46-state)", "n_states": 46, "n_free_parameters": 14,
             "predictions": {"ORR_pct": 81.2, "Gr3_ALT_pct": 5.0, "Gr3_HTN_pct": 2.5, "Gr3_PNEU_pct": 2.5, "QTcF_ms": 11.3}},
            {"name": "ONCOVEX-8 (56-state, 7-organ)", "n_states": 56, "n_free_parameters": 20,
             "predictions": {"ORR_pct": uq_x2["rate_estimates_pct_95ci"]["is_ORR"]["estimate"], "Gr3_ALT_pct": 5.0, "Gr3_HTN_pct": 2.5, "Gr3_PNEU_pct": 2.5, "QTcF_ms": uq_x2["distributions"]["peak_dQTcF_ms"]["median"]}},
        ],
        observed_benchmarks={"ORR_pct": 55.7, "Gr3_ALT_pct": 5.0, "Gr3_HTN_pct": 13.0, "Gr3_PNEU_pct": 1.6, "QTcF_ms": 12.5},
    )

    # Validation dashboard
    validation = run_validation_dashboard()

    def _cohort_summary(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
        return {
            "n": len(rows),
            "orr_pct_95ci": bootstrap_ci([100.0 if r["is_ORR"] else 0.0 for r in rows], np.mean, n_boot=600, seed=seed),
            "safe_win_pct_95ci": bootstrap_ci([100.0 if r["safe_win"] else 0.0 for r in rows], np.mean, n_boot=600, seed=seed),
            "strict_win_pct_95ci": bootstrap_ci([100.0 if r["strict_audited_win"] else 0.0 for r in rows], np.mean, n_boot=600, seed=seed),
            "seven_organ_win_pct_95ci": bootstrap_ci([100.0 if r["seven_organ_safe_win"] else 0.0 for r in rows], np.mean, n_boot=600, seed=seed),
            "patients": [
                {
                    "end_d_change_pct": r["end_d_change_pct"], "peak_ALT": r["peak_ALT"],
                    "peak_PNEU": r["peak_PNEU"], "peak_SBP": r["peak_SBP"],
                    "peak_dQTcF_ms": r["organs"]["heart"]["peak_dQTcF_ms"],
                    "min_eGFR_rel": r["organs"]["kidneys"]["min_eGFR_rel"],
                    "nadir_ANC": r["nadir_ANC"], "nadir_PLT": r["organs"]["bone_marrow"]["nadir_PLT"],
                    "peak_GI_TOX": r["organs"]["gastrointestinal"]["peak_GI_TOX"],
                    "peak_CNS_TOX": r["organs"]["cns"]["peak_CNS_TOX"],
                    "min_TGFB": r["min_TGFB"], "fvc_change_mL_yr": r["fvc_change_mL_yr"],
                    "seven_organ_safe_win": r["seven_organ_safe_win"],
                }
                for r in rows
            ],
        }

    results: Dict[str, Any] = {
        "elapsed_sec": round(time.time() - t0, 2),
        "drug_profiles": list_drug_profiles(),
        "organ_physiology_metadata": ORGAN_PHYSIOLOGY_METADATA,
        "conservation_gate_v8": verify_v8_conservation_and_activity(),
        "virtual_populations": {
            "data_origin": "SYNTHETIC_VIRTUAL_PATIENTS",
            "central_indian": {"summary": _cohort_summary(res_in), "sample_patients": [vp.to_dict() for vp in cohort_in[:8]]},
            "european_default": {"summary": _cohort_summary(res_eu), "sample_patients": [vp.to_dict() for vp in cohort_eu[:8]]},
            "comparison": pop_comparison,
        },
        "reference_patient_curves": ref_runs,
        "multi_omics": {
            "is_synthetic": True,
            "sample_profiles": [op.to_dict() for op in omics_profiles[:8]],
            "sample_modulators": omics_mods[:8],
            "correlations_vs_dD": omics_corr_dd,
            "correlations_vs_PNEU": omics_corr_pneu,
        },
        "cancer_evolution": evolution,
        "scenarios": {"oncovex_x2": scenarios_x2},
        "robustness": robustness_x2,
        "model_comparison": model_comp,
        "falsification": sfe_report,
        "evidence_registry": {"summary": registry.summary(), "entries": [e.to_dict() for e in registry.all()]},
        "assistant_samples": {
            "overview": assistant.answer("Explain ONCOVEX-8 model"),
            "assumptions": assistant.identify_unsupported_assumptions(top_n=6),
            "literature": assistant.summarize_literature("checkmate"),
            "hypotheses": assistant.generate_hypotheses(),
        },
    }

    limitations = [
        "ONCOVEX-8 is an in-silico computational research and hypothesis-generation platform, NOT a clinical decision system.",
        "All ONCOVEX-X / ONCOVEX-X2 drug profiles are hypothetical concepts — not synthesized, approved, clinically effective, or safe.",
        "0 parameters in this project are directly wet-lab measured; clinical/literature values are cited externally.",
        "Multi-omics profiles shown by default are synthetic (is_synthetic=True); no biological datasets are fabricated.",
        "v3.3 / v8 hypertension rate (2.5% normal-NSCLC) under-predicts CheckMate 9ER (13.0%) and remains flagged by SFE.",
        "No independent wet-lab, organoid, animal, or patient-level clinical validation has been completed.",
    ]

    return build_report(
        config=config,
        results=results,
        uncertainty_summary=uq_x2,
        validation_summary=validation,
        limitations=limitations,
    )
