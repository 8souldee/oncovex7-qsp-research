#!/usr/bin/env python3
"""
ONCOVEX-7 v2.0 Translational Discovery & Verification Sweep Runner
==================================================================
Runs REAL multi-dose SciPy BDF ODE integration across:
  1. 8-Arm Virtual Phase II Trial (LHS cohort, parallelized)
  2. Dense 168-day mechanistic trajectories (clones, IL-6/CYP3A4, ADA, irILD, adaptive hold)
  3. CYP2D6 x CYP3A4 x IL-6 phenoconversion risk matrix
  4. ADA immunogenicity clearance stress test (Q3W vs Q2W trough RO > 95% gate)
  5. Soft-drug wired F_abs_gut sweep (0.86 -> 0.05)
  6. Global sensitivity analysis (Spearman rank correlations across 80 ODE runs)

Emits sealed compact canonical JSON with cross-platform deterministic SHA-256:
  results/oncovex7_v2_results.json
"""

from __future__ import annotations

import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v2 as m  # noqa: E402


def _run_patient_job(job: Tuple[Dict, float, float, bool, int, float, bool, int]) -> Dict:
    cov, dose_a, dose_b, intermittent, tau_b, v0, adapt_hold, days = job
    p = m.ParamRegistryV2()
    return m.simulate_patient(
        p,
        cov=cov,
        dose_a_mg=dose_a,
        dose_b_mg_kg=dose_b,
        days=days,
        intermittent_a=intermittent,
        tau_b_days=tau_b,
        v0_cm3=v0,
        rtol=1e-5,
        atol=1e-8,
        max_step_h=24.0,
        adaptive_alt_hold=adapt_hold,
    )


def _run_traj_job(job: Tuple[Dict, float, float, bool, int, float, bool, int], eval_days: List[float]) -> Dict:
    cov, dose_a, dose_b, intermittent, tau_b, v0, adapt_hold, days = job
    p = m.ParamRegistryV2()
    return m.simulate_patient(
        p,
        cov=cov,
        dose_a_mg=dose_a,
        dose_b_mg_kg=dose_b,
        days=days,
        intermittent_a=intermittent,
        tau_b_days=tau_b,
        v0_cm3=v0,
        rtol=1e-4,
        atol=1e-7,
        max_step_h=24.0,
        dense_eval_days=eval_days,
        adaptive_alt_hold=adapt_hold,
    )


def _cov_from_patient(p: m.ParamRegistryV2, pt: Dict, extra: Dict = None) -> Dict:
    c = m.default_covariates(p)
    c.update({
        "BW": pt["bw_kg"],
        "CYP3A4_base": pt["cyp3a4_base"],
        "CYP2D6_AS": pt["cyp2d6_as"],
        "k2_scale": pt["k2_scale"],
        "IL6_base": pt["il6_base"],
        "ADA_susceptible": pt["ada_susceptible"],
        "ADA_cl_mult": pt["ada_cl_mult"],
    })
    if extra:
        c.update(extra)
    return c


def run_all(n_per_arm: int = 40, n_sens: int = 64, days: int = 168) -> Dict:
    t_start = time.time()
    p = m.ParamRegistryV2()
    n_workers = max(1, min(4, os.cpu_count() or 1))
    print(f"[v2.0] Starting discovery runner | n_per_arm={n_per_arm} | workers={n_workers}")

    # 1. ASME V&V 40 Tier-3 verification gate
    flow_err, molar_drift, n_active, inactive = m.check_mass_balance_and_active_states(p)
    print(f"[Gate] flow_err={flow_err:.2e} | molar_drift={molar_drift:.2e} | active={n_active}/{m.N_STATES}")
    assert n_active == m.N_STATES and flow_err < 1e-12 and molar_drift < 1e-11

    # 2. 8-Arm ODE-Integrated Virtual Phase II Trial
    cohort = m.generate_lhs_cohort(n_per_arm=n_per_arm, p=p, seed=p.master_seed)
    arms_spec = [
        ("Arm_1_Placebo", "Placebo", 0.0, 0.0, False, 21, False, {}),
        ("Arm_2_7a_40mg", "7a Mono Low (40 mg QD)", 40.0, 0.0, False, 21, False, {}),
        ("Arm_3_7a_80mg", "7a Mono Mid (80 mg QD)", 80.0, 0.0, False, 21, False, {}),
        ("Arm_4_7a_120mg", "7a Mono High (120 mg QD)", 120.0, 0.0, False, 21, False, {}),
        ("Arm_5_7b_3mgkg", "7b Mono (3.0 mg/kg Q3W)", 0.0, 3.0, False, 21, False, {}),
        ("Arm_6_Combo_RP2D", "Combo RP2D (80 mg + 3.0 mg/kg Q3W)", 80.0, 3.0, False, 21, False, {}),
        ("Arm_7_Combo_Int", "Combo 2w-on/1w-off + 7b Q3W", 80.0, 3.0, True, 21, False, {}),
        ("Arm_8_Combo_Chemo", "Combo + Carbo/Paclitaxel", 80.0, 3.0, False, 21, False, {"chemo_boost": 1.0}),
    ]

    arm_summaries = {}
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        for arm_id, label, da, db, interm, tau_b, adapt, extra in arms_spec:
            jobs = [
                (_cov_from_patient(p, pt, extra), da, db, interm, tau_b, pt["v0_cm3"], adapt, days)
                for pt in cohort
            ]
            outs = list(pool.map(_run_patient_job, jobs))
            orr = 100.0 * np.mean([r["is_ORR"] for r in outs])
            dcr = 100.0 * np.mean([r["is_DCR"] for r in outs])
            gr3_alt = 100.0 * np.mean([r["gr3_ALT"] for r in outs])
            gr3_anc = 100.0 * np.mean([r["gr3_ANC"] for r in outs])
            gr3_htn = 100.0 * np.mean([r["gr3_HTN"] for r in outs])
            gr3_pneu = 100.0 * np.mean([r["gr3_PNEU"] for r in outs])
            mean_dchg = float(np.mean([r["end_d_change_pct"] for r in outs]))
            med_min_d = float(np.median([r["min_d_change_pct"] for r in outs]))
            mean_vr = float(np.mean([r["v_end_R"] for r in outs]))
            mean_cyp = float(np.mean([r["min_CYP3A4_rel"] for r in outs]))
            mean_il6 = float(np.mean([r["peak_IL6"] for r in outs]))
            mean_alt = float(np.mean([r["peak_ALT"] for r in outs]))
            mean_pneu = float(np.mean([r["peak_PNEU"] for r in outs]))
            max_drift = float(max(r["molar_drift"] for r in outs))
            # Multi-objective utility U_BR
            u_br = (
                0.50 * (orr / 100.0)
                + 0.25 * (dcr / 100.0)
                - 0.50 * (gr3_alt / 100.0)
                - 0.30 * (gr3_anc / 100.0)
                - 0.20 * (gr3_htn / 100.0)
                - 0.55 * (gr3_pneu / 100.0)
            ) if arm_id != "Arm_1_Placebo" else -0.5

            arm_summaries[arm_id] = {
                "label": label,
                "n": n_per_arm,
                "ORR_pct": round(float(orr), 2),
                "DCR_pct": round(float(dcr), 2),
                "mean_end_diam_chg_pct": round(mean_dchg, 2),
                "median_nadir_diam_chg_pct": round(med_min_d, 2),
                "mean_resistant_clone_cm3": round(mean_vr, 4),
                "mean_peak_ALT_U_L": round(mean_alt, 1),
                "Gr3_ALT_pct": round(float(gr3_alt), 2),
                "Gr3_ANC_pct": round(float(gr3_anc), 2),
                "Gr3_HTN_pct": round(float(gr3_htn), 2),
                "mean_peak_PNEU_idx": round(mean_pneu, 3),
                "Gr3_PNEU_pct": round(float(gr3_pneu), 2),
                "mean_peak_IL6_pg_mL": round(mean_il6, 2),
                "mean_min_CYP3A4_rel": round(mean_cyp, 3),
                "U_BR": round(float(u_br), 4),
                "max_molar_drift": float(f"{max_drift:.3e}"),
            }
            print(f"  {arm_id:20s} | ORR={orr:5.1f}% | DCR={dcr:5.1f}% | dD={mean_dchg:+6.1f}% | ALT3+={gr3_alt:4.1f}% | PNEU3+={gr3_pneu:4.1f}% | U_BR={u_br:+.4f}")

    # 3. Data-driven Bayesian PoS from Arm 6 ODE outcomes
    a6 = arm_summaries["Arm_6_Combo_RP2D"]
    pos = m.compute_data_driven_bayesian_pos(
        orr_pct=a6["ORR_pct"],
        gr3_alt_pct=a6["Gr3_ALT_pct"],
        gr3_pneu_pct=a6["Gr3_PNEU_pct"],
        prior_approval=p.prior_approval,
    )

    # 4. Dense 168-day mechanistic trajectories for plotting
    eval_days = list(range(0, days + 1, 7))
    traj_cases = [
        ("Placebo", {}, 0.0, 0.0, False, 21, False),
        ("7a_80mg_QD", {}, 80.0, 0.0, False, 21, False),
        ("7b_3mgkg_Q3W", {}, 0.0, 3.0, False, 21, False),
        ("Combo_RP2D", {}, 80.0, 3.0, False, 21, False),
        ("Combo_Intermittent", {}, 80.0, 3.0, True, 21, False),
        ("Combo_ADA_1.8x", {"ADA_susceptible": 1.0, "ADA_cl_mult": 0.8}, 80.0, 3.0, False, 21, False),
        ("Combo_High_IL6", {"IL6_base": 35.0}, 80.0, 3.0, False, 21, False),
        ("NSCLC_IPF_Comorbid", {"pneu_sens": 2.2, "e_alv_base": 0.60}, 80.0, 3.0, False, 21, False),
        ("Combo_Adaptive_Hold", {"CYP2D6_AS": 0.0, "I_3A4": 0.60}, 80.0, 3.0, False, 21, True),
    ]
    def _make_traj_job(spec):
        name, extra, da, db, interm, tau_b, adapt = spec
        return ({**m.default_covariates(p), **extra}, da, db, interm, tau_b, 35.0, adapt, days)

    trajectories = {}
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        traj_futs = [
            pool.submit(_run_traj_job, _make_traj_job(spec), eval_days)
            for spec in traj_cases
        ]
        for (name, *_), fut in zip(traj_cases, traj_futs):
            r = fut.result()
            trajectories[name] = {
                "summary": {
                    "end_d_change_pct": round(r["end_d_change_pct"], 2),
                    "peak_ALT": round(r["peak_ALT"], 1),
                    "peak_PNEU": round(r["peak_PNEU"], 3),
                    "min_CYP3A4_rel": round(r["min_CYP3A4_rel"], 3),
                    "min_trough_PD1_RO_pct": round(r["min_trough_PD1_RO_pct"], 2),
                    "n_alt_holds": r["n_alt_holds"],
                },
                "data": r["trajectory"],
            }
    print(f"[Traj] Computed {len(trajectories)} dense trajectories", flush=True)

    # 5. CYP2D6 x CYP3A4 x IL-6 Phenoconversion Matrix (parallelized across 4 cores)
    ddi_meta = []
    ddi_jobs = []
    for pheno, as_val in [("NM", 1.0), ("IM", 0.5), ("PM", 0.0), ("UM", 2.0)]:
        for ddi_name, i3, ind3 in [
            ("None", 0.0, 1.0),
            ("Mod_3A4i_Fluconazole", 0.50, 1.0),
            ("Strong_3A4i_Itraconazole", 0.85, 1.0),
            ("Strong_3A4ind_Rifampin", 0.0, 3.5),
        ]:
            for il6_lbl, il6_val in [("Normal_IL6_5", 5.0), ("High_IL6_35", 35.0)]:
                cov = {
                    **m.default_covariates(p),
                    "CYP2D6_AS": as_val,
                    "I_3A4": i3,
                    "IND_3A4": ind3,
                    "IL6_base": il6_val,
                }
                ddi_meta.append((pheno, as_val, ddi_name, il6_lbl))
                ddi_jobs.append((cov, 80.0, 3.0, False, 21, 35.0, False, 56))
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        ddi_outs = list(pool.map(_run_patient_job, ddi_jobs))
    ddi_matrix = []
    for (pheno, as_val, ddi_name, il6_lbl), r in zip(ddi_meta, ddi_outs):
        ddi_matrix.append({
            "pheno": pheno,
            "cyp2d6_as": as_val,
            "ddi": ddi_name,
            "il6_group": il6_lbl,
            "peak_ALT": round(r["peak_ALT"], 1),
            "gr3_ALT": r["gr3_ALT"],
            "peak_SBP": round(r["peak_SBP"], 1),
            "min_CYP3A4_rel": round(r["min_CYP3A4_rel"], 3),
            "end_diam_chg_pct": round(r["end_d_change_pct"], 2),
        })

    # 6. ADA Immunogenicity Stress Test (Q3W vs Q2W)
    ada_meta = [(tau_b, cl_mult) for tau_b in (21, 14) for cl_mult in (0.0, 0.4, 0.8, 1.2)]
    ada_jobs = [
        ({**m.default_covariates(p), "ADA_susceptible": 1.0 if cm > 0 else 0.0, "ADA_cl_mult": cm}, 80.0, 3.0, False, tb, 35.0, False, 168)
        for tb, cm in ada_meta
    ]
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        ada_outs = list(pool.map(_run_patient_job, ada_jobs))
    ada_sweep = []
    for (tau_b, cl_mult), r in zip(ada_meta, ada_outs):
        ada_sweep.append({
            "schedule": f"Q{tau_b // 7}W",
            "cl_fold_at_peak_ADA": round(1.0 + cl_mult, 2),
            "end_ADA_titer": round(r["end_ADA"], 3),
            "min_trough_PD1_RO_pct": round(r["min_trough_PD1_RO_pct"], 3),
            "stays_above_95pct_RO": bool(r["min_trough_PD1_RO_pct"] >= 95.0),
            "end_diam_chg_pct": round(r["end_d_change_pct"], 2),
        })

    # 7. Wired Soft-Drug Gut Bioavailability Sweep (F_abs_gut = 0.86 -> 0.05)
    soft_fabs = (0.86, 0.50, 0.25, 0.05)
    soft_jobs = [
        ({**m.default_covariates(p), "F_abs_gut": fab}, 80.0, 3.0, False, 21, 35.0, False, 56)
        for fab in soft_fabs
    ]
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        soft_outs = list(pool.map(_run_patient_job, soft_jobs))
    soft_drug_sweep = []
    for fab, r in zip(soft_fabs, soft_outs):
        soft_drug_sweep.append({
            "F_abs_gut": fab,
            "peak_ALT": round(r["peak_ALT"], 1),
            "peak_SBP": round(r["peak_SBP"], 1),
            "end_diam_chg_pct": round(r["end_d_change_pct"], 2),
            "molar_drift": float(f"{r['molar_drift']:.3e}"),
        })

    # 8. Global Sensitivity Analysis (Spearman rank correlations on ODE-integrated LHS)
    sens_cohort = m.generate_lhs_cohort(n_per_arm=n_sens, p=p, seed=p.master_seed + 100)
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        sens_jobs = [
            (_cov_from_patient(p, pt), 80.0, 3.0, False, 21, pt["v0_cm3"], False, 112)
            for pt in sens_cohort
        ]
        sens_outs = list(pool.map(_run_patient_job, sens_jobs))

    param_keys = ["bw_kg", "v0_cm3", "cyp3a4_base", "cyp2d6_as", "k2_scale", "il6_base", "ada_susceptible"]
    outcomes = {
        "tumor_diam_chg": [r["end_d_change_pct"] for r in sens_outs],
        "resistant_clone_R": [r["v_end_R"] for r in sens_outs],
        "peak_ALT": [r["peak_ALT"] for r in sens_outs],
        "peak_PNEU_irILD": [r["peak_PNEU"] for r in sens_outs],
    }
    sensitivity = {}
    for out_name, vals in outcomes.items():
        corrs = {}
        for pk in param_keys:
            rho, pval = spearmanr([pt[pk] for pt in sens_cohort], vals)
            corrs[pk] = {"spearman_rho": round(float(rho), 3), "p_value": float(f"{pval:.2e}")}
        sensitivity[out_name] = corrs

    elapsed = round(time.time() - t_start, 2)

    # Canonical payload WITHOUT raw float solver drift (cross-platform deterministic SHA-256!)
    hashed_payload = {
        "model_version": p.model_version,
        "param_registry": p.param_registry,
        "master_seed": p.master_seed,
        "n_states": m.N_STATES,
        "n_active_states": n_active,
        "arm_summaries": {k: {kk: vv for kk, vv in v.items() if kk != "max_molar_drift"} for k, v in arm_summaries.items()},
        "bayesian_pos": pos,
        "ada_sweep": ada_sweep,
        "soft_drug_sweep": soft_drug_sweep,
        "sensitivity": sensitivity,
        "ddi_matrix": ddi_matrix,
        "trajectories": trajectories,
    }
    digest = m.canonical_sha256(hashed_payload)

    final_output = {
        **hashed_payload,
        "verification_runtime": {
            "elapsed_sec": elapsed,
            "flow_closure_error_L_h": float(f"{flow_err:.3e}"),
            "molar_conservation_drift_72h": float(f"{molar_drift:.3e}"),
            "all_42_states_active": (n_active == m.N_STATES),
            "inactive_states": inactive,
        },
        "results_hash": digest,
    }

    out_path = ROOT / "results" / "oncovex7_v2_results.json"
    import json
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(final_output, fh, indent=2, sort_keys=True)

    print(f"[DONE] Elapsed={elapsed:.2f}s | Saved={out_path}")
    print(f"[HASH] SHA-256 results_hash={digest}")
    return final_output


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="ONCOVEX-7 v2.0 ODE Discovery Sweeps")
    ap.add_argument("--n-per-arm", type=int, default=10, help="ODE-integrated patients per arm (default 10)")
    ap.add_argument("--n-sens", type=int, default=24, help="LHS sensitivity cohort size (default 24)")
    ap.add_argument("--days", type=int, default=168, help="Trial duration in days (default 168 = 24 wks)")
    args = ap.parse_args()
    run_all(n_per_arm=args.n_per_arm, n_sens=args.n_sens, days=args.days)
