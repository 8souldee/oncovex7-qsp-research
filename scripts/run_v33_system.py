#!/usr/bin/env python3
"""
ONCOVEX-7 v3.3 Complete System Benchmark
========================================
Runs the full recalibrated verification suite across:
  1. 46/46 active state, flow closure & 72-h molar conservation gates.
  2. Paired 16-patient Central Indian Virtual Lab (fragile ILD + TB rifampin + azole + CKD-3/4):
       - Placebo
       - ONCOVEX-7 Legacy v2
       - ONCOVEX-X (v3.1 hand-designed, aggressive TGF-beta=0.55)
       - ONCOVEX-X2 (v3.3 cloud-evolved C1-R08 + automatic CKD/ALT dosing!)
  3. Recalibrated real N=40 normal-NSCLC CheckMate 9ER benchmark check (ALT, HTN, PNEU).
  4. 1x -> 50x Overdose Failure verification on ONCOVEX-X2.
  5. CKD Stage 4 kidney failure test (fixed dose vs automatic 65% renal dose adjustment!).
"""

from __future__ import annotations

import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v2 as v2  # noqa: E402
import oncovex7_v22_upgrades as u  # noqa: E402
import oncovex7_v31_dual_organ as v31  # noqa: E402
import oncovex7_v33_system as v33  # noqa: E402


def _job(args: Tuple[v31.DrugCandidateProfile, Dict, float, float, float, float, int, bool, bool]) -> Dict:
    drug, cov, da, db, v0, fvc0, days, hold, ckd_auto = args
    return v33.simulate_patient_v33(
        drug, cov, dose_a_mg=da, dose_b_mg_kg=db, days=days,
        v0_cm3=v0, fvc0_ml=fvc0, adaptive_alt_hold=hold, auto_ckd_dose=ckd_auto,
    )


def _summarize(name: str, outs: List[Dict]) -> Dict:
    n = len(outs)
    return {
        "arm": name,
        "n": n,
        "ORR_pct": round(100.0 * sum(r["is_ORR"] for r in outs) / n, 1),
        "SAFE_WIN_pct": round(100.0 * sum(r["safe_win"] for r in outs) / n, 1),
        "STRICT_AUDITED_WIN_pct": round(100.0 * sum(r["strict_audited_win"] for r in outs) / n, 1),
        "Gr3_ALT_pct": round(100.0 * sum(r["gr3_ALT"] for r in outs) / n, 1),
        "Gr3_PNEU_pct": round(100.0 * sum(r["gr3_PNEU"] for r in outs) / n, 1),
        "Gr3_HTN_pct": round(100.0 * sum(r["gr3_HTN"] for r in outs) / n, 1),
        "Gr3_ANC_pct": round(100.0 * sum(r["gr3_ANC"] for r in outs) / n, 1),
        "TGFB_oversupp_risk_pct": round(100.0 * sum(r["tgfb_oversupp_risk"] for r in outs) / n, 1),
        "mean_end_diam_chg_pct": round(float(np.mean([r["end_d_change_pct"] for r in outs])), 2),
        "mean_peak_ALT_U_L": round(float(np.mean([r["peak_ALT"] for r in outs])), 1),
        "mean_peak_SBP_mmHg": round(float(np.mean([r["peak_SBP"] for r in outs])), 1),
        "mean_peak_PNEU": round(float(np.mean([r["peak_PNEU"] for r in outs])), 3),
        "mean_min_TGFB": round(float(np.mean([r["min_TGFB"] for r in outs])), 3),
        "mean_FVC_change_mL_yr": round(float(np.mean([r["fvc_change_mL_yr"] for r in outs])), 1),
    }


def main() -> None:
    t0 = time.time()
    p2 = v2.ParamRegistryV2()

    g_x2 = v33.check_v33_gates(v33.DRUG_CANDIDATE_ONCOVEX_X2)
    print(f"[v3.3 Gate ONCOVEX-X2] active={g_x2['active_states']}/46 | flow={g_x2['flow_closure_error_L_h']:.1e} | drift={g_x2['molar_drift_72h']:.2e}")
    assert g_x2["active_states"] == 46 and g_x2["molar_drift_72h"] < 1e-11

    # Paired 16-patient Central Indian cohort (fragile ILD + TB + azole + 3 CKD patients)
    cohort = u.generate_population_cohort(
        n_patients=16, p=p2, population="CENTRAL_INDIAN",
        seed=p2.master_seed + 31, fragile_lung_frac=0.50, tb_rifampin_frac=0.25,
    )
    for i, pt in enumerate(cohort):
        pt["on_azole"] = (not pt["tb_rifampin"]) and (i in (1, 9))
        pt["renal_rel"] = 0.25 if i == 4 else (0.50 if i in (7, 13) else 1.0)
        pt["fvc0_ml"] = 2650.0 if pt["lung_group"] == "Fragile_ILD" else 3250.0
        pt["fib_base"] = 1.15 if pt["lung_group"] == "Fragile_ILD" else 1.00

    def make_cov(pt: Dict) -> Dict:
        return {
            "BW": pt["bw_kg"], "CYP3A4_base": pt["cyp3a4_base"], "CYP2D6_AS": pt["cyp2d6_as"],
            "I_3A4": 0.65 if pt["on_azole"] else 0.0,
            "IND_3A4": 3.5 if pt["tb_rifampin"] else 1.0,
            "ADA_susceptible": pt["ada_susceptible"], "ADA_cl_mult": pt["ada_cl_mult"],
            "k2_scale": pt["k2_scale"], "pneu_sens": pt["pneu_sens"],
            "IL6_base": pt["il6_base"], "F_abs_gut": 0.86,
            "e_alv_base": pt["e_alv_base"], "chemo_boost": 0.0,
            "fib_base": pt["fib_base"], "renal_rel": pt["renal_rel"],
        }

    arms = [
        ("Placebo", v31.DRUG_LEGACY_ONCOVEX7, 0.0, 0.0, False, False),
        ("ONCOVEX-7 (Legacy v2)", v31.DRUG_LEGACY_ONCOVEX7, 80.0, 3.0, False, False),
        ("ONCOVEX-X (v3.1 TGFb=0.55)", v31.DRUG_CANDIDATE_ONCOVEX_X, 80.0, 3.0, False, False),
        ("ONCOVEX-X2 (v3.3 + Auto-Rx)", v33.DRUG_CANDIDATE_ONCOVEX_X2, 80.0, 3.0, True, True),
    ]
    n_workers = max(1, min(4, os.cpu_count() or 1))
    norm_cohort = u.generate_population_cohort(40, p2, population="EUROPEAN_DEFAULT", seed=2026, fragile_lung_frac=0.0, tb_rifampin_frac=0.0)
    raw = {}
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        for name, drug, da, db, hold, auto_ckd in arms:
            jobs = [(drug, make_cov(pt), da, db, pt["v0_cm3"], pt["fvc0_ml"], 168, hold, auto_ckd) for pt in cohort]
            raw[name] = list(pool.map(_job, jobs))
        nsclc_jobs = [
            (v31.DRUG_LEGACY_ONCOVEX7, {
                "BW": pt["bw_kg"], "CYP3A4_base": pt["cyp3a4_base"], "CYP2D6_AS": pt["cyp2d6_as"],
                "I_3A4": 0.0, "IND_3A4": 1.0, "ADA_susceptible": pt["ada_susceptible"],
                "ADA_cl_mult": pt["ada_cl_mult"], "k2_scale": pt["k2_scale"],
                "pneu_sens": pt["pneu_sens"], "IL6_base": pt["il6_base"], "F_abs_gut": 0.86,
                "e_alv_base": pt["e_alv_base"], "chemo_boost": 0.0, "fib_base": 1.0, "renal_rel": 1.0,
            }, 80.0, 3.0, pt["v0_cm3"], 3250.0, 168, False, False)
            for pt in norm_cohort
        ]
        nsclc_outs = list(pool.map(_job, nsclc_jobs))

    # Overdose + CKD Stage 4 Auto-Rx verification
    cov_norm = {
        "BW": 70.0, "CYP3A4_base": 1.0, "CYP2D6_AS": 1.0, "I_3A4": 0.0, "IND_3A4": 1.0,
        "ADA_susceptible": 0.0, "ADA_cl_mult": 0.0, "k2_scale": 1.0, "pneu_sens": 1.0,
        "IL6_base": 5.0, "F_abs_gut": 0.86, "e_alv_base": 0.85, "chemo_boost": 0.0,
        "fib_base": 1.0, "renal_rel": 1.0,
    }
    od_rows = []
    for mult in (1, 5, 10, 50):
        r = v33.simulate_patient_v33(v33.DRUG_CANDIDATE_ONCOVEX_X2, cov_norm, dose_a_mg=80.0 * mult, dose_b_mg_kg=3.0 * min(mult, 10), days=84)
        od_rows.append({"dose_mult": mult, "ALT": r["peak_ALT"], "SBP": r["peak_SBP"], "PNEU": r["peak_PNEU"], "FVC_yr": r["fvc_change_mL_yr"], "min_TGFB": r["min_TGFB"]})

    ckd_fixed = v33.simulate_patient_v33(v33.DRUG_CANDIDATE_ONCOVEX_X2, dict(cov_norm, renal_rel=0.25), auto_ckd_dose=False, days=168)
    ckd_auto = v33.simulate_patient_v33(v33.DRUG_CANDIDATE_ONCOVEX_X2, dict(cov_norm, renal_rel=0.25), auto_ckd_dose=True, days=168)

    summaries = [_summarize(k, v) for k, v in raw.items()]
    ild_idx = [i for i, pt in enumerate(cohort) if pt["lung_group"] == "Fragile_ILD"]
    ild_leg = _summarize("ILD_Legacy", [raw["ONCOVEX-7 (Legacy v2)"][i] for i in ild_idx])
    ild_x2 = _summarize("ILD_ONCOVEX_X2", [raw["ONCOVEX-X2 (v3.3 + Auto-Rx)"][i] for i in ild_idx])

    cal_check = {
        "n": 40,
        "modeled_Gr3_ALT_pct": round(100.0 * sum(r["gr3_ALT"] for r in nsclc_outs) / 40.0, 2),
        "benchmark_9ER_ALT_pct": 5.0,
        "modeled_Gr3_HTN_pct": round(100.0 * sum(r["gr3_HTN"] for r in nsclc_outs) / 40.0, 2),
        "benchmark_9ER_HTN_pct": 13.0,
        "modeled_Gr3_PNEU_pct": round(100.0 * sum(r["gr3_PNEU"] for r in nsclc_outs) / 40.0, 2),
        "benchmark_PMC12364688_PNEU_pct": 1.6,
    }

    payload = {
        "version": "ONCOVEX7-v3.3-UNIFIED-SYSTEM",
        "candidate_promoted": "ONCOVEX-X2 (derived from cloud winner C1-R08)",
        "status": "IN_SILICO_HYPOTHESIS_NOT_A_REAL_DRUG",
        "tumor_kill_parameters_frozen": True,
        "gates": g_x2,
        "recalibrated_N40_normal_nsclc": cal_check,
        "head_to_head_arms": summaries,
        "fragile_ILD_subgroup": [ild_leg, ild_x2],
        "ckd_stage4_auto_dose_demo": {
            "fixed_80mg": {"dose_mg": ckd_fixed["dose_a_mg_used"], "dD_pct": ckd_fixed["end_d_change_pct"], "ALT": ckd_fixed["peak_ALT"], "SBP": ckd_fixed["peak_SBP"], "PNEU": ckd_fixed["peak_PNEU"]},
            "auto_adjusted": {"dose_mg": ckd_auto["dose_a_mg_used"], "dD_pct": ckd_auto["end_d_change_pct"], "ALT": ckd_auto["peak_ALT"], "SBP": ckd_auto["peak_SBP"], "PNEU": ckd_auto["peak_PNEU"], "alerts": ckd_auto["alerts"]},
        },
        "overdose_sweep_oncovex_x2": od_rows,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    payload["results_hash"] = v33.canonical_sha256({k: v for k, v in payload.items() if k != "elapsed_sec"})
    out = ROOT / "results" / "oncovex7_v33_system.json"
    out.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")

    print(f"\n=== v3.3 UNIFIED SYSTEM HEAD-TO-HEAD ({payload['elapsed_sec']}s) ===")
    for s in summaries:
        print(f"  {s['arm']:28s} | ORR={s['ORR_pct']:5.1f}% | SAFE={s['SAFE_WIN_pct']:5.1f}% | STRICT={s['STRICT_AUDITED_WIN_pct']:5.1f}% | ALT3+={s['Gr3_ALT_pct']:4.1f}% | PNEU3+={s['Gr3_PNEU_pct']:4.1f}% | HTN3+={s['Gr3_HTN_pct']:4.1f}% | TGFb_min={s['mean_min_TGFB']:.3f} | FVC={s['mean_FVC_change_mL_yr']:+6.1f}")
    print("\n--- Recalibrated Real N=40 Normal NSCLC ---")
    print(f"  ALT3+={cal_check['modeled_Gr3_ALT_pct']}% (ref 5.0%) | HTN3+={cal_check['modeled_Gr3_HTN_pct']}% (ref 13.0%) | PNEU3+={cal_check['modeled_Gr3_PNEU_pct']}% (ref 1.6%)")
    print("\n--- CKD Stage 4 Auto-Dose Check ---")
    print(f"  Fixed 80 mg: ALT={ckd_fixed['peak_ALT']} SBP={ckd_fixed['peak_SBP']} PNEU={ckd_fixed['peak_PNEU']} dD={ckd_fixed['end_d_change_pct']}%")
    print(f"  Auto  {ckd_auto['dose_a_mg_used']} mg: ALT={ckd_auto['peak_ALT']} SBP={ckd_auto['peak_SBP']} PNEU={ckd_auto['peak_PNEU']} dD={ckd_auto['end_d_change_pct']}%")
    print(f"\nSHA-256: {payload['results_hash']}")


if __name__ == "__main__":
    main()
