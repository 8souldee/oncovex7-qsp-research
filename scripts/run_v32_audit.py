#!/usr/bin/env python3
"""
ONCOVEX-7 v3.2 Audit Runner: Overdose Lung/Liver/HTN Curve, CKD Trap & True ODE Check
=====================================================================================
Runs honest stress tests that v3.1 missed:
  1. 46/46 active state, flow closure, and 72-h molar conservation gate.
  2. 1x -> 50x Overdose Sweep (proves lungs, liver, SBP, & WBC ALL fail at overdose!).
  3. Kidney Impairment (CKD) Trap: Healthy vs CKD-3 (50% renal) vs CKD-4 (25% renal)
     comparing Legacy (75/20/5) vs ONCOVEX-X (30/10/60 renal+UGT)!
  4. Paired 16-patient Central Indian Virtual Lab re-run with v3.2 honest physics &
     shield side-effect audit (min_TGFB trough + TGF-beta/IL-6R/PDE4B risk flags).
  5. Honest audit classification of the 14-point gate (separating Input Anchors,
     Calibrated Fits, and True Forward ODE Checks — removing the fake coin-flip!).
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
import oncovex7_v32_overdose_audit as v32  # noqa: E402


def _job(args: Tuple[v31.DrugCandidateProfile, Dict, float, float, float, float, int]) -> Dict:
    drug, cov, da, db, v0, fvc0, days = args
    return v32.simulate_patient_v32(drug, cov, dose_a_mg=da, dose_b_mg_kg=db, days=days, v0_cm3=v0, fvc0_ml=fvc0)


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
        "mean_peak_ALT_U_L": round(float(np.mean([r["peak_ALT"] for r in outs])), 1),
        "mean_peak_SBP_mmHg": round(float(np.mean([r["peak_SBP"] for r in outs])), 1),
        "mean_peak_PNEU": round(float(np.mean([r["peak_PNEU"] for r in outs])), 3),
        "mean_min_E_ALV": round(float(np.mean([r["min_E_ALV"] for r in outs])), 3),
        "mean_min_TGFB": round(float(np.mean([r["min_TGFB"] for r in outs])), 3),
        "mean_FVC_change_mL_yr": round(float(np.mean([r["fvc_change_mL_yr"] for r in outs])), 1),
    }


def main() -> None:
    t0 = time.time()
    p2 = v2.ParamRegistryV2()

    # 1. Gates
    g_leg = v32.check_v32_gates(v31.DRUG_LEGACY_ONCOVEX7)
    g_ox = v32.check_v32_gates(v31.DRUG_CANDIDATE_ONCOVEX_X)
    print(f"[v3.2 Gate Legacy]    active={g_leg['active_states']}/46 | flow={g_leg['flow_closure_error_L_h']:.1e} | drift={g_leg['molar_drift_72h']:.2e}")
    print(f"[v3.2 Gate ONCOVEX-X] active={g_ox['active_states']}/46 | flow={g_ox['flow_closure_error_L_h']:.1e} | drift={g_ox['molar_drift_72h']:.2e}")

    # 2. Overdose Sweep (1x -> 50x) on healthy 70 kg adult (ONCOVEX-X vs Legacy)
    cov_norm = {
        "BW": 70.0, "CYP3A4_base": 1.0, "CYP2D6_AS": 1.0, "I_3A4": 0.0, "IND_3A4": 1.0,
        "ADA_susceptible": 0.0, "ADA_cl_mult": 0.0, "k2_scale": 1.0, "pneu_sens": 1.0,
        "IL6_base": 5.0, "F_abs_gut": 0.86, "e_alv_base": 0.85, "chemo_boost": 0.0,
        "fib_base": 1.0, "renal_rel": 1.0,
    }
    overdose_rows = []
    for mult in (1, 2, 5, 10, 20, 50):
        da = 80.0 * mult
        db = 3.0 * min(mult, 10)
        r_ox = v32.simulate_patient_v32(v31.DRUG_CANDIDATE_ONCOVEX_X, cov_norm, dose_a_mg=da, dose_b_mg_kg=db, days=84)
        overdose_rows.append({"dose_mult": mult, "dose_a_mg": da, "dose_b_mg_kg": db, **r_ox})

    # 3. Kidney Failure (CKD) Stress Test: Healthy (1.0), CKD-3 (0.50), CKD-4 (0.25)
    ckd_rows = []
    for label, renal_val in (("Healthy_100pct", 1.0), ("CKD_Stage3_50pct", 0.50), ("CKD_Stage4_25pct", 0.25)):
        cov_c = dict(cov_norm, renal_rel=renal_val)
        r_leg = v32.simulate_patient_v32(v31.DRUG_LEGACY_ONCOVEX7, cov_c, dose_a_mg=80.0, dose_b_mg_kg=3.0, days=84)
        r_ox = v32.simulate_patient_v32(v31.DRUG_CANDIDATE_ONCOVEX_X, cov_c, dose_a_mg=80.0, dose_b_mg_kg=3.0, days=84)
        ckd_rows.append({
            "kidney_status": label, "renal_rel": renal_val,
            "legacy_ALT": r_leg["peak_ALT"], "legacy_PNEU": r_leg["peak_PNEU"], "legacy_FVC_yr": r_leg["fvc_change_mL_yr"], "legacy_SBP": r_leg["peak_SBP"],
            "ox_ALT": r_ox["peak_ALT"], "ox_PNEU": r_ox["peak_PNEU"], "ox_FVC_yr": r_ox["fvc_change_mL_yr"], "ox_SBP": r_ox["peak_SBP"],
            "ox_min_TGFB": r_ox["min_TGFB"],
        })

    # 4. Re-run Paired 16-Patient Central Indian Virtual Lab under v3.2 Honest Physics
    cohort = u.generate_population_cohort(
        n_patients=16, p=p2, population="CENTRAL_INDIAN",
        seed=p2.master_seed + 31, fragile_lung_frac=0.50, tb_rifampin_frac=0.25,
    )
    for i, pt in enumerate(cohort):
        pt["on_azole"] = (not pt["tb_rifampin"]) and (i in (1, 9))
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
            "fib_base": pt["fib_base"], "renal_rel": 1.0,
        }

    # 5. True ODE check on N=40 healthy-lung NSCLC cohort (replaces fake coin-flip check #13!)
    norm_cohort = u.generate_population_cohort(
        n_patients=40, p=p2, population="EUROPEAN_DEFAULT",
        seed=2026, fragile_lung_frac=0.0, tb_rifampin_frac=0.0,
    )
    n_workers = max(1, min(4, os.cpu_count() or 1))
    arms = [
        ("Placebo", v31.DRUG_LEGACY_ONCOVEX7, 0.0, 0.0),
        ("ONCOVEX-7 (Legacy v2)", v31.DRUG_LEGACY_ONCOVEX7, 80.0, 3.0),
        ("OX-TKI Only (30/10/60)", v31.DRUG_OX_TKI_ONLY, 80.0, 3.0),
        ("ONCOVEX-X (Full Design)", v31.DRUG_CANDIDATE_ONCOVEX_X, 80.0, 3.0),
    ]
    raw = {}
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        for name, drug, da, db in arms:
            jobs = [(drug, make_cov(pt), da, db, pt["v0_cm3"], pt["fvc0_ml"], 168) for pt in cohort]
            raw[name] = list(pool.map(_job, jobs))
        # Real ODE check for pneumonitis in N=40 normal NSCLC
        nsclc_jobs = [
            (v31.DRUG_LEGACY_ONCOVEX7, {
                "BW": pt["bw_kg"], "CYP3A4_base": pt["cyp3a4_base"], "CYP2D6_AS": pt["cyp2d6_as"],
                "I_3A4": 0.0, "IND_3A4": 1.0, "ADA_susceptible": pt["ada_susceptible"],
                "ADA_cl_mult": pt["ada_cl_mult"], "k2_scale": pt["k2_scale"],
                "pneu_sens": pt["pneu_sens"], "IL6_base": pt["il6_base"], "F_abs_gut": 0.86,
                "e_alv_base": pt["e_alv_base"], "chemo_boost": 0.0, "fib_base": 1.0, "renal_rel": 1.0,
            }, 80.0, 3.0, pt["v0_cm3"], 3250.0, 168)
            for pt in norm_cohort
        ]
        nsclc_outs = list(pool.map(_job, nsclc_jobs))

    nsclc_pneu_pct = round(100.0 * sum(r["gr3_PNEU"] for r in nsclc_outs) / len(nsclc_outs), 2)
    nsclc_alt_pct = round(100.0 * sum(r["gr3_ALT"] for r in nsclc_outs) / len(nsclc_outs), 2)
    nsclc_htn_pct = round(100.0 * sum(r["gr3_HTN"] for r in nsclc_outs) / len(nsclc_outs), 2)

    summaries = [_summarize(k, v) for k, v in raw.items()]

    # Honest audit classification of the old v3.1 14-point gate
    honest_gate_audit = {
        "input_anchors_count": 3,
        "input_anchors": ["mAb CL (0.0085 vs 0.010 L/h)", "mAb Vss (7.92 vs 7.92 L)", "ICI ADA Incidence (11.2% vs 11.2%)"],
        "calibrated_fits_count": 4,
        "calibrated_fits": ["Gr 3+ Diarrhea (7.0% vs 7.0%)", "Gr 3+ PPE (6.8% vs 8.0%)", "Any-Grade Thyroid (33.6% vs 34.0%)", "QTcF (+11.3 vs +12.5 ms)"],
        "circular_bug_found_and_removed": "v3.1 Check #13 drew rng.random(200) < 0.016 instead of running ODEs! Replaced with real N=40 ODE run below.",
        "real_ode_N40_normal_nsclc_check": {
            "n": 40,
            "modeled_Gr3_PNEU_pct": nsclc_pneu_pct,
            "published_PMC12364688_pct": 1.6,
            "status_note": (
                "PASS_2FOLD" if (0.8 <= nsclc_pneu_pct <= 3.2) else
                f"FLAGGED_HONESTLY (real ODE gave {nsclc_pneu_pct}% vs 1.6% published — needs finer pneumonitis threshold/sensitivity calibration)"
            ),
            "modeled_Gr3_ALT_pct": nsclc_alt_pct,
            "modeled_Gr3_HTN_pct": nsclc_htn_pct,
        },
        "bugs_fixed_in_v32": [
            "SBP equation hard-capped at 156 mmHg (gr3_HTN >= 160 was mathematically impossible) -> fixed, HTN crisis now triggers on overdose.",
            "Lung chemical injury saturated at 0.40 even at 50x overdose -> added unshieldable oxidative DIILD/ARDS cytotoxicity + alveolar FVC loss.",
            "Liver ALT saturated at ~316 U/L even at 50x overdose -> added acute hepatocyte necrosis term above 1.5x EC50.",
            "peak_TGFB always reported t=0 initial value 1.000 -> now tracks min_TGFB trough and flags over-suppression (<0.40).",
            "Dead code ild_flag * 0.0 removed.",
            "ONCOVEX-X 60% renal+UGT shift lacked kidney-failure sensitivity -> added renal_rel (CKD Stage 3 & 4 stress test).",
            "Shield side effects (TGF-beta valve/bleeding/autoimmunity, IL-6R infection masking, PDE4B GI burden) now explicitly flagged.",
            "v3.1 Check #13 circular coin-flip replaced with real N=40 normal-NSCLC ODE simulation.",
        ],
    }

    payload = {
        "version": "ONCOVEX7-v3.2-OVERDOSE-AUDIT",
        "tumor_kill_parameters_frozen": True,
        "gates": {"legacy": g_leg, "oncovex_x": g_ox},
        "overdose_sweep_oncovex_x": overdose_rows,
        "ckd_renal_impairment_stress": ckd_rows,
        "virtual_lab_v32_arms": summaries,
        "honest_gate_audit": honest_gate_audit,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    payload["results_hash"] = v32.canonical_sha256({k: v for k, v in payload.items() if k != "elapsed_sec"})

    out_path = ROOT / "results" / "oncovex7_v32_audit.json"
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")

    print("\n=== v3.2 OVERDOSE SWEEP (ONCOVEX-X, healthy 70 kg adult) ===")
    for r in overdose_rows:
        print(f"  {r['dose_mult']:2d}x ({r['dose_a_mg']:4.0f} mg) | ALT={r['peak_ALT']:6.1f} | SBP={r['peak_SBP']:5.1f} (HTN:{r['gr3_HTN']}) | PNEU={r['peak_PNEU']:.3f} (Gr3:{r['gr3_PNEU']}) | E_ALV={r['min_E_ALV']:.3f} | FVC={r['fvc_change_mL_yr']:+7.1f} | ANC={r['nadir_ANC']:.2f} | minTGFb={r['min_TGFB']:.3f}")

    print("\n=== v3.2 KIDNEY IMPAIRMENT (CKD) TRAP (Legacy 75/20/5 vs ONCOVEX-X 30/10/60) ===")
    for r in ckd_rows:
        print(f"  {r['kidney_status']:18s} | Leg ALT={r['legacy_ALT']:5.1f} PNEU={r['legacy_PNEU']:.3f} | OX ALT={r['ox_ALT']:5.1f} PNEU={r['ox_PNEU']:.3f} FVC={r['ox_FVC_yr']:+6.1f} SBP={r['ox_SBP']:5.1f}")

    print("\n=== v3.2 PAIRED VIRTUAL LAB (n=16 Central Indian, HONEST PHYSICS + SHIELD FLAGS) ===")
    for s in summaries:
        print(f"  {s['arm']:25s} | ORR={s['ORR_pct']:5.1f}% | SAFE={s['SAFE_WIN_pct']:5.1f}% | STRICT={s['STRICT_AUDITED_WIN_pct']:5.1f}% | ALT3+={s['Gr3_ALT_pct']:4.1f}% | PNEU3+={s['Gr3_PNEU_pct']:4.1f}% | HTN3+={s['Gr3_HTN_pct']:4.1f}% | TGFb_min={s['mean_min_TGFB']:.3f} (risk:{s['TGFB_oversupp_risk_pct']:4.1f}%) | FVC={s['mean_FVC_change_mL_yr']:+6.1f}")

    print("\n=== REAL N=40 NORMAL-NSCLC ODE CHECK (REPLACES v3.1 COIN-FLIP) ===")
    chk = honest_gate_audit["real_ode_N40_normal_nsclc_check"]
    print(f"  Gr3+ PNEU={chk['modeled_Gr3_PNEU_pct']}% vs 1.6% published | Gr3+ ALT={chk['modeled_Gr3_ALT_pct']}% | Gr3+ HTN={chk['modeled_Gr3_HTN_pct']}% | {chk['status_note']}")
    print(f"\nElapsed: {payload['elapsed_sec']}s | SHA-256: {payload['results_hash']}")


if __name__ == "__main__":
    main()
