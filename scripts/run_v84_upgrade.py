#!/usr/bin/env python3
"""
ONCOVEX-8 v8.4 Upgrade Runner
=============================
Executes powered 66-state 12-organ synthetic cohorts (N=40 Normal NSCLC + N=16
Comorbid ILD/CKD/TB) across 4 CPU cores with exact Wilson 95% binomial CIs,
re-audits HYP-005 (HTN), runs the PK/RO-coupled 3-shell spatial tumour, computes
1D profile-likelihood identifiability curves, and exports full 66-state 12-organ SBML.
"""

from __future__ import annotations

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v33_system as v33
from oncovex8.real_benchmark import wilson_ci_95
from oncovex8.reproducibility import canonical_sha256, get_git_commit
from oncovex8.v84_clinical_engine import (
    build_comorbid_realworld_cohort,
    build_normal_nsclc_cohort,
    compute_htn_recalibration_audit,
    compute_profile_likelihood,
    export_full_12organ_sbml,
    simulate_coupled_spatial_from_v83,
)
from oncovex8.whole_body_v83 import simulate_patient_v83


def _run_pt(item):
    rec, drug_key, auto_ckd = item
    fvc0 = 2650.0 if rec["is_ild"] else 3250.0
    res = simulate_patient_v83(
        v33.DRUG_REGISTRY[drug_key], rec["cov"], dose_a_mg=80.0, dose_b_mg_kg=3.0,
        days=168, fvc0_ml=fvc0, auto_ckd_dose=auto_ckd,
    )
    res["patient_id"] = rec["id"]
    res["sbp_baseline_used"] = rec["cov"]["sbp_baseline"]
    res["is_ild"] = rec["is_ild"]
    return res


def _summarize_cohort(rows):
    n = len(rows)
    return {
        "n": n,
        "ORR": wilson_ci_95(sum(r["is_ORR"] for r in rows), n),
        "Gr3_ALT": wilson_ci_95(sum(r["organs_12"]["liver"]["flag"] for r in rows), n),
        "Hys_Law": wilson_ci_95(sum(r["hys_law_dili_flag"] for r in rows), n),
        "Gr3_AKI": wilson_ci_95(sum(r["organs_12"]["kidneys"]["flag"] for r in rows), n),
        "Gr3_PNEU": wilson_ci_95(sum(r["organs_12"]["lungs"]["flag"] for r in rows), n),
        "Gr3_HTN": wilson_ci_95(sum(r["peak_SBP"] >= 160.0 for r in rows), n),
        "QTcF_20ms": wilson_ci_95(sum(r["organs_12"]["heart"]["peak_dQTcF"] >= 20.0 for r in rows), n),
        "Gr3_GI": wilson_ci_95(sum(r["organs_12"]["gastrointestinal"]["flag"] for r in rows), n),
        "Gr3_CNS": wilson_ci_95(sum(r["organs_12"]["cns"]["flag"] for r in rows), n),
        "Thyroid_overt": wilson_ci_95(sum(r["organs_12"]["thyroid"]["flag"] for r in rows), n),
        "Skin_PPE_Gr3": wilson_ci_95(sum(r["organs_12"]["skin"]["flag"] for r in rows), n),
        "Pancreas_Lip_Gr3": wilson_ci_95(sum(r["organs_12"]["pancreas"]["flag"] for r in rows), n),
        "Adrenal_Low": wilson_ci_95(sum(r["organs_12"]["adrenal"]["flag"] for r in rows), n),
        "Muscle_CK_Gr3": wilson_ci_95(sum(r["organs_12"]["skeletal_muscle"]["flag"] for r in rows), n),
        "max_drug_b_drift": float(f"{max(r['drug_b_drift'] for r in rows):.3e}"),
        "max_drug_a_drift": float(f"{max(r['drug_a_drift'] for r in rows):.3e}"),
        "median_dD_pct": round(float(np.median([r["end_d_change_pct"] for r in rows])), 2),
        "iqr_dD_pct": [
            round(float(np.percentile([r["end_d_change_pct"] for r in rows], 25)), 2),
            round(float(np.percentile([r["end_d_change_pct"] for r in rows], 75)), 2),
        ],
    }


def main() -> None:
    t0 = time.time()
    normal_pts = build_normal_nsclc_cohort(n=40, seed=20261226)
    comorb_pts = build_comorbid_realworld_cohort(n=16, seed=20261227)

    jobs = [(p, "oncovex_x2", True) for p in normal_pts] + [(p, "oncovex_x2", True) for p in comorb_pts]
    print(f"Dispatching {len(jobs)} full 168-day 66-state 12-organ BDF runs across 4 cores...", flush=True)
    with ProcessPoolExecutor(max_workers=4) as ex:
        all_out = list(ex.map(_run_pt, jobs))
    norm_res = all_out[:40]
    comorb_res = all_out[40:]
    print(f"Completed {len(jobs)} runs in {time.time() - t0:.1f}s.", flush=True)

    print("Running HYP-005 HTN recalibration audit...", flush=True)
    htn_audit = compute_htn_recalibration_audit(norm_res, observed_htn_pct=13.0)

    print("Running PK/RO-coupled 3-shell spatial tumour...", flush=True)
    coupled_spatial = simulate_coupled_spatial_from_v83()

    print("Computing 1D profile likelihood curves...", flush=True)
    prof_lik = compute_profile_likelihood()

    print("Exporting full 66-state 12-organ SBML L3V2 XML...", flush=True)
    sbml12 = export_full_12organ_sbml(ROOT / "exports" / "oncovex8_v83_12organ.xml")

    payload = {
        "schema_version": "8.4.0",
        "git_commit": get_git_commit(),
        "elapsed_sec": round(time.time() - t0, 2),
        "normal_nsclc_n40": _summarize_cohort(norm_res),
        "comorbid_realworld_n16": _summarize_cohort(comorb_res),
        "htn_hyp005_audit": htn_audit,
        "coupled_spatial_tumour": coupled_spatial,
        "profile_likelihood": prof_lik,
        "sbml_12organ_export": sbml12,
        "disclaimer": (
            "Powered synthetic virtual-human cohorts (NOT real patient data). "
            "All ONCOVEX-X2 parameters remain IN_SILICO_HYPOTHESIS placeholders; "
            "Wilson 95% CIs capture Monte Carlo sampling uncertainty only, not structural/parameter error."
        ),
    }
    payload["results_hash"] = canonical_sha256(
        {k: v for k, v in payload.items() if k not in ("results_hash", "elapsed_sec")}
    )

    out_path = ROOT / "results" / "oncovex8_v84_clinical.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Saved: {out_path}")
    print(f"SHA-256: {payload['results_hash']}")
    print(f"N=40 Normal: ORR={payload['normal_nsclc_n40']['ORR']['rate_pct']}% | HTN={payload['normal_nsclc_n40']['Gr3_HTN']['rate_pct']}% {payload['normal_nsclc_n40']['Gr3_HTN']['ci95_low_pct']}-{payload['normal_nsclc_n40']['Gr3_HTN']['ci95_high_pct']}% | ALT={payload['normal_nsclc_n40']['Gr3_ALT']['rate_pct']}% | maxDriftB={payload['normal_nsclc_n40']['max_drug_b_drift']}")
    print(f"N=16 Comorb: ORR={payload['comorbid_realworld_n16']['ORR']['rate_pct']}% | ALT={payload['comorbid_realworld_n16']['Gr3_ALT']['rate_pct']}% | PNEU={payload['comorbid_realworld_n16']['Gr3_PNEU']['rate_pct']}% | maxDriftB={payload['comorbid_realworld_n16']['max_drug_b_drift']}")
    print(f"Coupled spatial: well-mixed dD={coupled_spatial['well_mixed_end_dD_pct']}% vs 3-shell={coupled_spatial['spatial_3shell_end_dD_pct']}%")
    print("Profile likelihood:", {k: v["identifiability"] for k, v in prof_lik["profiles"].items()})


if __name__ == "__main__":
    main()
