#!/usr/bin/env python3
"""
Cloud Live Discovery Worker (46-State SciPy BDF, v3.2 Honest Physics)
====================================================================
Runs on demand via GitHub Actions (workflow_dispatch) or locally to discover
new in-silico candidate profiles passing ALL honest v3.2 constraints:
  - Tumor kill constants STRICTLY FROZEN (no cheating!)
  - Fragile ILD + TB rifampin safe
  - Fragile ILD + Azole safe
  - CKD Stage 4 kidney-impairment stress checked
  - 2x accidental overdose lung breakthrough checked
  - min_TGFB >= 0.40 safety floor enforced!
"""

from __future__ import annotations

import argparse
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

import oncovex7_v31_dual_organ as v31  # noqa: E402
import oncovex7_v32_overdose_audit as v32  # noqa: E402


def _eval_candidate(args: Tuple[str, v31.DrugCandidateProfile, int]) -> Dict:
    cid, drug, days = args
    ild_tb = {
        "BW": 68.0, "CYP3A4_base": 1.0, "CYP2D6_AS": 1.0, "I_3A4": 0.0, "IND_3A4": 3.5,
        "ADA_susceptible": 0.0, "ADA_cl_mult": 0.0, "k2_scale": 1.0, "pneu_sens": 2.15,
        "IL6_base": 16.0, "F_abs_gut": 0.86, "e_alv_base": 0.62, "chemo_boost": 0.0,
        "fib_base": 1.15, "renal_rel": 1.0,
    }
    ild_az = dict(ild_tb, I_3A4=0.65, IND_3A4=1.0, CYP2D6_AS=0.5)
    ckd4 = dict(ild_tb, I_3A4=0.0, IND_3A4=1.0, pneu_sens=1.0, e_alv_base=0.85, fib_base=1.0, IL6_base=8.0, renal_rel=0.25)
    od2x = dict(ckd4, renal_rel=1.0, IL6_base=5.0)

    r_tb = v32.simulate_patient_v32(drug, ild_tb, dose_a_mg=80.0, dose_b_mg_kg=3.0, days=days, fvc0_ml=2650.0)
    r_az = v32.simulate_patient_v32(drug, ild_az, dose_a_mg=80.0, dose_b_mg_kg=3.0, days=days, fvc0_ml=2650.0)
    r_ck = v32.simulate_patient_v32(drug, ckd4, dose_a_mg=80.0, dose_b_mg_kg=3.0, days=days, fvc0_ml=3250.0)
    r_od = v32.simulate_patient_v32(drug, od2x, dose_a_mg=160.0, dose_b_mg_kg=6.0, days=min(days, 84), fvc0_ml=3250.0)

    mean_dd = (r_tb["end_d_change_pct"] + r_az["end_d_change_pct"] + r_ck["end_d_change_pct"]) / 3.0
    min_tgfb = min(r_tb["min_TGFB"], r_az["min_TGFB"], r_ck["min_TGFB"])
    ild_fvc = min(r_tb["fvc_change_mL_yr"], r_az["fvc_change_mL_yr"])
    pass_all = bool(r_tb["strict_audited_win"] and r_az["strict_audited_win"] and r_ck["strict_audited_win"] and r_od["peak_PNEU"] < 2.2)
    return {
        "id": cid,
        "fm_3A4": drug.fm_3A4, "fm_2D6": drug.fm_2D6, "fm_ren_ugt": drug.fm_ren_ugt,
        "EC50_ALT_nM": drug.EC50_ALT_nM,
        "il6_blockade": drug.il6_blockade, "tgfb_blockade": drug.tgfb_blockade, "pde4b_antifib": drug.pde4b_antifib,
        "mean_end_d_change_pct": round(mean_dd, 2),
        "ild_worst_FVC_mL_yr": round(ild_fvc, 1),
        "min_TGFB": round(min_tgfb, 3),
        "max_ALT_U_L": round(max(r_tb["peak_ALT"], r_az["peak_ALT"], r_ck["peak_ALT"]), 1),
        "max_PNEU": round(max(r_tb["peak_PNEU"], r_az["peak_PNEU"], r_ck["peak_PNEU"]), 3),
        "od2x_PNEU": r_od["peak_PNEU"],
        "pass_all_strict": pass_all,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-candidates", type=int, default=24)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--days", type=int, default=168)
    args = ap.parse_args()

    t0 = time.time()
    rng = np.random.default_rng(args.seed)
    jobs: List[Tuple[str, v31.DrugCandidateProfile, int]] = []
    for i in range(args.n_candidates):
        fm3 = round(float(rng.uniform(0.10, 0.55)), 2)
        fm2 = round(float(rng.uniform(0.05, min(0.25, 0.85 - fm3))), 2)
        fmr = round(1.0 - fm3 - fm2, 2)
        ec50 = round(float(rng.uniform(180.0, 300.0)), 0)
        il6 = round(float(rng.uniform(0.45, 0.85)), 2)
        tgfb = round(float(rng.uniform(0.10, 0.48)), 2)
        pde4 = round(float(rng.uniform(0.25, 0.65)), 2)
        prof = v31.DrugCandidateProfile(
            name=f"CLOUD-{i+1:03d}",
            description="Cloud-discovered in-silico hypothesis (tumor kill frozen)",
            fm_3A4=fm3, fm_2D6=fm2, fm_ren_ugt=fmr,
            E_gut_base=round(0.04 + 0.24 * max(0.0, fm3 - 0.05) / 0.75, 3),
            EC50_ALT_nM=ec50, il6_blockade=il6, tgfb_blockade=tgfb, pde4b_antifib=pde4,
        )
        jobs.append((prof.name, prof, args.days))

    n_workers = max(1, min(4, os.cpu_count() or 1))
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        results = list(pool.map(_eval_candidate, jobs))

    results.sort(key=lambda r: (not r["pass_all_strict"], r["mean_end_d_change_pct"], -r["ild_worst_FVC_mL_yr"]))
    n_pass = sum(1 for r in results if r["pass_all_strict"])
    payload = {
        "engine": "ONCOVEX-7 v3.2 Cloud 46-State BDF Discovery",
        "status": "IN_SILICO_HYPOTHESIS_NOT_A_REAL_DRUG",
        "seed": args.seed,
        "n_candidates": args.n_candidates,
        "passed_all_strict": n_pass,
        "tumor_kill_frozen": True,
        "top_candidates": results[:10],
        "elapsed_sec": round(time.time() - t0, 2),
    }
    payload["results_hash"] = v32.canonical_sha256({k: v for k, v in payload.items() if k != "elapsed_sec"})

    out = ROOT / "results" / "cloud_discovery_latest.json"
    out.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")
    print(f"Cloud Discovery complete: {n_pass}/{args.n_candidates} passed ALL strict v3.2 gates in {payload['elapsed_sec']}s")
    for r in results[:5]:
        print(f"  {r['id']} | {int(r['fm_3A4']*100)}/{int(r['fm_2D6']*100)}/{int(r['fm_ren_ugt']*100)} | dD={r['mean_end_d_change_pct']}% | FVC={r['ild_worst_FVC_mL_yr']} | minTGFb={r['min_TGFB']} | OD2x={r['od2x_PNEU']} | pass={r['pass_all_strict']}")


if __name__ == "__main__":
    main()
