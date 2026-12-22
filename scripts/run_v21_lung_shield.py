#!/usr/bin/env python3
"""
ONCOVEX-7 v2.1: Honest Paired Strategy Experiment — Pushing "Safe Responder" Rate
==================================================================================
ALL tumor growth/kill biology parameters are FROZEN at v2.0.0 values (NO tuning!).
Instead of artificially making tumors easier to kill, we test REAL clinical strategies
on the EXACT SAME cohort of 16 diverse patients (including fragile/IPF-comorbid lungs):

  1. Combo RP2D (Unshielded baseline)
  2. Combo RP2D + Adaptive ALT Hold (hold >200 U/L, resume <=120 U/L)
  3. Combo RP2D + Tocilizumab-like IL-6R Shield (il6_blockade=0.80: lungs + CYP3A4)
  4. Combo RP2D + IL-6R Shield + Biomarker Selection (k2_scale >= median, clearly labeled subgroup)

Primary honest metric:
  Safe Responder (%) = Tumor RECIST PR (dD <= -30%) AND No Gr3+ ALT AND No Gr3+ Pneumonitis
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

import oncovex7_v2 as m  # noqa: E402


def _run_job(args: Tuple[Dict, float, float, float, bool, int]) -> Dict:
    cov, da, db, v0, adapt_hold, days = args
    p = m.ParamRegistryV2()
    return m.simulate_patient(
        p, cov=cov, dose_a_mg=da, dose_b_mg_kg=db, days=days,
        v0_cm3=v0, rtol=1e-4, atol=1e-7, adaptive_alt_hold=adapt_hold,
    )


def _summarize(name: str, outs: List[Dict]) -> Dict:
    n = len(outs)
    orr = 100.0 * sum(r["is_ORR"] for r in outs) / n
    g3_alt = 100.0 * sum(r["gr3_ALT"] for r in outs) / n
    g3_pneu = 100.0 * sum(r["gr3_PNEU"] for r in outs) / n
    safe_resp = 100.0 * sum(r["is_ORR"] and (not r["gr3_ALT"]) and (not r["gr3_PNEU"]) for r in outs) / n
    return {
        "strategy": name,
        "n": n,
        "ORR_pct": round(orr, 1),
        "Gr3_ALT_pct": round(g3_alt, 1),
        "Gr3_PNEU_pct": round(g3_pneu, 1),
        "SAFE_RESPONDER_pct": round(safe_resp, 1),
        "mean_end_diam_chg_pct": round(float(np.mean([r["end_d_change_pct"] for r in outs])), 2),
        "mean_peak_ALT_U_L": round(float(np.mean([r["peak_ALT"] for r in outs])), 1),
        "mean_peak_PNEU_idx": round(float(np.mean([r["peak_PNEU"] for r in outs])), 3),
        "mean_min_CYP3A4_rel": round(float(np.mean([r["min_CYP3A4_rel"] for r in outs])), 3),
    }


def main() -> None:
    t0 = time.time()
    p = m.ParamRegistryV2()
    base_cohort = m.generate_lhs_cohort(n_per_arm=16, p=p, seed=p.master_seed + 7)
    rng = np.random.default_rng(p.master_seed + 7)

    # Enrich with realistic lung-comorbidity mix (half fragile/ILD-like lung, half normal)
    for i, pt in enumerate(base_cohort):
        if i % 2 == 0:
            pt["lung_group"] = "Normal"
            pt["pneu_sens"] = 1.0
            pt["e_alv_base"] = 0.85
        else:
            pt["lung_group"] = "Fragile_ILD"
            pt["pneu_sens"] = float(rng.uniform(1.9, 2.5))
            pt["e_alv_base"] = 0.62

    def make_cov(pt: Dict, il6_block: float = 0.0) -> Dict:
        return {
            **m.default_covariates(p),
            "BW": pt["bw_kg"],
            "CYP3A4_base": pt["cyp3a4_base"],
            "CYP2D6_AS": pt["cyp2d6_as"],
            "k2_scale": pt["k2_scale"],
            "IL6_base": pt["il6_base"],
            "ADA_susceptible": pt["ada_susceptible"],
            "ADA_cl_mult": pt["ada_cl_mult"],
            "pneu_sens": pt["pneu_sens"],
            "e_alv_base": pt["e_alv_base"],
            "il6_blockade": il6_block,
        }

    strategies = [
        ("1_Unshielded_Combo_RP2D", 0.0, False),
        ("2_Combo_Adaptive_ALT_Hold", 0.0, True),
        ("3_Combo_IL6R_Lung_Shield", 0.80, False),
    ]

    n_workers = max(1, min(4, os.cpu_count() or 1))
    all_results = {}
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        for label, il6_blk, adapt in strategies:
            jobs = [(make_cov(pt, il6_blk), 80.0, 3.0, pt["v0_cm3"], adapt, 168) for pt in base_cohort]
            outs = list(pool.map(_run_job, jobs))
            all_results[label] = outs

    summaries = [_summarize(k, v) for k, v in all_results.items()]

    # Clearly labeled biomarker-selected subgroup (top 50% intrinsic sensitivity k2_scale)
    med_k2 = float(np.median([pt["k2_scale"] for pt in base_cohort]))
    bm_idx = [i for i, pt in enumerate(base_cohort) if pt["k2_scale"] >= med_k2]
    bm_outs = [all_results["3_Combo_IL6R_Lung_Shield"][i] for i in bm_idx]
    summaries.append(_summarize("4_IL6R_Shield_Biomarker_Top50pct_Subgroup", bm_outs))

    # Fragile ILD-lung subgroup comparison (Unshielded vs IL-6R Shield)
    ild_idx = [i for i, pt in enumerate(base_cohort) if pt["lung_group"] == "Fragile_ILD"]
    ild_unsh = _summarize("Fragile_ILD_Unshielded", [all_results["1_Unshielded_Combo_RP2D"][i] for i in ild_idx])
    ild_shld = _summarize("Fragile_ILD_IL6R_Shield", [all_results["3_Combo_IL6R_Lung_Shield"][i] for i in ild_idx])

    payload = {
        "experiment": "ONCOVEX-7 v2.1 Paired Lung-Shield & Safe-Responder Study",
        "model_version": p.model_version,
        "tumor_parameters_frozen": True,
        "master_seed": p.master_seed + 7,
        "days": 168,
        "n_paired_patients": len(base_cohort),
        "n_fragile_ILD_patients": len(ild_idx),
        "biomarker_k2_median_cutoff": round(med_k2, 3),
        "strategies": summaries,
        "fragile_ILD_subgroup": [ild_unsh, ild_shld],
        "elapsed_sec": round(time.time() - t0, 2),
    }
    payload["results_hash"] = m.canonical_sha256({k: v for k, v in payload.items() if k != "elapsed_sec"})

    out_path = ROOT / "results" / "oncovex7_v21_lung_shield.json"
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True)

    print(f"\n=== v2.1 HONEST PAIRED EXPERIMENT (TUMOR BIOLOGY FROZEN, {payload['elapsed_sec']}s) ===")
    for s in summaries:
        print(f"  {s['strategy']:42s} | n={s['n']:2d} | ORR={s['ORR_pct']:5.1f}% | Gr3_ALT={s['Gr3_ALT_pct']:4.1f}% | Gr3_PNEU={s['Gr3_PNEU_pct']:4.1f}% | SAFE_WIN={s['SAFE_RESPONDER_pct']:5.1f}% | CYP={s['mean_min_CYP3A4_rel']:.3f} | PNEU={s['mean_peak_PNEU_idx']:.2f}")
    print("\n--- Fragile / ILD Lung Subgroup ---")
    for s in (ild_unsh, ild_shld):
        print(f"  {s['strategy']:42s} | n={s['n']:2d} | ORR={s['ORR_pct']:5.1f}% | Gr3_ALT={s['Gr3_ALT_pct']:4.1f}% | Gr3_PNEU={s['Gr3_PNEU_pct']:4.1f}% | SAFE_WIN={s['SAFE_RESPONDER_pct']:5.1f}% | PNEU={s['mean_peak_PNEU_idx']:.2f}")
    print(f"\nSaved: {out_path}\nSHA-256: {payload['results_hash']}")


if __name__ == "__main__":
    main()
