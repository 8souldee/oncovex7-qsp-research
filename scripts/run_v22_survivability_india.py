#!/usr/bin/env python3
"""
ONCOVEX-7 v2.2 Discovery Runner: Survivability, Whole-Body Safety, Indian PGx & TB/Rifampin
===========================================================================================
Runs paired 168-day multi-dose BDF ODE trajectories (ALL tumor biology frozen!) on a
real-world inspired Central/South Indian cohort (n=16; 40% fragile/ILD lung, 25% concurrent
TB rifampin induction) across 5 clinical protocols to find the Pareto-optimal strategy for:
  - 24-month OS & PFS Survivability
  - Whole-Body Safe Win (ORR + no Gr3+ ALT/PNEU/ANC/HTN/QTcF)
  - Organ protection under concurrent TB rifampin induction

Also compares European vs. South Indian vs. Central Indian CYP2D6 phenotype distributions
under standard unadjusted dosing.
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
import oncovex7_v22_upgrades as u  # noqa: E402


def _job(args: Tuple[Dict, float, float, bool, float, bool, int]) -> Dict:
    cov, da, db, interm, v0, adapt, days = args
    p = m.ParamRegistryV2()
    res = m.simulate_patient(
        p, cov=cov, dose_a_mg=da, dose_b_mg_kg=db, days=days,
        intermittent_a=interm, v0_cm3=v0, rtol=1e-4, atol=1e-7,
        adaptive_alt_hold=adapt,
    )
    wb = u.compute_whole_body_safety(res, da, db)
    surv = u.compute_survivability_profile(res, wb)
    return {"sim": res, "wb": wb, "surv": surv}


def _cov(p: m.ParamRegistryV2, pt: Dict, il6_blk: float = 0.0, respect_rifampin: bool = True) -> Dict:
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
        "IND_3A4": 3.5 if (respect_rifampin and pt["tb_rifampin"]) else 1.0,
        "il6_blockade": il6_blk,
    }


def _agg(name: str, items: List[Dict]) -> Dict:
    n = len(items)
    return {
        "protocol": name,
        "n": n,
        "ORR_pct": round(100.0 * sum(x["sim"]["is_ORR"] for x in items) / n, 1),
        "WB_SAFE_WIN_pct": round(100.0 * sum(x["wb"]["whole_body_safe_win"] for x in items) / n, 1),
        "Gr3_ALT_pct": round(100.0 * sum(x["sim"]["gr3_ALT"] for x in items) / n, 1),
        "Gr3_PNEU_pct": round(100.0 * sum(x["sim"]["gr3_PNEU"] for x in items) / n, 1),
        "mean_Gr3_diarrhea_pct": round(float(np.mean([x["wb"]["p_gr3_diarrhea_pct"] for x in items])), 1),
        "mean_Gr3_PPE_pct": round(float(np.mean([x["wb"]["p_gr3_PPE_pct"] if "p_gr3_PPE_pct" in x["wb"] else x["wb"]["p_gr3_ppe_pct"] for x in items])), 1),
        "mean_QTcF_delta_ms": round(float(np.mean([x["wb"]["delta_qtcf_ms"] for x in items])), 1),
        "mean_thyroid_any_pct": round(float(np.mean([x["wb"]["p_thyroid_any_pct"] for x in items])), 1),
        "mean_PFS_12mo_pct": round(float(np.mean([x["surv"]["PFS_12mo_pct"] for x in items])), 1),
        "mean_PFS_24mo_pct": round(float(np.mean([x["surv"]["PFS_24mo_pct"] for x in items])), 1),
        "mean_OS_12mo_pct": round(float(np.mean([x["surv"]["OS_12mo_pct"] for x in items])), 1),
        "mean_OS_24mo_pct": round(float(np.mean([x["surv"]["OS_24mo_pct"] for x in items])), 1),
        "mean_expected_mPFS_mo": round(float(np.mean([x["surv"]["expected_mPFS_mo"] for x in items])), 2),
        "mean_expected_mOS_mo": round(float(np.mean([x["surv"]["expected_mOS_mo"] for x in items])), 2),
        "mean_end_diam_chg_pct": round(float(np.mean([x["sim"]["end_d_change_pct"] for x in items])), 2),
        "mean_min_CYP3A4_rel": round(float(np.mean([x["sim"]["min_CYP3A4_rel"] for x in items])), 3),
        "mean_peak_PNEU": round(float(np.mean([x["sim"]["peak_PNEU"] for x in items])), 3),
        "mean_wb_tox_score": round(float(np.mean([x["wb"]["whole_body_tox_score"] for x in items])), 3),
    }


def main() -> None:
    t0 = time.time()
    p = m.ParamRegistryV2()
    n_workers = max(1, min(4, os.cpu_count() or 1))

    # Central Indian cohort (published Frontiers Pharmacol 2025: 46.2% non-NM, UM 5.3%)
    cohort = u.generate_population_cohort(
        n_patients=16, p=p, population="CENTRAL_INDIAN",
        seed=p.master_seed + 22, fragile_lung_frac=0.40, tb_rifampin_frac=0.25,
    )
    # Guarantee explicit coverage note
    n_tb = sum(1 for pt in cohort if pt["tb_rifampin"])
    n_ild = sum(1 for pt in cohort if pt["lung_group"] == "Fragile_ILD")

    protocols = [
        ("P1_Standard_RP2D_80mg", lambda pt: (80.0, 3.0, False, 0.0, False, True)),
        ("P2_Intermittent_2w1w_80mg", lambda pt: (80.0, 3.0, True, 0.0, False, True)),
        ("P3_IL6R_Shield_80mg", lambda pt: (80.0, 3.0, False, 0.80, False, True)),
        ("P4_IL6R_Shield_60mg_LowerTKI", lambda pt: (60.0, 3.0, False, 0.80, False, True)),
        ("P5_TB_Swapped_NoRifampin_Shield_80mg", lambda pt: (80.0, 3.0, False, 0.80, False, False)),
    ]

    results = {}
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        for pname, spec_fn in protocols:
            jobs = []
            for pt in cohort:
                da, db, interm, blk, adapt, resp_rif = spec_fn(pt)
                jobs.append((_cov(p, pt, il6_blk=blk, respect_rifampin=resp_rif), da, db, interm, pt["v0_cm3"], adapt, 168))
            results[pname] = list(pool.map(_job, jobs))

    summaries = [_agg(k, v) for k, v in results.items()]

    # TB rifampin subgroup comparison (P1 vs P5 switching off rifampin / non-inducing TB regimen)
    tb_idx = [i for i, pt in enumerate(cohort) if pt["tb_rifampin"]]
    tb_compare = []
    if tb_idx:
        tb_compare = [
            _agg("TB_Rifampin_P1_Unshielded", [results["P1_Standard_RP2D_80mg"][i] for i in tb_idx]),
            _agg("TB_NonInducer_P5_Shield", [results["P5_TB_Swapped_NoRifampin_Shield_80mg"][i] for i in tb_idx]),
        ]

    # Identify Pareto-front protocols on (OS_24mo_pct, WB_SAFE_WIN_pct)
    pareto = []
    for s in summaries:
        dominated = any(
            (o["mean_OS_24mo_pct"] >= s["mean_OS_24mo_pct"] and o["WB_SAFE_WIN_pct"] >= s["WB_SAFE_WIN_pct"])
            and (o["mean_OS_24mo_pct"] > s["mean_OS_24mo_pct"] or o["WB_SAFE_WIN_pct"] > s["WB_SAFE_WIN_pct"])
            for o in summaries if o["protocol"] != s["protocol"]
        )
        if not dominated:
            pareto.append(s["protocol"])

    # Population CYP2D6 distribution table (N=1000 synthetic draws per ancestry)
    pop_summary = {}
    for pop_name, meta in u.POPULATION_CYP2D6.items():
        c = u.generate_population_cohort(1000, p, population=pop_name, seed=42)
        pop_summary[pop_name] = {
            "source": meta["source"],
            "counts_per_1000": {ph: sum(1 for x in c if x["cyp2d6_pheno"] == ph) for ph in ("PM", "IM", "NM", "UM")},
        }

    payload = {
        "experiment": "ONCOVEX-7 v2.2 Survivability, Whole-Body Safety, Indian PGx & TB-Rifampin Study",
        "model_version": p.model_version,
        "upgrade_version": "v2.2.0",
        "tumor_parameters_frozen": True,
        "cohort_population": "CENTRAL_INDIAN",
        "n_paired_patients": len(cohort),
        "n_fragile_ILD": n_ild,
        "n_tb_rifampin": n_tb,
        "protocols": summaries,
        "pareto_optimal_protocols": pareto,
        "tb_subgroup_comparison": tb_compare,
        "population_cyp2d6_comparison": pop_summary,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    payload["results_hash"] = m.canonical_sha256({k: v for k, v in payload.items() if k != "elapsed_sec"})

    out_path = ROOT / "results" / "oncovex7_v22_survivability_india.json"
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True)

    print(f"\n=== v2.2 SURVIVABILITY + WHOLE-BODY + INDIA PGx / TB ({payload['elapsed_sec']}s) ===")
    print(f"Cohort: CENTRAL_INDIAN n={len(cohort)} | Fragile ILD={n_ild} | TB Rifampin={n_tb}")
    for s in summaries:
        tag = " *PARETO*" if s["protocol"] in pareto else ""
        print(
            f"  {s['protocol']:36s} | ORR={s['ORR_pct']:4.1f}% | WB_WIN={s['WB_SAFE_WIN_pct']:4.1f}% | "
            f"OS24={s['mean_OS_24mo_pct']:4.1f}% | mPFS={s['mean_expected_mPFS_mo']:4.1f}m | mOS={s['mean_expected_mOS_mo']:4.1f}m | "
            f"QTcF=+{s['mean_QTcF_delta_ms']:.1f}ms | PNEU3+={s['Gr3_PNEU_pct']:4.1f}%{tag}"
        )
    if tb_compare:
        print("\n--- TB Co-Medication Subgroup ---")
        for s in tb_compare:
            print(f"  {s['protocol']:30s} | ORR={s['ORR_pct']:4.1f}% | WB_WIN={s['WB_SAFE_WIN_pct']:4.1f}% | OS24={s['mean_OS_24mo_pct']:4.1f}% | dD={s['mean_end_diam_chg_pct']:+5.1f}%")
    print(f"\nSaved: {out_path}\nSHA-256: {payload['results_hash']}")


if __name__ == "__main__":
    main()
