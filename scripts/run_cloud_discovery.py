#!/usr/bin/env python3
"""
Continuous Cloud Discovery Worker (46-State SciPy BDF, v3.2 Honest Physics)
===========================================================================
Runs automatically every day via GitHub Actions cron (or on demand) to evolve
NEW in-silico candidate profiles passing ALL honest v3.2 constraints:
  - Tumor kill constants STRICTLY FROZEN (zero cheating!)
  - Fresh timestamp-based seed EVERY run (unless --seed > 0)
  - 50% fresh random exploration + 50% mutations of Cloud Hall of Fame
  - Merges unique winners into persistent docs/cloud_discoveries.json
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v31_dual_organ as v31  # noqa: E402
import oncovex7_v32_overdose_audit as v32  # noqa: E402

HOF_PATH = ROOT / "docs" / "cloud_discoveries.json"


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


def _rank_key(r: Dict) -> Tuple:
    return (not r["pass_all_strict"], r["mean_end_d_change_pct"], -r["ild_worst_FVC_mL_yr"])


def _sig(r: Dict) -> str:
    return f"{r['fm_3A4']}|{r['fm_2D6']}|{r['EC50_ALT_nM']}|{r['il6_blockade']}|{r['tgfb_blockade']}|{r['pde4b_antifib']}"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-candidates", type=int, default=20)
    ap.add_argument("--seed", type=int, default=0, help="0 = fresh UTC timestamp seed every run")
    ap.add_argument("--days", type=int, default=168)
    args = ap.parse_args()

    t0 = time.time()
    now = datetime.now(timezone.utc)
    seed = args.seed if args.seed > 0 else int(now.timestamp() * 1000) % 2_000_000_000
    rng = np.random.default_rng(seed)

    # Load previous persistent Cloud Hall of Fame
    prev_hof: List[Dict] = []
    prev_runs, prev_total = 0, 0
    if HOF_PATH.exists():
        try:
            old = json.loads(HOF_PATH.read_text(encoding="utf-8"))
            prev_hof = list(old.get("top_candidates", []))
            prev_runs = int(old.get("total_runs", 0))
            prev_total = int(old.get("total_candidates_tested", 0))
        except Exception:
            pass
    run_num = prev_runs + 1
    elites = [c for c in prev_hof if c.get("pass_all_strict")][:5]

    jobs: List[Tuple[str, v31.DrugCandidateProfile, int]] = []
    for i in range(args.n_candidates):
        if elites and i >= args.n_candidates // 2:
            p = elites[int(rng.integers(0, len(elites)))]
            fm3 = round(float(np.clip(p["fm_3A4"] + rng.uniform(-0.08, 0.08), 0.08, 0.60)), 2)
            fm2 = round(float(np.clip(p["fm_2D6"] + rng.uniform(-0.06, 0.06), 0.05, min(0.28, 0.85 - fm3))), 2)
            ec50 = round(float(np.clip(p["EC50_ALT_nM"] + rng.uniform(-25, 25), 165, 320)), 0)
            il6 = round(float(np.clip(p["il6_blockade"] + rng.uniform(-0.10, 0.10), 0.35, 0.85)), 2)
            tgfb = round(float(np.clip(p["tgfb_blockade"] + rng.uniform(-0.08, 0.08), 0.05, 0.50)), 2)
            pde4 = round(float(np.clip(p["pde4b_antifib"] + rng.uniform(-0.10, 0.10), 0.15, 0.68)), 2)
            tag = "E"
        else:
            fm3 = round(float(rng.uniform(0.08, 0.58)), 2)
            fm2 = round(float(rng.uniform(0.05, min(0.26, 0.85 - fm3))), 2)
            ec50 = round(float(rng.uniform(170.0, 310.0)), 0)
            il6 = round(float(rng.uniform(0.40, 0.85)), 2)
            tgfb = round(float(rng.uniform(0.05, 0.48)), 2)
            pde4 = round(float(rng.uniform(0.20, 0.66)), 2)
            tag = "R"
        fmr = round(max(0.05, 1.0 - fm3 - fm2), 2)
        prof = v31.DrugCandidateProfile(
            name=f"C{run_num}-{tag}{i+1:02d}",
            description="Cloud-evolved in-silico hypothesis (tumor kill frozen)",
            fm_3A4=fm3, fm_2D6=fm2, fm_ren_ugt=fmr,
            E_gut_base=round(0.04 + 0.24 * max(0.0, fm3 - 0.05) / 0.75, 3),
            EC50_ALT_nM=ec50, il6_blockade=il6, tgfb_blockade=tgfb, pde4b_antifib=pde4,
        )
        jobs.append((prof.name, prof, args.days))

    n_workers = max(1, min(4, os.cpu_count() or 1))
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        batch = list(pool.map(_eval_candidate, jobs))

    # Merge unique winners into persistent Hall of Fame
    seen = set()
    merged: List[Dict] = []
    for c in prev_hof + batch:
        k = _sig(c)
        if k not in seen:
            seen.add(k)
            merged.append(c)
    merged.sort(key=_rank_key)
    top_12 = merged[:12]
    n_pass_batch = sum(1 for r in batch if r["pass_all_strict"])

    payload = {
        "engine": "ONCOVEX-7 v3.2 Continuous Cloud 46-State BDF Discovery",
        "status": "IN_SILICO_HYPOTHESIS_NOT_A_REAL_DRUG",
        "tumor_kill_frozen": True,
        "total_runs": run_num,
        "total_candidates_tested": prev_total + args.n_candidates,
        "last_run_utc": now.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "last_seed": seed,
        "last_batch_size": args.n_candidates,
        "last_batch_passed_strict": n_pass_batch,
        "top_candidates": top_12,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    payload["results_hash"] = v32.canonical_sha256({k: v for k, v in payload.items() if k != "elapsed_sec"})

    HOF_PATH.parent.mkdir(parents=True, exist_ok=True)
    HOF_PATH.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")
    (ROOT / "results" / "cloud_discovery_latest.json").write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")
    print(f"Cloud Run #{run_num} (seed={seed}): {n_pass_batch}/{args.n_candidates} passed ALL strict v3.2 gates in {payload['elapsed_sec']}s | Cumulative={payload['total_candidates_tested']}")
    for r in top_12[:5]:
        print(f"  {r['id']} | {int(r['fm_3A4']*100)}/{int(r['fm_2D6']*100)}/{int(r['fm_ren_ugt']*100)} | dD={r['mean_end_d_change_pct']}% | FVC={r['ild_worst_FVC_mL_yr']} | minTGFb={r['min_TGFB']} | OD2x={r['od2x_PNEU']} | pass={r['pass_all_strict']}")


if __name__ == "__main__":
    main()
