#!/usr/bin/env python3
"""
ONCOVEX-9 Phase 2.1 (v9.3.0) Runner
===================================
Runs the matched 3-arm randomized Phase 2.1 trial (36 full 168-day 66-state
zero-leak ODE runs) and seals results/oncovex9_phase21_results.json.
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from oncovex9.phase21_trial import run_phase21_trial


def _sha256_canonical(obj: dict) -> str:
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


def main() -> None:
    t0 = time.time()
    print("=== ONCOVEX-9 v9.3.0 · PHASE 2.1 RANDOMIZED 3-ARM OPTIMIZATION TRIAL ===", flush=True)
    res = run_phase21_trial(n_per_arm=12, days=168, seed=21, max_workers=4)

    print(f"Winner: {res['selected_phase21_winner']} | Total runs: {res['total_virtual_patients']} | Max drift A: {res['max_molar_drift_A']}", flush=True)
    for ak, s in res["arm_summaries"].items():
        print(
            f"  {ak:<10} | ORR={s['orr_pct']:>5}% {s['orr_ci95_pct']} | "
            f"SafeWin={s['safe_win_pct']:>5}% {s['safe_win_ci95_pct']} | "
            f"ALT={s['mean_peak_ALT']:>5} | PNEU={s['mean_peak_PNEU']:.3f} | "
            f"TGFb={s['min_TGFB_worst']:.3f} | FVC={s['mean_FVC_mL_yr']:>6}",
            flush=True,
        )
    print(f"O'Brien-Fleming interim (50%): z={res['obrien_fleming_interim']['z_observed']} -> {res['obrien_fleming_interim']['action']}", flush=True)
    print(f"Phase 3 Power (15% dropout): 80%={res['phase3_power_projection']['n_per_arm_80pct_power']}/arm | 90%={res['phase3_power_projection']['n_per_arm_90pct_power']}/arm", flush=True)

    elapsed = round(time.time() - t0, 2)
    payload = {
        "model_version": "ONCOVEX-9-v9.3.0-Phase2.1",
        "status": "IN_SILICO_VIRTUAL_PHASE2_TRIAL_NOT_REAL_HUMAN_DATA",
        "tier_c_wet_lab_and_human_validation": "NOT_COMPLETED",
        "frozen_efficacy_parameters_unchanged": True,
        **res,
    }
    digest = _sha256_canonical(payload)
    out = dict(payload)
    out["results_hash"] = digest
    out["elapsed_sec"] = elapsed

    out_path = ROOT / "results" / "oncovex9_phase21_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nDONE in {elapsed}s | Sealed JSON: {out_path.relative_to(ROOT)} | SHA-256: {digest}", flush=True)


if __name__ == "__main__":
    main()
