#!/usr/bin/env python3
"""
ONCOVEX-9 v9.4.0 — All 3 Moves Upgrade Runner
=============================================
Executes:
  1. Direct 66-state ODE Crucible of Cloud #1 C5-E16 vs Legacy/X2/U11 (+ 2x OD)
  2. Phase 3.0 Powered Virtual Trial (N=166/arm x 4 arms = 664 humans)
  3. Honest T4 FDA Cabozantinib fm_3A4 / Biliary-Escape Calibration + LOSO CV

Emits SHA-256 sealed results/oncovex9_phase30_results.json.
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from oncovex9.phase30_upgrade import (
    run_c5_e16_66state_crucible,
    run_phase30_powered_trial,
    run_t4_fda_calibration,
)


def _sha256_canonical(obj: dict) -> str:
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


def main() -> None:
    t0 = time.time()
    print("=== ONCOVEX-9 v9.4.0 · C5-E16 CRUCIBLE + PHASE 3.0 (N=664) + T4 CALIBRATION ===", flush=True)

    print("[1/3] Move 2: Phase 3.0 Powered Multi-Fidelity Trial (N=166/arm x 4 = 664)...", flush=True)
    p30 = run_phase30_powered_trial(n_per_arm=166, seed=30)
    print(f"      -> Winner: {p30['selected_phase30_winner']}", flush=True)
    for ak, s in p30["arm_summaries"].items():
        print(f"         {ak:<12} | Win={s['safe_win_pct']:>5}% {s['safe_win_ci95_pct']} | ORR={s['orr_pct']:>5}% | ALT={s['mean_peak_ALT']:>5} | PNEU={s['mean_peak_PNEU']:.3f} | TGFb={s['min_TGFB_worst']:.3f} (viol {s['tgfb_violation_pct']}%) | mPFS={s['median_pfs_wk_est']}w", flush=True)

    print("[2/3] Move 3: T4 FDA Cabozantinib fm_3A4 / Biliary-Escape Calibration + LOSO...", flush=True)
    t4c = run_t4_fda_calibration(max_workers=4)
    cal = t4c["calibrated_cabo_ref"]
    leg = t4c["historical_legacy_75_20_5"]
    print(f"      -> Legacy 75/20/5: {leg['passed_2fold']}/4 (GMFE={leg['gmfe']}) -> Calibrated fm_3A4={cal['effective_fm_3A4']}: {cal['passed_2fold']}/4 (GMFE={cal['gmfe']}, LOSO {t4c['loso_honest_cv']['passed_2fold']}/{t4c['loso_honest_cv']['total_holdouts']})", flush=True)

    print("[3/3] Move 1: Direct 66-state ODE Crucible of Cloud #1 C5-E16 (27 sims)...", flush=True)
    c5 = run_c5_e16_66state_crucible(max_workers=4)
    print(f"      -> C5-E16 Verdict: {c5['c5_e16_verdict']} | Max drift A={c5['max_molar_drift_A']}", flush=True)
    for dk, s in c5["summary"].items():
        print(f"         {dk:<7} | Safe={s['safe_count']}/6 | ORR={s['orr_count']}/6 | ALT={s['mean_peak_ALT']:>5} | PNEU={s['mean_peak_PNEU']:.3f} | TGFb={s['min_TGFB_worst']:.3f} | FVC={s['mean_FVC_mL_yr']:>6} | OD2xALT={s['od2x_ALT']}", flush=True)

    elapsed = round(time.time() - t0, 2)
    payload = {
        "model_version": "ONCOVEX-9-v9.4.0-Phase3.0-Upgrade",
        "status": "IN_SILICO_RESEARCH_UPGRADE_NOT_CLINICAL_PROOF",
        "tier_c_wet_lab_and_human_validation": "NOT_COMPLETED",
        "frozen_efficacy_parameters_unchanged": True,
        "move1_c5_e16_66state_crucible": c5,
        "move2_phase30_powered_trial": p30,
        "move3_t4_fda_calibration": t4c,
    }
    digest = _sha256_canonical(payload)
    out = dict(payload)
    out["results_hash"] = digest
    out["elapsed_sec"] = elapsed

    out_path = ROOT / "results" / "oncovex9_phase30_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nDONE in {elapsed}s | Sealed JSON: {out_path.relative_to(ROOT)} | SHA-256: {digest}", flush=True)


if __name__ == "__main__":
    main()
