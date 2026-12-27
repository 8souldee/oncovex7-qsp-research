#!/usr/bin/env python3
"""
ONCOVEX-9 v9.1.0 — Phase 0.5 Exploratory Microdose & Pre-IND Bridge Runner
==========================================================================
Emits SHA-256 sealed results/oncovex9_phase05_results.json.
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from oncovex9.phase05_bridge import run_phase05_suite


def _sha256_canonical(obj: dict) -> str:
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


def main() -> None:
    t0 = time.time()
    print("=== ONCOVEX-9 v9.1.0 · PHASE 0.5 EXPLORATORY MICRODOSE & PRE-IND BRIDGE ===", flush=True)
    res = run_phase05_suite(ROOT / "results" / "oncovex8_v87_virtual_trials.json", max_workers=4)

    g = res["phase05_to_phase1_gate"]
    p0 = res["phase0_microdose_0.1mg"]
    ab = res["assay_noise_translation_bridge"]
    print(f"[Phase 0] 0.1 mg microdose Azole AUCR: X2={p0['azole_microdose_aucr_x2']}x vs Legacy={p0['azole_microdose_aucr_legacy']}x", flush=True)
    print(f"[Phase 0.5] PK Linearity (0.1->80 mg): X2={res['phase05_dose_ramp_0.1_to_80mg']['pk_linearity_ratio_x2']}x vs Legacy={res['phase05_dose_ramp_0.1_to_80mg']['pk_linearity_ratio_legacy']}x", flush=True)
    print(f"[Assay Bridge] LAB-01/02 noise ratio: Ctrl={ab.get('ctrl_noisy_over_nominal_ratio')}x, Azole={ab.get('azole_noisy_over_nominal_ratio')}x (robust={ab.get('decision_robust_within_1.5x')})", flush=True)
    print(f"[Gate] {g['in_silico_decision']} ({g['passed']}/{g['total']}) | Max drift={res['max_molar_drift_A']}", flush=True)
    for c in g["checks"]:
        print(f"   [{'PASS' if c['pass'] else 'FAIL'}] {c['criterion']} -> {c['detail']}", flush=True)

    payload = {
        "model_version": "ONCOVEX-9-v9.1.0-Phase0.5",
        "status": "IN_SILICO_EXPLORATORY_SIMULATION_NOT_REAL_HUMAN_DATA",
        "tier_c_wet_lab_and_human_validation": "NOT_COMPLETED",
        "frozen_efficacy_parameters_unchanged": True,
        **res,
    }
    digest = _sha256_canonical(payload)
    out = dict(payload)
    out["results_hash"] = digest
    out["elapsed_sec"] = round(time.time() - t0, 2)

    out_path = ROOT / "results" / "oncovex9_phase05_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nDONE in {out['elapsed_sec']}s | Sealed JSON: {out_path.relative_to(ROOT)} | SHA-256: {digest}", flush=True)


if __name__ == "__main__":
    main()
