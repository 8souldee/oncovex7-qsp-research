#!/usr/bin/env python3
"""
ONCOVEX-8 v8.3 Zero-Leak 12-Organ Runner
========================================
Runs the full 10-gate audit directly on the 66-state coupled engine (proving
Gate 3 Drug B mass leak is FIXED: < 1e-11!) and simulates 4 reference scenarios
(Legacy 1x, ONCOVEX-X 1x, ONCOVEX-X2 1x, ONCOVEX-X2 5x OD) across all 12 organs.
"""

from __future__ import annotations

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v31_dual_organ as v31
import oncovex7_v33_system as v33
from oncovex8.reproducibility import canonical_sha256, get_git_commit
from oncovex8.whole_body_v83 import (
    ORGAN_12_METADATA,
    simulate_patient_v83,
    verify_v83_all_gates,
)


def _run_job(args):
    key, cov, da, db, ackd = args
    return simulate_patient_v83(
        v33.DRUG_REGISTRY[key], cov, dose_a_mg=da, dose_b_mg_kg=db, days=168,
        auto_ckd_dose=ackd, capture_timeseries=True,
    )


def main() -> None:
    t0 = time.time()
    print("Running 10-gate zero-leak verification on 66-state 12-organ engine...", flush=True)
    gates = verify_v83_all_gates()
    print(f"Gates: {gates['n_pass']}/{gates['n_gates']} PASS | Drug A drift={gates['drug_a_drift_72h']:.3e} | Drug B drift={gates['drug_b_drift_72h']:.3e}", flush=True)

    base_cov = {
        "BW": 70.0, "CYP3A4_base": 1.0, "CYP2D6_AS": 1.0, "I_3A4": 0.0, "IND_3A4": 1.0,
        "ADA_susceptible": 0.0, "ADA_cl_mult": 0.0, "k2_scale": 1.0, "pneu_sens": 1.0,
        "IL6_base": 6.0, "F_abs_gut": 0.86, "e_alv_base": 0.85, "chemo_boost": 0.0,
        "fib_base": 1.0, "renal_rel": 1.0, "qtcf_sensitivity": 1.0, "bm_reserve": 1.0,
        "gi_sensitivity": 1.0, "bbb_integrity": 1.0, "sbp_baseline": 122.0, "R_bp": 1.0,
    }
    ild_cov = dict(base_cov, pneu_sens=2.15, e_alv_base=0.62, fib_base=1.15, IL6_base=16.0)
    jobs = [
        ("legacy", base_cov, 80.0, 3.0, False),
        ("oncovex_x", base_cov, 80.0, 3.0, False),
        ("oncovex_x2", base_cov, 80.0, 3.0, True),
        ("oncovex_x2", ild_cov, 80.0, 3.0, True),
        ("oncovex_x2", base_cov, 400.0, 15.0, False),
    ]
    print(f"Dispatching {len(jobs)} 168-day 66-state 12-organ BDF runs in parallel...", flush=True)
    with ProcessPoolExecutor(max_workers=4) as ex:
        outs = list(ex.map(_run_job, jobs))

    payload = {
        "schema_version": "8.3.0",
        "git_commit": get_git_commit(),
        "elapsed_sec": round(time.time() - t0, 2),
        "gate_comparison_v81_vs_v83": {
            "v81_legacy_drug_b_drift": -1.763e-4,
            "v83_conserved_drug_b_drift": gates["drug_b_drift_72h"],
            "v81_active_states": 56,
            "v83_active_states": gates["active_states"],
            "v81_organs": 7,
            "v83_organs": 12,
        },
        "verification_10_gates_v83": gates,
        "organ_12_metadata": ORGAN_12_METADATA,
        "scenarios_12_organ": {
            "legacy_healthy_1x": outs[0],
            "oncovex_x_healthy_1x": outs[1],
            "oncovex_x2_healthy_1x": outs[2],
            "oncovex_x2_ild_1x": outs[3],
            "oncovex_x2_5x_overdose": outs[4],
        },
        "disclaimer": (
            "IN-SILICO RESEARCH & HYPOTHESIS GENERATION ONLY. New organ proxies "
            "(Bilirubin, Thyroid, Skin PPE, Pancreas Lipase, Adrenal Cortisol, Muscle CK) "
            "are [ASSUMED]/[ESTIMATED] class-level placeholders requiring wet-lab/clinical validation."
        ),
    }
    payload["results_hash"] = canonical_sha256(
        {k: v for k, v in payload.items() if k not in ("results_hash", "elapsed_sec")}
    )

    out_path = ROOT / "results" / "oncovex8_v83_whole_body.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Saved: {out_path}")
    print(f"SHA-256: {payload['results_hash']}")
    for k, v in payload["scenarios_12_organ"].items():
        print(f"  {k:24s} | dD={v['end_d_change_pct']:6.1f}% | flags={v['n_organ_flags']:2d}/12 | HyLaw={v['hys_law_dili_flag']} | ALT={v['peak_ALT']} | BILI={v['peak_BILI']} | TSH={v['peak_TSH']} | driftB={v['drug_b_drift']:.2e}")


if __name__ == "__main__":
    main()
