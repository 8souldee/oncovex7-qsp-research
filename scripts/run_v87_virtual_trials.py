"""Run ONCOVEX-8 v8.7 Virtual Preclinical Laboratory & Virtual Clinical Trials suite."""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v33_system as v33
from oncovex8.reproducibility import canonical_sha256
from oncovex8.v87_virtual_trials import (
    run_virtual_clinical_trials,
    run_virtual_preclinical_lab,
)

OUT_PATH = ROOT / "results" / "oncovex8_v87_virtual_trials.json"


def main() -> None:
    t0 = time.perf_counter()
    drug = v33.DRUG_CANDIDATE_ONCOVEX_X2
    print("Running 5 synthetic preclinical laboratory assay emulators...")
    lab = run_virtual_preclinical_lab(drug=drug, seed=20261230)
    print("Running Phase I 3+3 (30 x 28d) + Phase II RCT (40 x 168d) across 4 cores + Phase III power...")
    trials = run_virtual_clinical_trials(n_ph2_per_arm=20, max_workers=4)

    payload = {
        "version": "8.7.0",
        "drug_candidate": drug.name,
        "engine": "ONCOVEX-8 v8.7 Virtual Preclinical Laboratory & Virtual Clinical Trial Suite",
        "elapsed_sec": round(time.perf_counter() - t0, 2),
        "disclaimer": (
            "SYNTHETIC VIRTUAL LAB & TRIALS ONLY: All laboratory assays, virtual patient cohorts, "
            "Phase I 3+3 outcomes, Phase II KM/log-rank results, and Phase III power projections "
            "are simulated in-silico for workflow verification and hypothesis generation — NOT real "
            "experimental or clinical patient data. Independent Tier C validation remains NOT_COMPLETED."
        ),
        "virtual_laboratory": lab,
        "virtual_clinical_trials": trials,
    }
    digest = canonical_sha256({k: v for k, v in payload.items() if k not in ("results_hash", "elapsed_sec")})
    payload["results_hash"] = digest
    OUT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    print(f"Saved: {OUT_PATH} ({payload['elapsed_sec']}s)")
    print(f"SHA-256: {digest}")
    print(f"Virtual Lab QC: {lab['n_qc_pass']}/{lab['n_assays']} PASS")
    p1 = trials["phase1_3plus3"]
    print(f"Phase I 3+3 MTD: {p1['declared_mtd_mg']} mg | cohorts: {[(c['dose_a_mg'], c['n_dlt'], c['n_evaluated'], c['decision']) for c in p1['cohorts']]}")
    p2 = trials["phase2_rct"]
    print(f"Phase II RCT: Combo ORR={p2['combo_arm']['ORR']['rate_pct']}% vs Ctrl={p2['control_tki_mono_arm']['ORR']['rate_pct']}% (Fisher p={p2['fisher_exact_orr_p']}, LogRank p={p2['km_pfs_proxy']['logrank_p']})")
    print(f"Phase III Power: 80%={trials['phase3_power']['n_per_arm_80pct_power']}/arm | 90%={trials['phase3_power']['n_per_arm_90pct_power']}/arm")
    print(f"Max Drug B drift across all {trials['n_total_ode_runs']} trial runs: {trials['max_drug_b_drift_all_trials']:.3e}")


if __name__ == "__main__":
    main()
