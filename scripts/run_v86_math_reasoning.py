"""Run ONCOVEX-8 v8.6 Mathematical Reasoning, Causal Physics & Real-World Validation suite."""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v33_system as v33
from oncovex8.reproducibility import canonical_sha256
from oncovex8.v86_math_reasoning import (
    compute_experiment_eig_ranking,
    run_hierarchical_tritrial_showdown,
    run_pearl_causal_interventions,
    run_theorem_suite,
)

OUT_PATH = ROOT / "results" / "oncovex8_v86_math_reasoning.json"


def main() -> None:
    t0 = time.perf_counter()
    drug = v33.DRUG_CANDIDATE_ONCOVEX_X2
    print("Running 5 first-principles mathematical theorems + FDA DDI AUCR inside 66-state ODE...")
    theorems = run_theorem_suite(drug)
    print("Running 7 Pearl do() counterfactual causal interventions (168d each)...")
    causal = run_pearl_causal_interventions(drug)
    print("Running Tri-Trial M0/M1/M2 hierarchical showdown (N=5,000, CM9ER + KN-426 + CLEAR)...")
    tritrial = run_hierarchical_tritrial_showdown(drug, n=5000, seed=20261229)
    print("Computing Fisher D-optimal Expected Information Gain assay ranking...")
    eig = compute_experiment_eig_ranking()

    payload = {
        "version": "8.6.0",
        "drug_candidate": drug.name,
        "engine": "ONCOVEX-8 v8.6 Mathematical Reasoning, Causal Physics & Real-World Validation",
        "elapsed_sec": round(time.perf_counter() - t0, 2),
        "disclaimer": (
            "IN-SILICO MATHEMATICAL REASONING & RESEARCH ENGINE ONLY: Tri-trial benchmarks use "
            "published aggregate statistics for hypothesis checking (not individual patient data). "
            "Independent wet-lab/clinical validation (Tier C) remains NOT_COMPLETED."
        ),
        "theorems_and_ddi": theorems,
        "pearl_causal_do": causal,
        "tritrial_showdown": tritrial,
        "experiment_eig": eig,
    }
    digest = canonical_sha256({k: v for k, v in payload.items() if k not in ("results_hash", "elapsed_sec")})
    payload["results_hash"] = digest
    OUT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    print(f"Saved: {OUT_PATH} ({payload['elapsed_sec']}s)")
    print(f"SHA-256: {digest}")
    print("Theorems:", [(t["id"], t["status"]) for t in theorems["theorems"]])
    print("DDI AUCR:", [(r["scenario"], r["ode_aucr"], r["fda_cabo_aucr"]) for r in theorems["ddi_aucr_validation"]])
    print("Bliss synergy excess:", causal["bliss_excess_synergy_pct_pts"], "pct pts")
    print("Blind OOS winner:", tritrial["blind_oos_winner"], tritrial["mean_oos_logloss"])
    print("Top EIG assay:", eig["ranking"][0]["assay"], f"({eig['ranking'][0]['eig_bits']} bits)")


if __name__ == "__main__":
    main()
