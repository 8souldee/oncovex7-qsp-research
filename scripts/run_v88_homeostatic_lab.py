"""Run ONCOVEX-8 v8.8 Exposure-Gated Homeostasis, Bayesian SIR Assimilation & Schedule Pareto Suite."""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v33_system as v33
from oncovex8.reproducibility import canonical_sha256
from oncovex8.v88_homeostatic_lab import (
    build_wetlab_preregistration_bundle,
    run_bayesian_lab_assimilation,
    run_schedule_pareto_optimization,
    verify_v88_homeostasis_and_conservation,
)

OUT_PATH = ROOT / "results" / "oncovex8_v88_homeostatic_lab.json"
PREREG_PATH = ROOT / "exports" / "oncovex8_v88_wetlab_preregistration.json"


def main() -> None:
    t0 = time.perf_counter()
    drug = v33.DRUG_CANDIDATE_ONCOVEX_X2

    print("Verifying exposure-gated v8.8 homeostasis (T1 fix) + 72h conservation...")
    homeo = verify_v88_homeostasis_and_conservation(drug)

    # Pull actual v8.7 synthetic bench measurements for closed-loop assimilation!
    v87_path = ROOT / "results" / "oncovex8_v87_virtual_trials.json"
    lab_obs = None
    if v87_path.exists():
        v87 = json.loads(v87_path.read_text(encoding="utf-8"))
        assays = {a["id"]: a for a in v87["virtual_laboratory"]["assays"]}
        l1, l2, l3, l4 = assays["LAB-01"], assays["LAB-02"], assays["LAB-03"], assays["LAB-04"]
        ic_ci = l3["measured_mean"]["ci95_nM"]
        lab_obs = {
            "fu_A_mean": float(l1["measured_mean"]["fu_A"]),
            "fu_A_sd": max(0.005, float(l1["measured_sd"]["fu_A"])),
            "R_bp_mean": float(l1["measured_mean"]["R_bp"]),
            "R_bp_sd": max(0.03, float(l1["measured_sd"]["R_bp"])),
            "fm_3A4_mean": float(l2["measured_mean"]["fm_3A4"]),
            "fm_3A4_sd": 0.04,
            "IC50_MET_mean": float(l3["measured_mean"]["IC50_MET_nM"]),
            "IC50_MET_sd": max(0.8, (float(ic_ci[1]) - float(ic_ci[0])) / 3.92),
            "EC50_ALT_mean": float(l4["measured_mean"]["EC50_hep_nM"]) / 4.0,
            "EC50_ALT_sd": 35.0,
        }

    print("Running 12,000-particle SIR Bayesian assimilation (v8.7 synthetic lab -> posterior)...")
    bayes = run_bayesian_lab_assimilation(lab_obs=lab_obs, drug=drug, n_particles=12_000, seed=20261233)

    print("Running 6-schedule iso-dose Pareto optimization (168d each, 66-state exposure-gated ODE)...")
    sched = run_schedule_pareto_optimization(drug)

    prereg = build_wetlab_preregistration_bundle(homeo, bayes, sched)
    PREREG_PATH.parent.mkdir(parents=True, exist_ok=True)
    PREREG_PATH.write_text(json.dumps(prereg, indent=2) + "\n", encoding="utf-8")

    payload = {
        "version": "8.8.0",
        "drug_candidate": drug.name,
        "engine": "ONCOVEX-8 v8.8 Exposure-Gated Homeostasis, Bayesian SIR & Schedule Pareto",
        "elapsed_sec": round(time.perf_counter() - t0, 2),
        "disclaimer": (
            "IN-SILICO RESEARCH & HYPOTHESIS GENERATION ONLY: Bayesian assimilation uses v8.7 "
            "synthetic bench assay emulations (not physical lab data) to test the pipeline. "
            "Independent wet-lab/clinical validation (Tier C) remains NOT_COMPLETED."
        ),
        "homeostasis_and_conservation": homeo,
        "bayesian_assimilation": bayes,
        "schedule_pareto": sched,
        "preregistration_export": str(PREREG_PATH.relative_to(ROOT)),
    }
    digest = canonical_sha256({k: v for k, v in payload.items() if k not in ("results_hash", "elapsed_sec")})
    payload["results_hash"] = digest
    OUT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    print(f"Saved: {OUT_PATH} ({payload['elapsed_sec']}s)")
    print(f"Saved: {PREREG_PATH}")
    print(f"SHA-256: {digest}")
    print(f"T1 Homeostasis: {homeo['t1_before_v86_raw_drift']} -> {homeo['t1_after_v88_max_drift']} ({homeo['t1_status']}) | driftA={homeo['drug_a_drift_72h']:.2e} driftB={homeo['drug_b_drift_72h']:.2e}")
    print(f"Bayesian SIR: ESS={bayes['effective_sample_size_ess']} | D_KL={bayes['kl_divergence_bits']} bits")
    for k, p in bayes["parameters"].items():
        print(f"  {k:18s}: shrink={p['ci_width_shrink_pct']}% | prior={p['prior_95ci']} -> post={p['post_95ci']}")
    print("Pareto schedules:", [(s["schedule"], s["end_dD_pct"], s["composite_tox_index"], s["is_pareto_optimal"]) for s in sched["schedules"]])


if __name__ == "__main__":
    main()
