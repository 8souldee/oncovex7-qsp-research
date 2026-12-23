#!/usr/bin/env python3
"""
ONCOVEX-8 v8.1 Scientific Rectification Audit Runner
====================================================
Runs all ruthless mathematical, identifiability, real-human benchmark,
multiscale spatial tumour, multi-lesion mixed-response, and discrete stochastic
birth-death audits and writes canonical SHA-256-sealed results/oncovex8_v81_audit.json.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from oncovex8.identifiability import compute_identifiability_report, evaluate_real_human_benchmarks
from oncovex8.math_audit import run_10_gate_math_audit
from oncovex8.reproducibility import canonical_sha256, get_git_commit
from oncovex8.spatial_tumour import (
    simulate_multi_lesion_patient,
    simulate_spatial_3shell,
    simulate_stochastic_extinction_vs_rescue,
)


def main() -> None:
    t0 = time.time()
    print("Running 10-gate ruthless mathematical audit...", flush=True)
    math_gates = run_10_gate_math_audit()

    print("Computing FIM/SVD parameter identifiability report...", flush=True)
    ident = compute_identifiability_report()

    print("Evaluating real-human clinical benchmarks (zero circular spin)...", flush=True)
    real_human = evaluate_real_human_benchmarks()

    print("Simulating 3-shell radial diffusion-reaction tumour...", flush=True)
    spatial_3shell = simulate_spatial_3shell(v0_cm3=35.0, days=180)

    print("Simulating 4-lesion heterogeneous virtual human patient...", flush=True)
    multi_lesion = simulate_multi_lesion_patient(seed=20261223, days=180)

    print("Simulating 200 discrete stochastic birth-death trajectories...", flush=True)
    stochastic = simulate_stochastic_extinction_vs_rescue(
        n_cells_s0=100_000, n_cells_r0=10, n_trajectories=200, days=180, seed=20261223
    )

    payload = {
        "schema_version": "8.1.0",
        "purpose": (
            "Direct first-principles audit responding to peer-review critiques: "
            "incorrect math assumptions, unvalidated parameters, oversimplified tumour biology, "
            "and overstated simulation conclusions."
        ),
        "git_commit": get_git_commit(),
        "elapsed_sec": round(time.time() - t0, 2),
        "math_10_gate_audit": math_gates,
        "parameter_identifiability": ident,
        "real_human_benchmark_audit": real_human,
        "spatial_3shell_tumour": spatial_3shell,
        "multi_lesion_patient": multi_lesion,
        "stochastic_extinction_rescue": stochastic,
    }
    payload["results_hash"] = canonical_sha256(
        {k: v for k, v in payload.items() if k not in ("results_hash", "elapsed_sec")}
    )

    out_path = ROOT / "results" / "oncovex8_v81_audit.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Saved: {out_path}")
    print(f"SHA-256: {payload['results_hash']}")
    print(f"Math gates: {math_gates['n_strict_pass']}/{math_gates['n_gates']} strict PASS, {math_gates['n_flagged_or_caveated']} flagged/caveated")
    print(f"Identifiability: rank={ident['effective_rank']}/{ident['n_parameters_tested']} (nullspace={ident['nullspace_dimension']}, identifiable={ident['is_fully_identifiable']})")
    print(f"Real-human out-of-sample validated: {real_human['independent_out_of_sample_validated_count']}/{real_human['total_comparisons']}")
    print(f"Multi-lesion mixed response detected: {multi_lesion['mixed_response_detected']} (SoD dD={multi_lesion['patient_level_sum_of_diameters_dd_pct']}%)")
    print(f"Stochastic (N=200): cure={stochastic['true_extinction_cure_pct']}%, rescue={stochastic['evolutionary_rescue_pct']}%")


if __name__ == "__main__":
    main()
