"""Run ONCOVEX-9 v9.4 External FDA Multi-Molecule DDI Benchmark & Cloud-Champion Promotion."""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from oncovex8.reproducibility import canonical_sha256
from oncovex9.external_benchmark_v94 import (
    infer_real_drug_fm3a4_bayes,
    promote_latest_cloud_champion,
    run_fda_lodo_cv_ddi,
)

OUT_PATH = ROOT / "results" / "oncovex9_v94_external.json"


def main() -> None:
    t0 = time.perf_counter()
    print("Running Leave-One-Drug-Out CV across 6 real FDA human DDI studies (Cabo, Axi, Len)...")
    lodo = run_fda_lodo_cv_ddi()
    print("Inferring posterior human fm_3A4 from real FDA labels via Bayesian SIR...")
    bayes_real = infer_real_drug_fm3a4_bayes()
    print("Promoting live cloud-discovery champion into zero-leak exposure-gated 66-state ODE...")
    champ = promote_latest_cloud_champion()

    payload = {
        "model_version": "9.4.0",
        "engine": "ONCOVEX-9 v9.4 External FDA Multi-Molecule DDI Benchmark & Cloud Champion Promotion",
        "status": "IN_SILICO_RESEARCH_EXTERNAL_PK_BENCHMARK",
        "tier_c_wet_lab_and_human_validation": "NOT_COMPLETED",
        "elapsed_sec": round(time.perf_counter() - t0, 2),
        "fda_lodo_cv_ddi": lodo,
        "real_drug_bayesian_fm3a4": bayes_real,
        "cloud_champion_promotion": champ,
    }
    digest = canonical_sha256({k: v for k, v in payload.items() if k not in ("results_hash", "elapsed_sec")})
    payload["results_hash"] = digest
    OUT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    print(f"Saved: {OUT_PATH} ({payload['elapsed_sec']}s)")
    print(f"SHA-256: {digest}")
    print("LODO-CV metrics:", lodo["model_metrics"])
    print("Real-drug posterior fm_3A4:", {k: (v["post_fm_3A4_median"], v["post_fm_3A4_95ci"]) for k, v in bayes_real.items()})
    print(f"Cloud champion {champ['champion_id']} zero-leak PASS={champ['promoted_zero_leak_pass']} | DDI keto={champ['ddi_resilience_66state_ode']['ketoconazole_aucr']} rif={champ['ddi_resilience_66state_ode']['rifampin_aucr']}")
    print("Normal 168d:", champ["head_to_head_66state"]["normal_adult_168d"])
    print("ILD 168d:", champ["head_to_head_66state"]["ild_fibrosis_168d"])


if __name__ == "__main__":
    main()
