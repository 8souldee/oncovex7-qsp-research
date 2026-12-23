"""
Verification tests for ONCOVEX-7 v3.0:
  - 2-fold validation gate structure & honest fold-error math
  - 24-month PFS/OS curves monotonic decreasing & anchored to P1..P5
  - N=15,000 multi-ancestry risk stratification invariants
"""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v3_validation as v3  # noqa: E402


def test_v3_01_validation_json_exists_and_hash_matches():
    path = ROOT / "results" / "oncovex7_v3_validation.json"
    assert path.exists()
    data = json.loads(path.read_text(encoding="utf-8"))
    saved_hash = data.pop("results_hash")
    import oncovex7_v2 as m
    assert m.canonical_sha256(data) == saved_hash


def test_v3_02_validation_has_13_real_benchmarks_and_majority_pass():
    data = json.loads((ROOT / "results" / "oncovex7_v3_validation.json").read_text(encoding="utf-8"))
    vg = data["validation_2fold_gate"]
    assert vg["total_count"] == 13
    assert vg["passed_count"] >= 10
    for rec in vg["records"]:
        assert rec["status"] in ("PASS_2FOLD", "FLAGGED")
        assert rec["fold_error"] >= 0.0


def test_v3_03_survival_curves_monotone_and_p5_beats_p1():
    data = json.loads((ROOT / "results" / "oncovex7_v3_validation.json").read_text(encoding="utf-8"))
    curves = data["survival_curves_24mo"]
    for name, c in curves.items():
        assert len(c["months"]) == 25
        assert c["PFS_pct"][0] == 100.0 and c["OS_pct"][0] == 100.0
        assert all(c["PFS_pct"][i] >= c["PFS_pct"][i + 1] for i in range(24))
        assert all(c["OS_pct"][i] >= c["OS_pct"][i + 1] for i in range(24))
    assert curves["P5_TB_Swapped_NoRifampin_Shield_80mg"]["OS_pct"][-1] > curves["P1_Standard_RP2D_80mg"]["OS_pct"][-1]


def test_v3_04_multi_ancestry_optimal_window_improves_with_shield_and_tb_swap():
    data = json.loads((ROOT / "results" / "oncovex7_v3_validation.json").read_text(encoding="utf-8"))
    risk = data["multi_ancestry_risk_N15000"]
    assert set(risk.keys()) == {"EUROPEAN_DEFAULT", "SOUTH_INDIAN", "CENTRAL_INDIAN"}
    for pop, d in risk.items():
        assert d["n"] == 5000
        assert d["with_IL6R_shield_and_TB_swap"]["in_optimal_window_pct"] > d["baseline_status_quo"]["in_optimal_window_pct"]
        assert d["with_IL6R_shield_and_TB_swap"]["subtherapeutic_zone_AUC_le_0.5x_pct"] < d["baseline_status_quo"]["subtherapeutic_zone_AUC_le_0.5x_pct"]


def test_v3_05_nature_note_and_live_svgs_exist():
    assert (ROOT / "docs" / "NATURE_INSPIRED_TARGETS.md").exists()
    assert (ROOT / "docs" / "oncovex7_animation.svg").exists()
    assert (ROOT / "docs" / "survival_curve.svg").exists()
