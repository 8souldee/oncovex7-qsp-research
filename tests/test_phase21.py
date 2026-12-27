#!/usr/bin/env python3
"""
ONCOVEX-9 Phase 2.1 (v9.3.0) Automated Verification Suite
=========================================================
Verifies matched 3-arm trial integrity, Wilson 95% CIs, O'Brien-Fleming interim
boundary, Simon two-stage screen, subgroup splits, conservation, and SHA-256 hash.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
P21_PATH = ROOT / "results" / "oncovex9_phase21_results.json"


def _sha256_canonical(obj: dict) -> str:
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


@pytest.fixture(scope="module")
def p21() -> dict:
    assert P21_PATH.exists(), "Run scripts/run_phase21.py first"
    return json.loads(P21_PATH.read_text(encoding="utf-8"))


def test_phase21_sha256_and_ethics(p21: dict) -> None:
    saved = p21["results_hash"]
    payload = {k: v for k, v in p21.items() if k not in {"results_hash", "elapsed_sec"}}
    assert _sha256_canonical(payload) == saved
    assert p21["tier_c_wet_lab_and_human_validation"] == "NOT_COMPLETED"
    assert p21["frozen_efficacy_parameters_unchanged"] is True


def test_phase21_three_arms_and_stats(p21: dict) -> None:
    assert p21["total_virtual_patients"] == 36
    assert set(p21["arm_summaries"].keys()) == {"x2_40mg", "x2_80mg", "u11_80mg"}
    assert p21["selected_phase21_winner"] in {"x2_40mg", "x2_80mg", "u11_80mg"}
    assert len(p21["fisher_exact_tests"]) == 3
    assert p21["obrien_fleming_interim"]["z_crit_obf"] == 2.963
    assert p21["max_molar_drift_A"] < 1e-6


def test_phase21_subgroups_and_simon(p21: dict) -> None:
    for sg in ("Fragile_ILD", "Normal_Lung", "High_IL6_ge15", "CYP2D6_PM_IM"):
        assert sg in p21["biomarker_subgroups"]
    for ak in ("x2_40mg", "x2_80mg", "u11_80mg"):
        assert ak in p21["simon_two_stage_screen"]
        s = p21["arm_summaries"][ak]
        lo, hi = s["safe_win_ci95_pct"]
        assert 0.0 <= lo <= s["safe_win_pct"] <= hi <= 100.0
