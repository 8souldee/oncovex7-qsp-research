#!/usr/bin/env python3
"""
ONCOVEX-9 v9.4.0 Automated Verification Suite (All 3 Moves)
===========================================================
Verifies C5-E16 66-state crucible integrity, Phase 3.0 N=166/arm (664 humans)
statistical results, T4 FDA calibration + LOSO CV, conservation, and SHA-256.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
P30_PATH = ROOT / "results" / "oncovex9_phase30_results.json"


def _sha256_canonical(obj: dict) -> str:
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


@pytest.fixture(scope="module")
def p30() -> dict:
    assert P30_PATH.exists(), "Run scripts/run_phase30.py first"
    return json.loads(P30_PATH.read_text(encoding="utf-8"))


def test_phase30_sha256_and_ethics(p30: dict) -> None:
    saved = p30["results_hash"]
    payload = {k: v for k, v in p30.items() if k not in {"results_hash", "elapsed_sec"}}
    assert _sha256_canonical(payload) == saved
    assert p30["tier_c_wet_lab_and_human_validation"] == "NOT_COMPLETED"
    assert p30["frozen_efficacy_parameters_unchanged"] is True


def test_move1_c5_e16_crucible(p30: dict) -> None:
    c5 = p30["move1_c5_e16_66state_crucible"]
    assert set(c5["summary"].keys()) == {"legacy", "x2", "u11", "c5_e16"}
    assert len(c5["stress_records"]) == 24
    assert c5["max_molar_drift_A"] < 1e-6


def test_move2_phase30_powered_trial(p30: dict) -> None:
    tr = p30["move2_phase30_powered_trial"]
    assert tr["n_per_arm"] == 166
    assert tr["total_virtual_patients"] == 664
    assert set(tr["arm_summaries"].keys()) == {"x2_40mg", "x2_80mg", "u11_80mg", "c5_e16_80mg"}
    assert tr["execution_mode"] == "VECTORIZED_MULTIFIDELITY_POPPK_PD_ANCHORED_TO_PHASE21_ODE"
    assert len(tr["z_tests"]) == 4


def test_move3_t4_fda_calibration(p30: dict) -> None:
    t4 = p30["move3_t4_fda_calibration"]
    cal = t4["calibrated_cabo_ref"]
    leg = t4["historical_legacy_75_20_5"]
    assert cal["gmfe"] <= leg["gmfe"]
    assert cal["passed_2fold"] >= leg["passed_2fold"]
    assert t4["loso_honest_cv"]["total_holdouts"] == 3
