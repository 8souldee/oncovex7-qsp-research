#!/usr/bin/env python3
"""
ONCOVEX-9 v9.1.0 — Phase 0.5 Exploratory Microdose & Pre-IND Bridge Tests
=========================================================================
Verifies ICH M3(R2) 100 ug microdose compliance, zero-injury sentinel floor,
PK linearity, assay-noise bridge integrity, Go/No-Go gate, and SHA-256 sealing.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
P05_PATH = ROOT / "results" / "oncovex9_phase05_results.json"


def _sha256_canonical(obj: dict) -> str:
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


@pytest.fixture(scope="module")
def p05() -> dict:
    assert P05_PATH.exists(), "Run scripts/run_phase05.py first"
    return json.loads(P05_PATH.read_text(encoding="utf-8"))


def test_phase05_sha256_and_disclaimers(p05: dict) -> None:
    saved = p05["results_hash"]
    payload = {k: v for k, v in p05.items() if k not in {"results_hash", "elapsed_sec"}}
    assert _sha256_canonical(payload) == saved
    assert p05["tier_c_wet_lab_and_human_validation"] == "NOT_COMPLETED"
    assert p05["frozen_efficacy_parameters_unchanged"] is True
    assert p05["phase05_to_phase1_gate"]["real_human_clearance"].startswith("BLOCKED_")


def test_phase0_microdose_ich_m3r2_zero_injury(p05: dict) -> None:
    x2 = p05["phase0_microdose_0.1mg"]["oncovex_x2_sentinels"]
    assert len(x2) == 6
    assert all(r["dose_mg"] == 0.1 and r["ich_m3r2_microdose_ok"] for r in x2)
    assert all(r["zero_injury_ok"] for r in x2)
    assert p05["phase0_microdose_0.1mg"]["azole_microdose_aucr_x2"] < p05["phase0_microdose_0.1mg"]["azole_microdose_aucr_legacy"]


def test_phase05_linearity_conservation_and_gate(p05: dict) -> None:
    ramp = p05["phase05_dose_ramp_0.1_to_80mg"]
    assert len(ramp["oncovex_x2_ramp"]) == 6
    assert ramp["pk_linearity_ratio_x2"] <= 1.50
    assert p05["max_molar_drift_A"] < 1e-6
    assert p05["assay_noise_translation_bridge"]["decision_robust_within_1.5x"] is True
    assert p05["phase05_to_phase1_gate"]["passed"] == p05["phase05_to_phase1_gate"]["total"]
