#!/usr/bin/env python3
"""
ONCOVEX-9 Ultra 1.1 (v9.2.0) Automated Verification Suite
=========================================================
Verifies exact Pauli-Z OpenQASM 3.0 compilation (< 1e-11), direct 66-state ODE
showdown integrity, BOIN Phase 1.1 adaptive trial bounds, ADA/Drug B conservation,
and SHA-256 sealing.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
U11_PATH = ROOT / "results" / "oncovex9_ultra11_results.json"
QASM_PATH = ROOT / "exports" / "oncovex9_ultra11_qaoa_8q.qasm"


def _sha256_canonical(obj: dict) -> str:
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


@pytest.fixture(scope="module")
def u11() -> dict:
    assert U11_PATH.exists(), "Run scripts/run_ultra11.py first"
    return json.loads(U11_PATH.read_text(encoding="utf-8"))


def test_ultra11_sha256_and_ethics(u11: dict) -> None:
    saved = u11["results_hash"]
    payload = {k: v for k, v in u11.items() if k not in {"results_hash", "elapsed_sec"}}
    assert _sha256_canonical(payload) == saved
    assert u11["tier_c_wet_lab_and_human_validation"] == "NOT_COMPLETED"
    assert u11["frozen_efficacy_parameters_unchanged"] is True


def test_exact_pauli_z_openqasm3(u11: dict) -> None:
    qi = u11["exact_qasm_compilation"]
    assert qi["exact_match_pass"] is True
    assert qi["pauli_z_reconstruction_max_err"] < 1e-11
    assert QASM_PATH.exists()
    txt = QASM_PATH.read_text(encoding="utf-8")
    assert txt.startswith("OPENQASM 3.0;")
    assert "c = measure q;" in txt


def test_sqa_showdown_and_boin_and_ada(u11: dict) -> None:
    sd = u11["sqa_66state_ode_showdown"]
    assert len(sd["records"]) == 18
    assert set(sd["summary"].keys()) == {"legacy", "x2", "u11"}
    assert sd["frozen_efficacy_constants_identical"] is True

    boin = u11["boin_phase11_adaptive_trial"]
    assert boin["total_virtual_patients"] == 18
    assert 0.15 < boin["lambda_e"] < boin["target_dlt_rate"] < boin["lambda_d"] < 0.35
    assert boin["selected_mtd_mg"] in [20.0, 40.0, 80.0, 120.0, 160.0, 240.0]

    ada = u11["ada_immunogenicity_probe"]
    assert len(ada["scenarios"]) == 3
    assert ada["max_drug_b_drift"] < 1e-9
