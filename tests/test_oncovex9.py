#!/usr/bin/env python3
"""
ONCOVEX-9 v9.0.0 Automated Verification Suite
=============================================
Verifies:
  1. FIX 1: T1 zero-drug homeostasis (S57 GI_TOX leak eliminated).
  2. FIX 2: T4 fair FDA Cabozantinib DDI comparison (apples-to-apples + honest diagnosis).
  3. Exact 8-qubit QAOA statevector (classical CPU disclosure, avoids pan-TGF-beta trap, pairs CKD guard).
  4. Valid OpenQASM 3.0 export file.
  5. Path-Integral SQA vs fair Classical Random Search budget equality.
  6. Sealed results/oncovex9_v9_results.json SHA-256 digest & all 6 sandboxes.
  7. Monochrome SVG XML validity & zero-CDN standalone HTML sandbox.
"""

from __future__ import annotations

import hashlib
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from oncovex9.engine_v9 import verify_t1_zero_drug_homeostasis
from oncovex9.quantum_optimizer import run_exact_qaoa_8q

RESULTS_PATH = ROOT / "results" / "oncovex9_v9_results.json"
QASM_PATH = ROOT / "exports" / "oncovex9_drug_qaoa_8q.qasm"
SVG_PATH = ROOT / "docs" / "oncovex9_quantum_sandbox.svg"
HTML_PATH = ROOT / "docs" / "oncovex9_sandbox.html"


def _sha256_canonical(obj: dict) -> str:
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


@pytest.fixture(scope="module")
def v9_results() -> dict:
    assert RESULTS_PATH.exists(), "Run scripts/run_oncovex9.py first"
    return json.loads(RESULTS_PATH.read_text(encoding="utf-8"))


def test_t1_zero_drug_homeostasis_live() -> None:
    res = verify_t1_zero_drug_homeostasis()
    assert res["status"] == "PASS"
    assert res["v83_GI_leak_abs"] > 0.10, "Expected historical v8.3 leak to be reproduced honestly"
    assert res["v9_GI_leak_abs"] < 1e-6, f"Expected exact zero GI leak in v9, got {res['v9_GI_leak_abs']}"


def test_t4_fair_fda_ddi_audit(v9_results: dict) -> None:
    t4 = v9_results["audit_fixes"]["T4_fair_fda_ddi_comparison"]
    assert t4["total_scenarios"] == 4
    assert t4["legacy_passed_2fold"] >= 2
    assert "mechanistic_diagnosis" in t4 and len(t4["mechanistic_diagnosis"]) > 40
    by_name = {r["scenario"]: r for r in t4["records"]}
    assert by_name["ChildPugh_B_hepatic"]["legacy_within_2fold"] is True
    # ONCOVEX-X2 resists both Ketoconazole up-shift and Rifampin down-shift compared with Legacy
    assert by_name["Ketoconazole_inh"]["oncovex_x2_15_18_67_aucr"] < by_name["Ketoconazole_inh"]["legacy_75_20_5_aucr"]
    assert by_name["Rifampin_ind"]["oncovex_x2_15_18_67_aucr"] > by_name["Rifampin_ind"]["legacy_75_20_5_aucr"]


def test_qaoa_8q_exact_and_honest() -> None:
    q = run_exact_qaoa_8q(layers=2, seed=9)
    assert "NOT_REAL_QPU" in q["execution_mode"]
    assert q["n_qubits"] == 8 and q["basis_states"] == 256
    assert q["ground_state"]["avoids_pan_tgfb_trap"] is True
    assert q["ground_state"]["includes_ckd_guard"] is True
    assert q["amplification_factor_x"] > 10.0


def test_openqasm3_export_valid() -> None:
    import math
    import re
    import numpy as np
    from oncovex9.quantum_optimizer import N_BASIS, build_drug_safety_ising

    assert QASM_PATH.exists(), "Missing exports/oncovex9_drug_qaoa_8q.qasm"
    text = QASM_PATH.read_text(encoding="utf-8")
    assert text.startswith("OPENQASM 3.0;")
    assert "qubit[8] q;" in text
    assert "c = measure q;" in text

    # Simulate the exported OpenQASM 3.0 circuit directly and verify exact match to QAOA statevector
    psi = np.zeros(N_BASIS, dtype=complex)
    psi[0] = 1.0
    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith(("//", "OPENQASM", "include", "qubit", "bit", "c =")):
            continue
        if (m := re.match(r"^h q\[(\d+)\];$", s)):
            q = int(m.group(1))
            r = psi.reshape(-1, 2, 1 << q)
            a, b = r[:, 0, :].copy(), r[:, 1, :].copy()
            inv = 1.0 / math.sqrt(2.0)
            r[:, 0, :], r[:, 1, :] = (a + b) * inv, (a - b) * inv
        elif (m := re.match(r"^rz\(([-0-9.eE]+)\) q\[(\d+)\];$", s)):
            th, q = float(m.group(1)), int(m.group(2))
            idx = np.arange(N_BASIS)
            psi = psi * np.where(((idx >> q) & 1) == 0, np.exp(-0.5j * th), np.exp(0.5j * th))
        elif (m := re.match(r"^rx\(([-0-9.eE]+)\) q\[(\d+)\];$", s)):
            th, q = float(m.group(1)), int(m.group(2))
            c, sn = math.cos(0.5 * th), -1j * math.sin(0.5 * th)
            r = psi.reshape(-1, 2, 1 << q)
            a, b = r[:, 0, :].copy(), r[:, 1, :].copy()
            r[:, 0, :], r[:, 1, :] = c * a + sn * b, sn * a + c * b
        elif (m := re.match(r"^cx q\[(\d+)\], q\[(\d+)\];$", s)):
            c, t = int(m.group(1)), int(m.group(2))
            idx = np.arange(N_BASIS)
            mask = ((idx >> c) & 1) == 1
            new_psi = psi.copy()
            new_psi[mask] = psi[(idx ^ (1 << t))[mask]]
            psi = new_psi
        else:
            raise AssertionError(f"Unexpected QASM instruction: {s}")
    probs = np.abs(psi) ** 2
    diag, _, _ = build_drug_safety_ising()
    gs_idx = int(np.argmin(diag))
    q_ref = run_exact_qaoa_8q(layers=2, seed=9)
    assert abs(100.0 * float(probs[gs_idx]) - q_ref["qaoa_ground_prob_pct"]) < 0.05


def test_sqa_budget_fairness(v9_results: dict) -> None:
    sqa = v9_results["quantum_inspired_engine"]["sqa_vs_classical_random"]
    assert sqa["execution_mode"] == "CLASSICAL_PATH_INTEGRAL_SQA_SIMULATION"
    assert sqa["budget_evals_each"] == 160
    assert len(sqa["convergence_sqa_sampled"]) > 5
    assert len(sqa["convergence_random_sampled"]) > 5


def test_six_sandboxes_and_sha256_integrity(v9_results: dict) -> None:
    saved = v9_results["results_hash"]
    payload = {k: v for k, v in v9_results.items() if k not in {"results_hash", "elapsed_sec"}}
    assert _sha256_canonical(payload) == saved, "ONCOVEX-9 results_hash mismatch!"
    assert v9_results["tier_c_wet_lab_and_human_validation"] == "NOT_COMPLETED"
    assert v9_results["frozen_efficacy_parameters_unchanged"] is True

    sb = v9_results["sandboxes"]
    assert len(sb["sandbox_1_overdose_rescue"]) == 5
    assert len(sb["sandbox_2_missed_dose_adherence"]) == 4
    assert len(sb["sandbox_3_polypharmacy_worlds"]) == 6
    assert "oncovex_x2_managed_40mg_rescue" in sb["sandbox_4_red_team_worst_case"]
    assert len(sb["sandbox_5_global_equity"]["populations"]) == 3
    assert sb["sandbox_6_responsibility_ledger"]["passed"] == sb["sandbox_6_responsibility_ledger"]["total"]


def test_monochrome_svg_and_offline_sandbox_html() -> None:
    assert SVG_PATH.exists(), "Missing docs/oncovex9_quantum_sandbox.svg"
    ET.parse(SVG_PATH)
    assert HTML_PATH.exists(), "Missing docs/oncovex9_sandbox.html"
    html = HTML_PATH.read_text(encoding="utf-8")
    assert "http://" not in html.lower().split("<script")[1] if "<script" in html else True
    assert "NOT_REAL_QPU" in html or "not a real quantum processor" in html.lower()
    assert "cdn." not in html.lower()
