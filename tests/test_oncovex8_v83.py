"""Tests for ONCOVEX-8 v8.3 Zero-Leak 66-State 12-Organ Whole-Body Engine."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v33_system as v33  # noqa: E402
from oncovex8.whole_body_v83 import (  # noqa: E402
    N_STATES_V83,
    ORGAN_12_METADATA,
    simulate_patient_v83,
    verify_v83_all_gates,
)


def test_v83_all_10_gates_zero_leak_and_66_active_states():
    assert N_STATES_V83 == 66
    assert len(ORGAN_12_METADATA) == 12
    g = verify_v83_all_gates()
    assert g["active_states"] == 66
    assert g["drug_a_drift_72h"] < 1e-11
    assert g["drug_b_drift_72h"] < 1e-11  # Gate 3 ZERO LEAK in full coupled engine!
    assert g["n_pass"] == 10, f"Failed gates: {[x for x in g['gates'] if x['status'] != 'PASS']}"


def test_v83_12_organs_and_hys_law_overdose():
    cov = {
        "BW": 70.0, "CYP3A4_base": 1.0, "CYP2D6_AS": 1.0, "I_3A4": 0.0, "IND_3A4": 1.0,
        "ADA_susceptible": 0.0, "ADA_cl_mult": 0.0, "k2_scale": 1.0, "pneu_sens": 1.0,
        "IL6_base": 6.0, "F_abs_gut": 0.86, "e_alv_base": 0.85, "chemo_boost": 0.0,
        "fib_base": 1.0, "renal_rel": 1.0, "qtcf_sensitivity": 1.0, "bm_reserve": 1.0,
        "gi_sensitivity": 1.0, "bbb_integrity": 1.0, "sbp_baseline": 122.0, "R_bp": 1.0,
    }
    r1 = simulate_patient_v83(v33.DRUG_CANDIDATE_ONCOVEX_X2, cov, dose_a_mg=80.0, days=56, capture_timeseries=True)
    r5 = simulate_patient_v83(v33.DRUG_CANDIDATE_ONCOVEX_X2, cov, dose_a_mg=400.0, days=56)

    assert len(r1["organs_12"]) == 12
    assert r1["drug_a_drift"] < 1e-9
    assert r1["drug_b_drift"] < 1e-9
    assert r5["drug_b_drift"] < 1e-9
    assert r5["peak_ALT"] > r1["peak_ALT"] * 3.0
    assert r5["peak_BILI"] > r1["peak_BILI"]
    assert r5["hys_law_dili_flag"] is True
    assert r5["organs_12"]["thyroid"]["peak_TSH"] > r1["organs_12"]["thyroid"]["peak_TSH"]
    assert r5["organs_12"]["skin"]["peak_PPE"] > r1["organs_12"]["skin"]["peak_PPE"]
    assert r5["organs_12"]["pancreas"]["peak_LIP"] > r1["organs_12"]["pancreas"]["peak_LIP"]
    assert r5["organs_12"]["adrenal"]["nadir_CORT"] < r1["organs_12"]["adrenal"]["nadir_CORT"]
    assert r5["organs_12"]["skeletal_muscle"]["peak_CK"] > r1["organs_12"]["skeletal_muscle"]["peak_CK"]
    assert r5["n_organ_flags"] > r1["n_organ_flags"]
