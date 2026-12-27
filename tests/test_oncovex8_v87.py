"""Tests for ONCOVEX-8 v8.7 Virtual Preclinical Laboratory & Virtual Clinical Trials."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from oncovex8.v87_virtual_trials import (
    compute_km_and_logrank,
    compute_phase3_power_curve,
    run_virtual_preclinical_lab,
)


def test_v87_virtual_lab_deterministic_and_qc_pass():
    a = run_virtual_preclinical_lab(seed=20261230)
    b = run_virtual_preclinical_lab(seed=20261230)
    assert a == b
    assert a["n_assays"] == 5
    assert a["n_qc_pass"] == 5
    assert a["origin_flag"] == "SYNTHETIC_ASSAY_EMULATION_NOT_WET_LAB_DATA"


def test_v87_km_logrank_distinguishes_arms():
    t_good = np.array([150.0, 168.0, 168.0, 168.0, 160.0, 168.0, 168.0, 168.0])
    e_good = np.array([1, 0, 0, 0, 1, 0, 0, 0])
    t_bad = np.array([40.0, 50.0, 60.0, 70.0, 55.0, 65.0, 75.0, 85.0])
    e_bad = np.array([1, 1, 1, 1, 1, 1, 1, 1])
    res = compute_km_and_logrank(t_good, e_good, t_bad, e_bad)
    assert res["logrank_chi2"] > 6.0
    assert res["logrank_p"] < 0.02
    assert res["combo_surv"][-1] > res["control_surv"][-1]


def test_v87_phase3_power_monotonic_and_sensible():
    pw = compute_phase3_power_curve(p_ctrl=0.25, p_trt=0.55, alpha=0.05, dropout=0.20)
    powers = [r["power_pct"] for r in pw["curve"]]
    assert powers == sorted(powers)
    assert pw["n_per_arm_90pct_power"] >= pw["n_per_arm_80pct_power"] > 20
