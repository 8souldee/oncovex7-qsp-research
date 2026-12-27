"""Tests for ONCOVEX-8 v8.8 Exposure-Gated Homeostasis, Bayesian SIR & Schedule Pareto."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from oncovex8.v88_homeostatic_lab import (
    run_bayesian_lab_assimilation,
    verify_v88_homeostasis_and_conservation,
)


def test_v88_homeostasis_fixed_and_zero_leak():
    res = verify_v88_homeostasis_and_conservation()
    assert res["t1_status"] == "PASS"
    assert res["t1_after_v88_max_drift"] < 0.02
    assert res["conservation_pass"] is True
    assert res["drug_a_drift_72h"] < 1e-11
    assert res["drug_b_drift_72h"] < 1e-11


def test_v88_bayesian_sir_shrinks_uncertainty():
    a = run_bayesian_lab_assimilation(n_particles=4000, seed=42)
    b = run_bayesian_lab_assimilation(n_particles=4000, seed=42)
    assert a == b
    assert a["kl_divergence_bits"] > 1.0
    assert a["effective_sample_size_ess"] > 20.0
    assert a["parameters"]["fu_A"]["ci_width_shrink_pct"] > 30.0
    assert a["parameters"]["IC50_MET_nM"]["ci_width_shrink_pct"] > 50.0
