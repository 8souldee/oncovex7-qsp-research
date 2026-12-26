"""Tests for ONCOVEX-8 v8.5 Virtual Human Safety Sandbox & high-throughput engine."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import oncovex7_v31_dual_organ as v31
import oncovex7_v33_system as v33
from oncovex8.v85_safety_sandbox import (
    _make_cov,
    build_virtual_human_archetypes,
    make_fast_rhs_v85,
    run_10k_population_pk_safety_mc,
    simulate_virtual_human_sandbox,
)
from oncovex8.whole_body_v83 import rhs_ode_v83


def test_v85_fast_rhs_matches_v83_exact():
    drug = v33.DRUG_CANDIDATE_ONCOVEX_X2
    cov = _make_cov(bw=72.0, sbp0=128.0, ada_susc=1.0, ada_cl=1.1, r_bp=1.15)
    flows, vols = v31.get_flows_and_volumes(72.0)
    f_fast = make_fast_rhs_v85(drug, cov, flows, vols, steroid_level=0.0, antihtn_mmhg=0.0)

    rng = np.random.default_rng(1234)
    for t_h in (0.0, 24.0, 600.0):
        y = rng.uniform(0.3, 4.0, 66)
        y[0] = 110.0
        y[19] = 1200.0
        y[41] = 290.0
        y[47] = 2.4
        dy_ref = rhs_ode_v83(t_h, y, drug, cov, flows, vols)
        dy_fast = np.asarray(f_fast(t_h, y), dtype=float)
        assert float(np.max(np.abs(dy_ref - dy_fast))) < 1e-11


def test_v85_steroid_rescue_honest_tradeoff():
    drug = v33.DRUG_CANDIDATE_ONCOVEX_X2
    cov = _make_cov(bw=70.0, is_ild=True, sbp0=126.0)
    flows, vols = v31.get_flows_and_volumes(70.0)
    f0 = make_fast_rhs_v85(drug, cov, flows, vols, steroid_level=0.0, antihtn_mmhg=0.0)
    f1 = make_fast_rhs_v85(drug, cov, flows, vols, steroid_level=1.0, antihtn_mmhg=0.0)
    y = np.ones(66)
    y[39] = 3.0  # elevated IFN-g
    y[41] = 180.0
    y[64] = 0.9
    y[50] = 130.0
    d0 = f0(48.0, y)
    d1 = f1(48.0, y)
    assert d1[37] < d0[37]  # steroid reduces CD8 drive (honest efficacy trade-off)
    assert d1[50] > d0[50]  # steroid elevates SBP target
    assert d1[64] < d0[64]  # steroid suppresses endogenous HPA cortisol


def test_v85_sandbox_overdose_triggers_safety_events_and_zero_leak():
    drug = v33.DRUG_CANDIDATE_ONCOVEX_X2
    cov = _make_cov(bw=62.0, sbp0=140.0, cyp3a4=0.75, renal_rel=0.70)
    r_mg = simulate_virtual_human_sandbox(
        drug, cov, dose_a_mg=240.0, dose_b_mg_kg=3.0, days=42,
        protocol_managed=True, auto_ckd_dose=True, label="od_test",
    )
    assert r_mg["drug_a_drift"] < 1e-6
    assert r_mg["drug_b_drift"] < 1e-10
    assert r_mg["n_safety_events"] >= 1
    assert r_mg["rdi_drug_a_pct"] < 100.0
    assert len(build_virtual_human_archetypes()) == 12


def test_v85_10k_mc_deterministic_and_bounded():
    a = run_10k_population_pk_safety_mc(n=2000, seed=99)
    b = run_10k_population_pk_safety_mc(n=2000, seed=99)
    assert a == b
    assert a["rates_managed"]["Gr3_HTN_160"]["rate_pct"] <= a["rates_unmanaged"]["Gr3_HTN_160"]["rate_pct"]
    assert sum(a["sbp_mmHg"]["hist_managed"]["counts"]) == 2000
