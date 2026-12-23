"""Tests for ONCOVEX-8 v8.1 Scientific Audit, True Priors, Identifiability & Multiscale Tumour."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
from scipy.stats import kstest, lognorm, norm

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from oncovex8.cancer_evolution import EvolutionParameters, simulate_evolution  # noqa: E402
from oncovex8.identifiability import compute_identifiability_report, evaluate_real_human_benchmarks  # noqa: E402
from oncovex8.spatial_tumour import (  # noqa: E402
    simulate_multi_lesion_patient,
    simulate_spatial_3shell,
    simulate_stochastic_extinction_vs_rescue,
)
from oncovex8.uncertainty import sample_parameter_matrix  # noqa: E402


def test_true_inverse_cdf_sampling_passes_ks():
    priors = {"N": (50.0, 90.0, "normal"), "LN": (0.5, 2.0, "lognormal")}
    _, X = sample_parameter_matrix(512, priors=priors, seed=123, method="sobol")
    sigma_n = 40.0 / (2.0 * 1.959963984540054)
    assert kstest(X[:, 0], norm(loc=70.0, scale=sigma_n).cdf).pvalue > 0.05
    mu_ln = 0.5 * (math.log(0.5) + math.log(2.0))
    sig_ln = (math.log(2.0) - math.log(0.5)) / (2.0 * 1.959963984540054)
    assert kstest(X[:, 1], lognorm(s=sig_ln, scale=math.exp(mu_ln)).cdf).pvalue > 0.05


def test_canonical_gompertz_and_extinction_floor():
    r = simulate_evolution(
        v0_cm3=35.0,
        init_fracs=(1.0, 0.0, 0.0, 0.0),
        params=EvolutionParameters(growth_model="gompertz", carrying_capacity_cm3=220.0, kill_tki_s_day=0.5, kill_imm_s_day=0.5, mu_sp_day=0.0, mu_pr_day=0.0),
        schedule="continuous",
        days=60,
    )
    assert r["end_volume_cm3"] == 0.0


def test_identifiability_exposes_non_identifiability_and_zero_oos_validation():
    ident = compute_identifiability_report()
    assert ident["is_fully_identifiable"] is False
    assert ident["nullspace_dimension"] >= 3
    real = evaluate_real_human_benchmarks()
    assert real["independent_out_of_sample_validated_count"] == 0
    assert any(r["classification"] == "CIRCULAR_INPUT_ANCHOR" for r in real["comparisons"])
    assert any(r["classification"] == "OUTSIDE_2FOLD_ASSUMED_MISMATCH" for r in real["comparisons"])


def test_multiscale_spatial_multi_lesion_and_stochastic_extinction():
    s3 = simulate_spatial_3shell(v0_cm3=35.0, days=90)
    assert s3["end_total_cm3"] > 0.0
    assert s3["end_necrotic_core_cm3"] >= 0.0

    ml = simulate_multi_lesion_patient(seed=42, days=120)
    assert len(ml["lesions"]) == 4

    st = simulate_stochastic_extinction_vs_rescue(
        n_cells_s0=1000, n_cells_r0=0, n_trajectories=40, days=120, death_s_drug=0.25, mu_sr=0.0, seed=7
    )
    assert st["true_extinction_cure_pct"] > 80.0
    assert np.isfinite(st["median_final_R_cells"])
