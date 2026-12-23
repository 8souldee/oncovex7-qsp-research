"""Tests for ONCOVEX-8 Cancer Evolution Engine & 56-state Multi-Organ PBPK."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v31_dual_organ as v31  # noqa: E402
import oncovex7_v33_system as v33  # noqa: E402
from oncovex8.cancer_evolution import (  # noqa: E402
    EvolutionParameters,
    compare_treatment_strategies,
    shannon_entropy,
    simpson_diversity,
    simulate_evolution,
)
from oncovex8.multi_organ_pbpk import (  # noqa: E402
    N_STATES_V8,
    ORGAN_PHYSIOLOGY_METADATA,
    simulate_patient_v8,
    verify_v8_conservation_and_activity,
)


def test_evolution_growth_models_and_entropy():
    h = shannon_entropy(np.array([0.25, 0.25, 0.25, 0.25]))
    assert h == pytest.approx(np.log(4.0), rel=1e-6)
    assert simpson_diversity(np.array([1.0, 0.0, 0.0, 0.0])) == pytest.approx(0.0)

    for gm in ("logistic", "gompertz", "simeoni"):
        r = simulate_evolution(params=EvolutionParameters(growth_model=gm), days=90)
        assert r["end_volume_cm3"] > 0.0
        assert len(r["timeseries"]["day"]) == 91
        assert len(r["assumptions"]) >= 4


def test_evolution_strategy_comparison_and_invalid_inputs():
    comp = compare_treatment_strategies(days=180)
    assert comp["summary"]["none"]["end_volume_cm3"] > comp["summary"]["continuous"]["nadir_diameter_change_pct"]
    assert comp["summary"]["continuous"]["drug_on_fraction"] == 1.0
    assert comp["summary"]["intermittent_2on_1off"]["drug_on_fraction"] < 0.75
    with pytest.raises(ValueError):
        simulate_evolution(v0_cm3=-5.0)
    with pytest.raises(ValueError):
        simulate_evolution(init_fracs=(0.5, 0.1, 0.1, 0.1))


def test_multi_organ_56_states_active_and_conserved():
    assert N_STATES_V8 == 56
    assert set(ORGAN_PHYSIOLOGY_METADATA.keys()) == {
        "liver", "kidneys", "lungs", "heart", "bone_marrow", "gastrointestinal", "cns",
    }
    gate = verify_v8_conservation_and_activity()
    assert gate["active_states"] == 56
    assert gate["inactive_states"] == []
    assert gate["flow_closure_error_L_h"] == 0.0
    assert gate["molar_drift_72h"] < 1e-11
    assert gate["pass_all"] is True


def test_multi_organ_overdose_breaks_multiple_organs_and_rejects_bad_dose():
    cov = {
        "BW": 70.0, "CYP3A4_base": 1.0, "CYP2D6_AS": 1.0, "I_3A4": 0.0, "IND_3A4": 1.0,
        "ADA_susceptible": 0.0, "ADA_cl_mult": 0.0, "k2_scale": 1.0, "pneu_sens": 1.0,
        "IL6_base": 6.0, "F_abs_gut": 0.86, "e_alv_base": 0.85, "chemo_boost": 0.0,
        "fib_base": 1.0, "renal_rel": 1.0, "qtcf_sensitivity": 1.0, "bm_reserve": 1.0,
        "gi_sensitivity": 1.0, "bbb_integrity": 1.0, "sbp_baseline": 122.0,
    }
    r_1x = simulate_patient_v8(v33.DRUG_CANDIDATE_ONCOVEX_X2, cov, dose_a_mg=80.0, days=56, capture_timeseries=True)
    r_5x = simulate_patient_v8(v33.DRUG_CANDIDATE_ONCOVEX_X2, cov, dose_a_mg=400.0, days=56)
    assert r_1x["timeseries"] is not None
    assert r_5x["peak_ALT"] > r_1x["peak_ALT"] * 3.0
    assert r_5x["peak_PNEU"] > 2.2
    assert r_5x["organs"]["heart"]["peak_dQTcF_ms"] > r_1x["organs"]["heart"]["peak_dQTcF_ms"]
    assert r_5x["organs"]["kidneys"]["peak_KIM1_idx"] > r_1x["organs"]["kidneys"]["peak_KIM1_idx"]
    assert r_5x["organs"]["bone_marrow"]["nadir_PLT"] < r_1x["organs"]["bone_marrow"]["nadir_PLT"]
    assert r_5x["organs"]["cns"]["peak_CNS_TOX"] > r_1x["organs"]["cns"]["peak_CNS_TOX"]
    assert r_1x["molar_drift"] < 1e-9

    with pytest.raises(ValueError):
        simulate_patient_v8(v31.DRUG_LEGACY_ONCOVEX7, cov, dose_a_mg=-10.0)
