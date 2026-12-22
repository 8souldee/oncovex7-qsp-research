"""
Automated ASME V&V 40 Verification & Pharmacology Suite for ONCOVEX-7 v2.0.
Run: pytest tests/test_oncovex7_v2.py -v
"""

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v2 as m  # noqa: E402


P = m.ParamRegistryV2()


def test_01_state_vector_dimension():
    y0 = m.make_initial_state(P)
    assert y0.shape == (m.N_STATES,) == (42,)
    assert np.all(np.isfinite(y0))


def test_02_all_42_states_active():
    flow_err, molar_drift, active_count, inactive = m.check_mass_balance_and_active_states(P)
    assert active_count == 42, f"Inactive states found: {inactive}"
    assert flow_err < 1e-12
    assert molar_drift < 1e-11


def test_03_exact_allometric_flow_closure():
    for bw in (45.0, 70.0, 95.0, 130.0):
        flows, vols = m.get_flows_and_volumes(bw, P)
        total_out = (
            flows["Q_liv_art"] + flows["Q_gut"] + flows["Q_kid"]
            + flows["Q_brn"] + flows["Q_mus"] + flows["Q_adi"]
            + flows["Q_skn"] + flows["Q_bon"] + flows["Q_car_base"]
        )
        assert abs(flows["Q_CO"] - total_out) < 1e-12
        assert abs(flows["Q_liv_tot"] - (flows["Q_liv_art"] + flows["Q_gut"])) < 1e-12
        assert vols["LIV"] > 0 and vols["KID"] > 0


def test_04_liver_kidney_volume_consistency_in_registry():
    _, vols = m.get_flows_and_volumes(70.0, P)
    assert abs(vols["LIV"] - 1.75) < 1e-12
    assert abs(vols["KID"] - 0.31) < 1e-12


def test_05_tumor_free_no_zero_division():
    cov = m.default_covariates(P)
    flows, vols = m.get_flows_and_volumes(70.0, P)
    y_tf = m.make_initial_state(P, v0_cm3=0.0)
    dy = m.rhs_ode(0.0, y_tf, P, cov, flows, vols)
    assert np.all(np.isfinite(dy))
    assert np.allclose(dy[m.S_T_S:m.S_T_R + 1], 0.0)
    assert dy[m.S_A_TUM] == 0.0


def test_06_cyp_partitioning_matches_spec():
    cl_tot = P.CL_3A4_NM_int + P.CL_2D6_NM_int + P.CL_ren_int
    assert abs(P.CL_3A4_NM_int / cl_tot - 0.75) < 1e-12
    assert abs(P.CL_2D6_NM_int / cl_tot - 0.20) < 1e-12
    assert abs(P.CL_ren_int / cl_tot - 0.05) < 1e-12


def test_07_placebo_baseline_and_tumor_growth():
    res = m.simulate_patient(P, dose_a_mg=0.0, dose_b_mg_kg=0.0, days=84)
    assert res["v_end_cm3"] > res["v0_cm3"]
    assert res["molar_drift"] == 0.0
    assert res["peak_ALT"] < 50.0
    assert res["is_ORR"] is False


def test_08_combo_beats_monotherapies():
    r_pbo = m.simulate_patient(P, dose_a_mg=0.0, dose_b_mg_kg=0.0, days=84)
    r_a = m.simulate_patient(P, dose_a_mg=80.0, dose_b_mg_kg=0.0, days=84)
    r_b = m.simulate_patient(P, dose_a_mg=0.0, dose_b_mg_kg=3.0, days=84)
    r_c = m.simulate_patient(P, dose_a_mg=80.0, dose_b_mg_kg=3.0, days=84)
    assert r_c["v_end_cm3"] < r_a["v_end_cm3"] < r_pbo["v_end_cm3"]
    assert r_c["v_end_cm3"] < r_b["v_end_cm3"] < r_pbo["v_end_cm3"]
    assert r_c["molar_drift"] < 1e-6


def test_09_wired_f_abs_gut_soft_drug_reduces_systemic_alt():
    cov_std = {**m.default_covariates(P), "F_abs_gut": 0.86}
    cov_soft = {**m.default_covariates(P), "F_abs_gut": 0.05}
    r_std = m.simulate_patient(P, cov=cov_std, dose_a_mg=120.0, dose_b_mg_kg=0.0, days=28)
    r_soft = m.simulate_patient(P, cov=cov_soft, dose_a_mg=120.0, dose_b_mg_kg=0.0, days=28)
    assert r_soft["peak_ALT"] < r_std["peak_ALT"]
    assert r_soft["molar_drift"] < 1e-6
    assert r_std["molar_drift"] < 1e-6


def test_10_il6_phenoconversion_downregulates_cyp3a4():
    cov_on = {**m.default_covariates(P), "IL6_base": 40.0, "il6_pheno_on": 1.0}
    cov_off = {**m.default_covariates(P), "IL6_base": 40.0, "il6_pheno_on": 0.0}
    r_on = m.simulate_patient(P, cov=cov_on, dose_a_mg=80.0, dose_b_mg_kg=3.0, days=42)
    r_off = m.simulate_patient(P, cov=cov_off, dose_a_mg=80.0, dose_b_mg_kg=3.0, days=42)
    assert r_on["min_CYP3A4_rel"] < r_off["min_CYP3A4_rel"]
    assert r_on["peak_ALT"] > r_off["peak_ALT"]


def test_11_ada_increases_mab_clearance_and_lowers_trough_ro():
    cov_neg = {**m.default_covariates(P), "ADA_susceptible": 0.0, "ADA_cl_mult": 0.0}
    cov_pos = {**m.default_covariates(P), "ADA_susceptible": 1.0, "ADA_cl_mult": 1.2}
    r_neg = m.simulate_patient(P, cov=cov_neg, dose_a_mg=0.0, dose_b_mg_kg=3.0, days=126)
    r_pos = m.simulate_patient(P, cov=cov_pos, dose_a_mg=0.0, dose_b_mg_kg=3.0, days=126)
    assert r_pos["end_ADA"] > 0.5
    assert r_neg["end_ADA"] == 0.0
    assert r_pos["min_trough_PD1_RO_pct"] <= r_neg["min_trough_PD1_RO_pct"]


def test_12_cyp2d6_pm_and_strong_cyp3a4i_raise_alt():
    cov_nm = {**m.default_covariates(P), "CYP2D6_AS": 1.0, "I_3A4": 0.0}
    cov_pm = {**m.default_covariates(P), "CYP2D6_AS": 0.0, "I_3A4": 0.0}
    cov_pm_inh = {**m.default_covariates(P), "CYP2D6_AS": 0.0, "I_3A4": 0.90}
    r_nm = m.simulate_patient(P, cov=cov_nm, dose_a_mg=80.0, dose_b_mg_kg=0.0, days=28)
    r_pm = m.simulate_patient(P, cov=cov_pm, dose_a_mg=80.0, dose_b_mg_kg=0.0, days=28)
    r_pm_inh = m.simulate_patient(P, cov=cov_pm_inh, dose_a_mg=80.0, dose_b_mg_kg=0.0, days=28)
    assert r_pm["peak_ALT"] > r_nm["peak_ALT"]
    assert r_pm_inh["peak_ALT"] > r_pm["peak_ALT"]


def test_13_ipf_comorbid_lung_amplifies_irild():
    cov_norm = {**m.default_covariates(P), "pneu_sens": 1.0, "e_alv_base": 0.85}
    cov_ipf = {**m.default_covariates(P), "pneu_sens": 2.2, "e_alv_base": 0.60}
    r_norm = m.simulate_patient(P, cov=cov_norm, dose_a_mg=80.0, dose_b_mg_kg=3.0, days=42)
    r_ipf = m.simulate_patient(P, cov=cov_ipf, dose_a_mg=80.0, dose_b_mg_kg=3.0, days=42)
    assert r_ipf["peak_PNEU"] > r_norm["peak_PNEU"]
    assert r_ipf["min_E_ALV"] < r_norm["min_E_ALV"]


def test_14_intermittent_dosing_reduces_alt_peak():
    r_cont = m.simulate_patient(P, dose_a_mg=120.0, dose_b_mg_kg=3.0, days=63, intermittent_a=False)
    r_int = m.simulate_patient(P, dose_a_mg=120.0, dose_b_mg_kg=3.0, days=63, intermittent_a=True)
    assert r_int["peak_ALT"] <= r_cont["peak_ALT"]


def test_15_deterministic_lhs_cohort_and_hash():
    c1 = m.generate_lhs_cohort(20, P, seed=42)
    c2 = m.generate_lhs_cohort(20, P, seed=42)
    assert c1 == c2
    h1 = m.canonical_sha256({"a": 1, "b": 2})
    h2 = m.canonical_sha256({"b": 2, "a": 1})
    assert h1 == h2 and len(h1) == 64


def test_16_data_driven_bayesian_pos_monotonicity():
    p_low = m.compute_data_driven_bayesian_pos(orr_pct=20.0, gr3_alt_pct=25.0, gr3_pneu_pct=12.0)
    p_high = m.compute_data_driven_bayesian_pos(orr_pct=55.0, gr3_alt_pct=5.0, gr3_pneu_pct=1.5)
    assert p_high["cumulative_PoS"] > p_low["cumulative_PoS"]
    assert 0.0 < p_high["cumulative_PoS"] < 1.0


def test_17_il6_shield_protects_lung_and_liver():
    cov_unsh = {**m.default_covariates(P), "pneu_sens": 2.2, "e_alv_base": 0.62, "IL6_base": 25.0, "il6_blockade": 0.0}
    cov_shld = {**cov_unsh, "il6_blockade": 0.80}
    r_unsh = m.simulate_patient(P, cov=cov_unsh, dose_a_mg=80.0, dose_b_mg_kg=3.0, days=56, rtol=1e-4, atol=1e-7)
    r_shld = m.simulate_patient(P, cov=cov_shld, dose_a_mg=80.0, dose_b_mg_kg=3.0, days=56, rtol=1e-4, atol=1e-7)
    assert r_shld["peak_PNEU"] < r_unsh["peak_PNEU"]
    assert r_shld["min_CYP3A4_rel"] > r_unsh["min_CYP3A4_rel"]
    assert r_shld["peak_ALT"] < r_unsh["peak_ALT"]
