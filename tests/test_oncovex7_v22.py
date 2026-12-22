"""
Verification tests for ONCOVEX-7 v2.2: whole-body safety, survivability curves,
and published South Asian / Indian CYP2D6 population cohorts.
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v2 as m  # noqa: E402
import oncovex7_v22_upgrades as u  # noqa: E402


P = m.ParamRegistryV2()


def test_v22_01_population_distributions_match_citations():
    for pop_name, meta in u.POPULATION_CYP2D6.items():
        total = meta["PM"] + meta["IM"] + meta["NM"] + meta["UM"]
        assert abs(total - 1.0) < 1e-12
    assert abs(u.POPULATION_CYP2D6["SOUTH_INDIAN"]["PM"] - 0.006) < 1e-12
    assert abs(u.POPULATION_CYP2D6["CENTRAL_INDIAN"]["UM"] - 0.053) < 1e-12


def test_v22_02_cohort_generator_deterministic_and_bounded():
    c1 = u.generate_population_cohort(50, P, population="CENTRAL_INDIAN", seed=42)
    c2 = u.generate_population_cohort(50, P, population="CENTRAL_INDIAN", seed=42)
    assert c1 == c2
    assert all(42.0 <= pt["bw_kg"] <= 120.0 for pt in c1)
    assert {pt["cyp2d6_pheno"] for pt in c1}.issubset({"PM", "IM", "NM", "UM"})


def test_v22_03_whole_body_safety_increases_with_tki_and_zero_on_placebo():
    r_pbo = m.simulate_patient(P, dose_a_mg=0.0, dose_b_mg_kg=0.0, days=56, rtol=1e-4, atol=1e-7)
    r_combo = m.simulate_patient(P, dose_a_mg=80.0, dose_b_mg_kg=3.0, days=56, rtol=1e-4, atol=1e-7)
    wb_pbo = u.compute_whole_body_safety(r_pbo, 0.0, 0.0)
    wb_combo = u.compute_whole_body_safety(r_combo, 80.0, 3.0)
    assert wb_pbo["delta_qtcf_ms"] == 0.0
    assert wb_combo["delta_qtcf_ms"] > 5.0
    assert wb_combo["p_gr3_diarrhea_pct"] > wb_pbo["p_gr3_diarrhea_pct"]
    assert wb_combo["p_gr3_ppe_pct"] > wb_pbo["p_gr3_ppe_pct"]
    assert wb_combo["p_thyroid_any_pct"] > wb_pbo["p_thyroid_any_pct"]


def test_v22_04_survivability_beats_placebo_and_monotone_in_time():
    r_pbo = m.simulate_patient(P, dose_a_mg=0.0, dose_b_mg_kg=0.0, days=84, rtol=1e-4, atol=1e-7)
    r_combo = m.simulate_patient(P, dose_a_mg=80.0, dose_b_mg_kg=3.0, days=84, rtol=1e-4, atol=1e-7)
    s_pbo = u.compute_survivability_profile(r_pbo, u.compute_whole_body_safety(r_pbo, 0.0, 0.0))
    s_combo = u.compute_survivability_profile(r_combo, u.compute_whole_body_safety(r_combo, 80.0, 3.0))
    assert s_combo["OS_24mo_pct"] > s_pbo["OS_24mo_pct"]
    assert s_combo["PFS_12mo_pct"] >= s_combo["PFS_24mo_pct"]
    assert s_combo["OS_12mo_pct"] >= s_combo["OS_24mo_pct"]
    assert s_combo["expected_mOS_mo"] > s_pbo["expected_mOS_mo"]
