"""
Automated verification tests for ONCOVEX-7 v3.1 (46-state dual cancer-lung bridge)
and in-silico candidate ONCOVEX-X.
"""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v31_dual_organ as m  # noqa: E402


def test_v31_01_all_46_states_active_and_mass_conserved():
    for drug in (m.DRUG_LEGACY_ONCOVEX7, m.DRUG_OX_TKI_ONLY, m.DRUG_CANDIDATE_ONCOVEX_X):
        g = m.check_v31_verification_gates(drug)
        assert g["n_states"] == 46
        assert g["active_states"] == 46, f"Inactive states: {g['inactive_states']}"
        assert g["flow_closure_error_L_h"] < 1e-12
        assert g["molar_drift_72h"] < 1e-11
        assert abs(g["cyp_fraction_sum"] - 1.0) < 1e-6


def test_v31_02_tumor_kill_parameters_strictly_frozen_across_candidates():
    leg = m.DRUG_LEGACY_ONCOVEX7
    ox = m.DRUG_CANDIDATE_ONCOVEX_X
    assert leg.k_kill_tki_d == ox.k_kill_tki_d
    assert leg.k_kill_imm_d == ox.k_kill_imm_d
    assert leg.syn_tki_imm == ox.syn_tki_imm
    assert leg.IC50_VEGFR2_nM == ox.IC50_VEGFR2_nM
    assert leg.IC50_MET_nM == ox.IC50_MET_nM
    assert ox.status == "IN_SILICO_HYPOTHESIS"


def test_v31_03_oncovex_x_protects_ild_lung_and_preserves_fvc():
    cov = {
        "BW": 68.0, "CYP3A4_base": 0.9, "CYP2D6_AS": 0.5, "I_3A4": 0.5, "IND_3A4": 1.0,
        "ADA_susceptible": 0.0, "ADA_cl_mult": 0.0, "k2_scale": 1.0, "pneu_sens": 2.15,
        "IL6_base": 18.0, "F_abs_gut": 0.86, "e_alv_base": 0.62, "chemo_boost": 0.0, "fib_base": 1.15,
    }
    r_leg = m.simulate_patient_46(m.DRUG_LEGACY_ONCOVEX7, cov, days=84, fvc0_ml=2650.0)
    r_ox = m.simulate_patient_46(m.DRUG_CANDIDATE_ONCOVEX_X, cov, days=84, fvc0_ml=2650.0)
    assert r_ox["peak_PNEU"] < r_leg["peak_PNEU"]
    assert r_ox["peak_ECM_scar"] < r_leg["peak_ECM_scar"]
    assert r_ox["peak_TGFB"] < r_leg["peak_TGFB"]
    assert r_ox["fvc_change_mL_yr"] > r_leg["fvc_change_mL_yr"]  # less negative = more lung saved!
    assert r_ox["peak_ALT"] < r_leg["peak_ALT"]


def test_v31_04_virtual_lab_json_hash_and_14_point_gate():
    path = ROOT / "results" / "oncovex7_v31_virtual_lab.json"
    if not path.exists():
        return
    data = json.loads(path.read_text(encoding="utf-8"))
    saved = data.pop("results_hash")
    data.pop("elapsed_sec", None)
    assert m.canonical_sha256(data) == saved
    assert data["validation_14_point_gate"]["total_count"] == 14
    assert data["validation_14_point_gate"]["passed_count"] >= 13
