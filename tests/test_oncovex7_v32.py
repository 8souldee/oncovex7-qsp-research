"""
Verification tests for ONCOVEX-7 v3.2 honest overdose, CKD, & shield-penalty audit.
Ensures overdose CANNOT appear falsely safe and all 46 states conserve mass.
"""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v31_dual_organ as v31  # noqa: E402
import oncovex7_v32_overdose_audit as v32  # noqa: E402


def _base_cov() -> dict:
    return {
        "BW": 70.0, "CYP3A4_base": 1.0, "CYP2D6_AS": 1.0, "I_3A4": 0.0, "IND_3A4": 1.0,
        "ADA_susceptible": 0.0, "ADA_cl_mult": 0.0, "k2_scale": 1.0, "pneu_sens": 1.0,
        "IL6_base": 5.0, "F_abs_gut": 0.86, "e_alv_base": 0.85, "chemo_boost": 0.0,
        "fib_base": 1.0, "renal_rel": 1.0,
    }


def test_v32_01_46_states_active_and_mass_conserved():
    for drug in (v31.DRUG_LEGACY_ONCOVEX7, v31.DRUG_CANDIDATE_ONCOVEX_X):
        g = v32.check_v32_gates(drug)
        assert g["n_states"] == 46
        assert g["active_states"] == 46
        assert g["flow_closure_error_L_h"] < 1e-12
        assert g["molar_drift_72h"] < 1e-11


def test_v32_02_overdose_breaks_through_lung_liver_and_bp():
    cov = _base_cov()
    r1 = v32.simulate_patient_v32(v31.DRUG_CANDIDATE_ONCOVEX_X, cov, dose_a_mg=80.0, dose_b_mg_kg=3.0, days=84)
    r20 = v32.simulate_patient_v32(v31.DRUG_CANDIDATE_ONCOVEX_X, cov, dose_a_mg=1600.0, dose_b_mg_kg=30.0, days=84)
    # 20x overdose MUST trigger severe lung, liver, AND blood pressure injury (no false safety!)
    assert r20["gr3_PNEU"] is True and r20["peak_PNEU"] > 2.2
    assert r20["gr3_ALT"] is True and r20["peak_ALT"] > 800.0
    assert r20["gr3_HTN"] is True and r20["peak_SBP"] >= 160.0
    assert r20["fvc_change_mL_yr"] < r1["fvc_change_mL_yr"] - 100.0
    assert r20["min_E_ALV"] < 0.70
    assert r20["safe_win"] is False


def test_v32_03_ckd_renal_impairment_raises_oncovex_x_exposure():
    r_ok = v32.simulate_patient_v32(v31.DRUG_CANDIDATE_ONCOVEX_X, dict(_base_cov(), renal_rel=1.0), days=84)
    r_ckd4 = v32.simulate_patient_v32(v31.DRUG_CANDIDATE_ONCOVEX_X, dict(_base_cov(), renal_rel=0.25), days=84)
    assert r_ckd4["peak_ALT"] > r_ok["peak_ALT"]
    assert r_ckd4["peak_PNEU"] > r_ok["peak_PNEU"]
    assert r_ckd4["peak_SBP"] > r_ok["peak_SBP"]


def test_v32_04_tgfb_trough_tracked_and_shield_flags_present():
    r = v32.simulate_patient_v32(v31.DRUG_CANDIDATE_ONCOVEX_X, _base_cov(), days=84)
    assert r["min_TGFB"] < 0.60  # no longer stuck at t=0 initial 1.000!
    assert r["il6r_infection_mask_risk"] is True
    assert r["pde4b_gi_burden_risk"] is True


def test_v32_05_audit_json_hash_matches():
    path = ROOT / "results" / "oncovex7_v32_audit.json"
    if not path.exists():
        return
    data = json.loads(path.read_text(encoding="utf-8"))
    saved = data.pop("results_hash")
    data.pop("elapsed_sec", None)
    assert v32.canonical_sha256(data) == saved
    assert "overdose_sweep_oncovex_x" in data
    assert "ckd_renal_impairment_stress" in data
