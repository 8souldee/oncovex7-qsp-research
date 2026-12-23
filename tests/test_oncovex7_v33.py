"""
Verification tests for ONCOVEX-7 v3.3 Unified System & Cloud-Evolved ONCOVEX-X2.
"""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v31_dual_organ as v31  # noqa: E402
import oncovex7_v33_system as v33  # noqa: E402


def _cov(**overrides):
    base = {
        "BW": 70.0, "CYP3A4_base": 1.0, "CYP2D6_AS": 1.0, "I_3A4": 0.0, "IND_3A4": 1.0,
        "ADA_susceptible": 0.0, "ADA_cl_mult": 0.0, "k2_scale": 1.0, "pneu_sens": 1.0,
        "IL6_base": 5.0, "F_abs_gut": 0.86, "e_alv_base": 0.85, "chemo_boost": 0.0,
        "fib_base": 1.0, "renal_rel": 1.0,
    }
    base.update(overrides)
    return base


def test_v33_01_46_states_active_and_conserved():
    g = v33.check_v33_gates(v33.DRUG_CANDIDATE_ONCOVEX_X2)
    assert g["n_states"] == 46
    assert g["active_states"] == 46
    assert g["flow_closure_error_L_h"] < 1e-12
    assert g["molar_drift_72h"] < 1e-11


def test_v33_02_oncovex_x2_keeps_tumor_kill_frozen_and_safe_tgfb():
    leg = v31.DRUG_LEGACY_ONCOVEX7
    x2 = v33.DRUG_CANDIDATE_ONCOVEX_X2
    assert leg.k_kill_tki_d == x2.k_kill_tki_d
    assert leg.k_kill_imm_d == x2.k_kill_imm_d
    assert leg.syn_tki_imm == x2.syn_tki_imm
    r_x2 = v33.simulate_patient_v33(x2, _cov(pneu_sens=2.15, e_alv_base=0.62, fib_base=1.15, IL6_base=16.0), days=168, fvc0_ml=2650.0)
    assert r_x2["min_TGFB"] >= 0.55  # fixes ONCOVEX-X's 0.378 blocker!
    assert r_x2["strict_audited_win"] is True


def test_v33_03_auto_ckd_dose_rule_cuts_exposure_safely():
    rx = v33.recommend_clinical_dose(v33.DRUG_CANDIDATE_ONCOVEX_X2, _cov(renal_rel=0.25))
    assert rx["dose_multiplier"] == 0.65
    assert rx["dose_a_mg"] == 52.0
    r_fix = v33.simulate_patient_v33(v33.DRUG_CANDIDATE_ONCOVEX_X2, _cov(renal_rel=0.25), days=84, auto_ckd_dose=False)
    r_auto = v33.simulate_patient_v33(v33.DRUG_CANDIDATE_ONCOVEX_X2, _cov(renal_rel=0.25), days=84, auto_ckd_dose=True)
    assert r_auto["peak_ALT"] < r_fix["peak_ALT"]
    assert r_auto["peak_PNEU"] < r_fix["peak_PNEU"]


def test_v33_04_overdose_still_breaks_through_lungs_and_liver():
    r20 = v33.simulate_patient_v33(v33.DRUG_CANDIDATE_ONCOVEX_X2, _cov(), dose_a_mg=1600.0, dose_b_mg_kg=30.0, days=84)
    assert r20["gr3_PNEU"] is True and r20["peak_PNEU"] > 2.2
    assert r20["gr3_ALT"] is True and r20["peak_ALT"] > 800.0
    assert r20["gr3_HTN"] is True and r20["peak_SBP"] >= 160.0
    assert r20["safe_win"] is False


def test_v33_05_results_json_sha256_integrity():
    path = ROOT / "results" / "oncovex7_v33_system.json"
    if not path.exists():
        return
    data = json.loads(path.read_text(encoding="utf-8"))
    saved = data.pop("results_hash")
    data.pop("elapsed_sec", None)
    assert v33.canonical_sha256(data) == saved
