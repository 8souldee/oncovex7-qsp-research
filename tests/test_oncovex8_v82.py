"""Tests for ONCOVEX-8 v8.2 Conserved Drug B, R_bp, SBML/PEtab, LOSO-CV, Wilson CIs & Sobol S1/ST."""

from __future__ import annotations

import sys
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from oncovex8.pbpk_conserved import (  # noqa: E402
    simulate_adaptive_dose_reduction_trial,
    simulate_rbp_pk_sensitivity,
    verify_conserved_biologic_closure,
)
from oncovex8.real_benchmark import (  # noqa: E402
    compute_sobol_saltelli_indices,
    run_loso_cv_ddi_comparison,
    wilson_ci_95,
)
from oncovex8.sbml_export import export_petab_templates, export_sbml_conserved_biologic  # noqa: E402


def test_conserved_drug_b_eliminates_mass_leak():
    res = verify_conserved_biologic_closure()
    assert res["rel_mass_drift"] < 1e-11
    assert res["pass_gate"] is True
    assert res["improvement_factor"] > 1e6
    assert 0.0 <= res["ro_pd1_end"] <= 1.0


def test_rbp_separation_and_dose_reduction_rdi():
    rbp = simulate_rbp_pk_sensitivity()
    e_h = [r["E_hepatic"] for r in rbp["rows"]]
    f_h = [r["F_hepatic"] for r in rbp["rows"]]
    cl_p = [r["CL_plasma_L_h"] for r in rbp["rows"]]
    aucs = [r["AUC_plasma_ng_mL_h"] for r in rbp["rows"]]
    # Rowland & Tozer well-stirred law: E_H, F_H, CL_plasma shift strictly with R_bp,
    # while oral AUC_plasma == D / (fu_p * CL_int) is algebraically invariant to R_bp!
    assert len(set(e_h)) == len(e_h)
    assert len(set(f_h)) == len(f_h)
    assert len(set(cl_p)) == len(cl_p)
    assert len(set(aucs)) == 1
    rdi = simulate_adaptive_dose_reduction_trial(n_patients=50, days=360, seed=7)
    assert 20.0 < rdi["mean_relative_dose_intensity_pct"] < 100.0
    assert rdi["simulated_median_first_reduction_day"] is not None


def test_sbml_l3v2_and_petab_exports_valid(tmp_path: Path):
    sbml_path = tmp_path / "model.xml"
    info = export_sbml_conserved_biologic(sbml_path)
    assert info["valid_xml"] is True
    assert info["n_species"] == 9 and info["n_reactions"] == 8
    root = ET.parse(sbml_path).getroot()
    assert root.attrib["level"] == "3" and root.attrib["version"] == "2"

    petab = export_petab_templates(tmp_path / "petab")
    for fn in petab["files"]:
        assert (tmp_path / "petab" / fn).exists()


def test_wilson_ci_loso_cv_and_sobol_saltelli():
    w = wilson_ci_95(1, 40)
    assert w["rate_pct"] == 2.5
    assert w["ci95_low_pct"] < 1.0 and w["ci95_high_pct"] > 10.0

    cv = run_loso_cv_ddi_comparison()
    assert cv["n_studies"] == 3
    assert cv["parsimonious_k1_fm3A4_err"] >= 0.0

    sob = compute_sobol_saltelli_indices(n_base=128, seed=42)
    assert sob["total_evaluations"] == 128 * 8
    assert all(0.0 <= r["S1_first_order"] <= 1.0 and 0.0 <= r["ST_total_order"] <= 1.0 for r in sob["indices"])
