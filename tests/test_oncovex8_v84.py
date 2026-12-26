"""Tests for ONCOVEX-8 v8.4 Powered Cohorts, Coupled Spatial Tumour, Profile Likelihood & 12-Organ SBML."""

from __future__ import annotations

import sys
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from oncovex8.v84_clinical_engine import (  # noqa: E402
    build_comorbid_realworld_cohort,
    build_normal_nsclc_cohort,
    compute_htn_recalibration_audit,
    compute_profile_likelihood,
    export_full_12organ_sbml,
    simulate_coupled_spatial_from_v83,
)


def test_v84_cohort_generators_deterministic():
    a = build_normal_nsclc_cohort(n=10, seed=7)
    b = build_normal_nsclc_cohort(n=10, seed=7)
    assert a == b
    c = build_comorbid_realworld_cohort(n=8, seed=9)
    assert len(c) == 8
    assert all("R_bp" in x["cov"] for x in c)


def test_v84_profile_likelihood_exposes_flat_fu_a():
    pl = compute_profile_likelihood()
    assert pl["profiles"]["fu_A"]["identifiability"] == "FLAT_STRUCTURALLY_UNIDENTIFIABLE"
    assert max(pl["profiles"]["fu_A"]["delta_chi2"]) < 1e-6
    assert max(pl["profiles"]["fm_3A4"]["delta_chi2"]) > pl["chi2_threshold_95"]


def test_v84_coupled_spatial_and_htn_audit_and_sbml12(tmp_path: Path):
    cs = simulate_coupled_spatial_from_v83(days=28)
    assert cs["end_rim_cm3"] > 0 and cs["end_mantle_cm3"] > 0
    assert len(cs["days"]) == len(cs["spatial_total_cm3"])

    htn = compute_htn_recalibration_audit(
        [{"peak_SBP": 152.0, "sbp_baseline_used": 122.0}, {"peak_SBP": 165.0, "sbp_baseline_used": 135.0}],
    )
    assert htn["hypothesis_id"] == "HYP-005"
    assert len(htn["vascular_gain_sweep"]) == 5

    out_xml = tmp_path / "sbml12.xml"
    info = export_full_12organ_sbml(out_xml)
    assert info["valid_xml"] is True
    assert info["n_compartments"] == 12
    assert info["n_species"] == 66
    ET.parse(out_xml)
