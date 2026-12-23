"""Tests for ONCOVEX-8 Virtual Cancer Patient Digital Twin & Multi-Omics modules."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from oncovex8.multi_omics import (  # noqa: E402
    build_synthetic_omics_from_patient,
    compute_omics_modulators,
    correlate_markers_with_outcomes,
    load_public_omics_csv,
    validate_external_omics_record,
)
from oncovex8.virtual_patient import (  # noqa: E402
    PopulationGenerator,
    TumourProfile,
    VirtualPatient,
    compare_populations,
)


def test_virtual_patient_requires_synthetic_label():
    with pytest.raises(ValueError):
        VirtualPatient(patient_id="REAL-1", data_origin="ACTUAL_PATIENT")


def test_tumour_profile_rejects_bad_clone_sum():
    with pytest.raises(ValueError):
        TumourProfile(init_frac_sensitive=0.8, init_frac_persister=0.1, init_frac_resistant=0.01)


def test_population_generator_is_deterministic_and_supports_populations():
    a = PopulationGenerator(seed=99).generate(8, population="CENTRAL_INDIAN")
    b = PopulationGenerator(seed=99).generate(8, population="CENTRAL_INDIAN")
    assert [p.to_dict() for p in a] == [p.to_dict() for p in b]
    assert all(p.data_origin == "SYNTHETIC_VIRTUAL_PATIENT" for p in a)
    cov = a[0].to_v33_covariates()
    assert {"BW", "CYP3A4_base", "CYP2D6_AS", "renal_rel", "IL6_base", "pneu_sens"}.issubset(cov.keys())
    with pytest.raises(ValueError):
        PopulationGenerator().generate(0)
    with pytest.raises(ValueError):
        PopulationGenerator().generate(2, population="UNKNOWN_POP")


def test_compare_populations_emits_bootstrap_ci_and_p():
    res = compare_populations(
        {"name": "A", "values": {"x": [1.0, 2.0, 3.0, 2.5, 1.5]}},
        {"name": "B", "values": {"x": [5.0, 6.0, 5.5, 6.2, 4.8]}},
    )
    assert res["comparisons"]["x"]["mean_diff_b_minus_a"] > 0
    assert res["comparisons"]["x"]["bootstrap_95ci_low"] > 0


def test_multi_omics_5_layers_and_validation(tmp_path: Path):
    vp = PopulationGenerator(seed=42).generate(1)[0]
    op = build_synthetic_omics_from_patient(vp, seed=42)
    assert op.is_synthetic is True
    for marker in ("EGFR", "ALK", "KRAS", "TP53", "MET"):
        assert marker in op.genomics
    assert "PD_L1_TPS_pct" in op.proteomics
    assert len(op.transcriptomics) >= 5
    assert len(op.epigenomics) >= 5
    assert len(op.metabolomics) >= 5

    mods = compute_omics_modulators(op)
    assert mods["validation_status"] == "HYPOTHESIS_ONLY_NOT_CLINICALLY_VALIDATED"

    bad = validate_external_omics_record({"sample_id": "", "PD_L1_TPS_pct": "150"})
    assert not bad["valid"] and len(bad["errors"]) == 2

    csv_file = tmp_path / "public_omics.csv"
    csv_file.write_text(
        "sample_id,EGFR,PD_L1_TPS_pct,TMB_mut_Mb,sIL6_pg_mL\n"
        "S1,WT,55,12.0,6.5\n"
        "S2,MUT,200,8.0,abc\n"
        "S3,MUT,,4.0,\n",
        encoding="utf-8",
    )
    loaded = load_public_omics_csv(csv_file, dataset_source="TEST_PUBLIC_SCHEMA")
    assert loaded["loaded_count"] == 2
    assert loaded["rejected_count"] == 1
    assert all(not p.is_synthetic for p in loaded["profiles"])


def test_multi_omics_correlation_fdr():
    rows = correlate_markers_with_outcomes(
        {"M1": [1, 2, 3, 4, 5, 6], "M2": [6, 5, 4, 3, 2, 1]},
        [10, 20, 30, 40, 50, 60],
        "outcome",
    )
    assert len(rows) == 2
    assert abs(rows[0]["spearman_rho"]) == 1.0
    assert 0.0 <= rows[0]["fdr_q"] <= 1.0
