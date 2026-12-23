"""Tests for ONCOVEX-8 Drug Framework, UQ, SFE, Validation, AI Assistant & Reproducibility."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v31_dual_organ as v31  # noqa: E402
import oncovex7_v33_system as v33  # noqa: E402
from oncovex8.ai_assistant import ScientificResearchAssistant  # noqa: E402
from oncovex8.drug_framework import (  # noqa: E402
    DRUG_REGISTRY,
    DrugRegimen,
    bliss_independence,
    compute_ddi_metrics,
    simulate_drug_response,
)
from oncovex8.falsification import HypothesisRecord, ScientificFalsificationEngine  # noqa: E402
from oncovex8.reproducibility import ExperimentConfig, build_report, export_report  # noqa: E402
from oncovex8.uncertainty import (  # noqa: E402
    bootstrap_ci,
    compare_models,
    compute_prcc,
    run_monte_carlo_uq,
    sample_parameter_matrix,
    summarize_distribution,
)
from oncovex8.validation import (  # noqa: E402
    experimental_validation_status,
    run_computational_verification,
)
from oncovex8.virtual_patient import PopulationGenerator  # noqa: E402


def test_drug_framework_preserves_oncovex7_profiles_and_ddi():
    assert {"legacy", "ox_tki", "oncovex_x", "oncovex_x2"}.issubset(DRUG_REGISTRY.keys())
    ddi_leg_rif = compute_ddi_metrics(v31.DRUG_LEGACY_ONCOVEX7, ind_3a4=3.5)
    ddi_x2_rif = compute_ddi_metrics(v33.DRUG_CANDIDATE_ONCOVEX_X2, ind_3a4=3.5)
    assert ddi_leg_rif["predicted_AUCR"] < ddi_x2_rif["predicted_AUCR"]
    assert bliss_independence(0.5, 0.5) == pytest.approx(0.75)

    vp = PopulationGenerator(seed=11).generate(1, ild_fraction=0.0, tb_rifampin_fraction=0.0, azole_fraction=0.0, ckd_fraction=0.0)[0]
    res = simulate_drug_response(vp, DrugRegimen("oncovex_x2", days=28), apply_omics_modulators=True)
    assert res["omics_modulation_applied"] is True
    assert "IN_SILICO_HYPOTHESIS" in res["safety_notice"]

    with pytest.raises(ValueError):
        DrugRegimen(drug_key="nonexistent_drug")


def test_uq_sampling_prcc_bootstrap_and_model_comparison():
    names, X1 = sample_parameter_matrix(16, seed=7, method="sobol")
    _, X2 = sample_parameter_matrix(16, seed=7, method="sobol")
    assert np.allclose(X1, X2)
    y = 3.0 * X1[:, 0] - 2.0 * X1[:, 1] + 0.01 * np.arange(16)
    prcc = compute_prcc(X1, y, names)
    assert prcc[0]["parameter"] in (names[0], names[1])
    assert prcc[0]["prcc"] is not None

    ci = bootstrap_ci([10.0, 12.0, 14.0, 16.0, 18.0], seed=1)
    assert ci["low"] <= ci["estimate"] <= ci["high"]
    sd = summarize_distribution([1.0, 2.0, 3.0, 4.0, 5.0])
    assert sd["q025"] <= sd["median"] <= sd["q975"]

    uq = run_monte_carlo_uq("oncovex_x2", n_samples=4, days=28, seed=42, method="lhs")
    assert uq["n_samples"] == 4
    assert "end_d_change_pct" in uq["distributions"]

    comp = compare_models(
        [
            {"name": "M1", "n_free_parameters": 2, "predictions": {"a": 10.0, "b": 20.0}},
            {"name": "M2", "n_free_parameters": 5, "predictions": {"a": 15.0, "b": 25.0}},
        ],
        {"a": 10.5, "b": 19.5},
    )
    assert comp[0]["model_name"] == "M1"


def test_sfe_ledger_contradictions_and_discrepancies():
    sfe = ScientificFalsificationEngine()
    rep = sfe.generate_full_report(drug_key="oncovex_x2", run_probes=False)
    assert len(rep["assumption_drivers"]) > 0
    assert rep["discrepancies_flagged_count"] >= 1
    assert len(sfe.ledger.falsified()) >= 4

    sfe.ledger.add(
        HypothesisRecord(
            "HYP-TEST", "Test statement", "Pred", "Crit", "FALSIFIED", "Obs", "Lesson",
        )
    )
    assert any(r.hypothesis_id == "HYP-TEST" for r in sfe.ledger.all())
    with pytest.raises(ValueError):
        sfe.ledger.add(HypothesisRecord("HYP-TEST", "dup", "p", "c", "UNTESTED", "o", "l"))


def test_validation_framework_honest_tiers():
    tier_a = run_computational_verification()
    assert tier_a["status"] == "COMPLETED_PASS"
    tier_c = experimental_validation_status()
    assert tier_c["status"] == "NOT_COMPLETED"
    assert tier_c["passed"] == 0


def test_ai_assistant_grounded_and_no_fabricated_citations():
    asst = ScientificResearchAssistant()
    lit_ok = asst.summarize_literature("checkmate")
    assert len(lit_ok["citations_used"]) >= 1
    lit_miss = asst.summarize_literature("nonexistent_imaginary_trial_xyz")
    assert lit_miss["citations_used"] == []
    assert len(lit_miss["missing_validation"]) == 1
    assump = asst.identify_unsupported_assumptions(5)
    assert len(assump["missing_validation"]) == 5
    cmp = asst.compare_configurations({"a": 1, "b": 2}, {"a": 1, "b": 5})
    assert any("delta=3" in line for line in cmp["model_output_with_uncertainty"])


def test_reproducibility_config_and_export(tmp_path: Path):
    c1 = ExperimentConfig("exp", random_seed=42, parameters={"k": 1})
    c2 = ExperimentConfig("exp", random_seed=42, parameters={"k": 1})
    assert c1.experiment_id == c2.experiment_id
    rep = build_report(c1, {"ok": True}, limitations=["test limit"])
    p = export_report(rep, tmp_path / "rep.json")
    assert p.exists() and len(rep["results_hash"]) == 64
