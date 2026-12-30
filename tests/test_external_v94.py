"""Tests for ONCOVEX-9 v9.4 External FDA Multi-Molecule DDI Benchmark & Cloud Champion Promotion."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from oncovex9.external_benchmark_v94 import (
    infer_real_drug_fm3a4_bayes,
    promote_latest_cloud_champion,
    run_fda_lodo_cv_ddi,
)


def test_v94_fda_lodo_cv_mechanistic_beats_global():
    res = run_fda_lodo_cv_ddi()
    m_glob = res["model_metrics"]["global_1param_fm3A4"]
    m_mech = res["model_metrics"]["mechanistic_per_drug_cyp3a4"]
    assert res["n_human_studies"] == 6
    assert m_mech["aafe"] < m_glob["aafe"]
    assert m_mech["within_2fold_count"] == 6


def test_v94_real_drug_bayes_deterministic_and_ordered():
    a = infer_real_drug_fm3a4_bayes(n_particles=4000, seed=123)
    b = infer_real_drug_fm3a4_bayes(n_particles=4000, seed=123)
    assert a == b
    # Lenvatinib must have substantially lower CYP3A4 dependence than Axitinib
    assert a["Lenvatinib"]["post_fm_3A4_median"] < a["Axitinib"]["post_fm_3A4_median"]
    assert a["Lenvatinib"]["post_fm_3A4_median"] < a["Cabozantinib"]["post_fm_3A4_median"]


def test_v94_cloud_champion_66state_zero_leak():
    ch = promote_latest_cloud_champion()
    assert ch["promoted_zero_leak_pass"] is True
    assert ch["homeostasis_and_conservation"]["drug_b_drift_72h"] < 1e-11
    assert ch["homeostasis_and_conservation"]["t1_status"] == "PASS"
    assert ch["ddi_resilience_66state_ode"]["ketoconazole_aucr"] < 1.25
