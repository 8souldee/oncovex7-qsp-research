"""Tests for ONCOVEX-8 v8.6 Mathematical Reasoning, Causal Physics & Real-World Validation."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from oncovex8.v86_math_reasoning import (
    compute_experiment_eig_ranking,
    goldie_coldman_resistance,
    run_hierarchical_tritrial_showdown,
    run_theorem_suite,
)


def test_v86_goldie_coldman_monotonic():
    g_small = goldie_coldman_resistance(diam_cm=0.05, mu_per_div=1e-8)
    g_med = goldie_coldman_resistance(diam_cm=0.20, mu_per_div=1e-8)
    g_large = goldie_coldman_resistance(diam_cm=1.00, mu_per_div=1e-8)
    assert 0.0 <= g_small["p_preexisting_resistance"] < g_med["p_preexisting_resistance"] < g_large["p_preexisting_resistance"] <= 1.0
    assert g_small["expected_resistant_clones"] < g_med["expected_resistant_clones"] < g_large["expected_resistant_clones"]


def test_v86_theorems_allometry_and_rowland_tozer():
    res = run_theorem_suite()
    by_id = {t["id"]: t for t in res["theorems"]}
    assert by_id["T1_homeostasis"]["status"] in ("PASS", "WARN")
    assert by_id["T2_allometry"]["status"] == "PASS"
    assert by_id["T3_rowland_tozer"]["status"] == "PASS"
    assert len(res["ddi_aucr_validation"]) == 4


def test_v86_tritrial_and_eig_deterministic():
    a = run_hierarchical_tritrial_showdown(n=1000, seed=77)
    b = run_hierarchical_tritrial_showdown(n=1000, seed=77)
    assert a == b
    assert a["blind_oos_winner"] in a["predictions"]
    eig = compute_experiment_eig_ranking()
    assert eig["ranking"][0]["eig_nats"] >= eig["ranking"][-1]["eig_nats"]
    assert len(eig["ranking"]) == 5
