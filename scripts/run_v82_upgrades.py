#!/usr/bin/env python3
"""
ONCOVEX-8 v8.2 Upgrade Runner
=============================
Runs conserved Drug B closure check, explicit R_bp sensitivity, CheckMate-9ER-style
adaptive dose-reduction trial, SBML L3V2 XML & PEtab export, LOSO-CV real-molecule
DDI comparison, exact Wilson 95% binomial CIs, and Saltelli/Jansen Sobol S1/ST
variance-based sensitivity indices. Writes canonical SHA-256-sealed
results/oncovex8_v82_upgrades.json.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from oncovex8.pbpk_conserved import (
    simulate_adaptive_dose_reduction_trial,
    simulate_rbp_pk_sensitivity,
    verify_conserved_biologic_closure,
)
from oncovex8.real_benchmark import (
    compute_sobol_saltelli_indices,
    run_loso_cv_ddi_comparison,
    wilson_ci_95,
)
from oncovex8.reproducibility import canonical_sha256, get_git_commit
from oncovex8.sbml_export import export_petab_templates, export_sbml_conserved_biologic


def main() -> None:
    t0 = time.time()
    print("1/6 Verifying conserved amount-based Drug B mass closure...", flush=True)
    drug_b_closure = verify_conserved_biologic_closure()

    print("2/6 Running explicit R_bp blood-to-plasma sensitivity (Cabozantinib anchor)...", flush=True)
    rbp_sens = simulate_rbp_pk_sensitivity()

    print("3/6 Running CheckMate-9ER-anchored adaptive dose-reduction RDI trial...", flush=True)
    dose_red = simulate_adaptive_dose_reduction_trial()

    print("4/6 Exporting SBML L3V2 XML & PEtab TSV interoperability files...", flush=True)
    sbml_info = export_sbml_conserved_biologic(ROOT / "exports" / "oncovex8_conserved.xml")
    petab_info = export_petab_templates(ROOT / "exports" / "petab")

    print("5/6 Running real-molecule LOSO-CV DDI comparison & Wilson 95% CIs...", flush=True)
    loso_cv = run_loso_cv_ddi_comparison()
    wilson_summary = {
        "v33_normal_NSCLC_ALT_2_of_40": wilson_ci_95(2, 40),
        "v33_normal_NSCLC_PNEU_1_of_40": wilson_ci_95(1, 40),
        "v33_normal_NSCLC_HTN_1_of_40": wilson_ci_95(1, 40),
        "v8_CIN_7org_win_9_of_10": wilson_ci_95(9, 10),
        "v8_UQ_Sobol_ORR_10_of_16": wilson_ci_95(10, 16),
    }

    print("6/6 Running N=512 Saltelli/Jansen variance-based Sobol indices (S1, ST)...", flush=True)
    sobol = compute_sobol_saltelli_indices(n_base=512, seed=20261223)

    payload = {
        "schema_version": "8.2.0",
        "git_commit": get_git_commit(),
        "elapsed_sec": round(time.time() - t0, 2),
        "conserved_biologic_closure": drug_b_closure,
        "rbp_pk_sensitivity": rbp_sens,
        "dose_reduction_rdi_trial": dose_red,
        "sbml_export": sbml_info,
        "petab_export": petab_info,
        "loso_cv_ddi": loso_cv,
        "wilson_95ci_rates": wilson_summary,
        "sobol_saltelli_variance_indices": sobol,
    }
    payload["results_hash"] = canonical_sha256(
        {k: v for k, v in payload.items() if k not in ("results_hash", "elapsed_sec")}
    )

    out_path = ROOT / "results" / "oncovex8_v82_upgrades.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Saved: {out_path}")
    print(f"SHA-256: {payload['results_hash']}")
    print(f"Drug B drift: {drug_b_closure['rel_mass_drift']:.3e} (pass={drug_b_closure['pass_gate']}, {drug_b_closure['improvement_factor']}x tighter than v3.3!)")
    print(f"LOSO-CV err: k0={loso_cv['null_model_k0_err']} | k1={loso_cv['parsimonious_k1_fm3A4_err']} | k2={loso_cv['complex_k2_fm_egut_err']}")
    print(f"RDI trial: med_first_red={dose_red['simulated_median_first_reduction_day']} d | mean_RDI={dose_red['mean_relative_dose_intensity_pct']}%")
    print(f"Sobol ({sobol['total_evaluations']} evals): top={sobol['indices'][0]['parameter']} (S1={sobol['indices'][0]['S1_first_order']}, ST={sobol['indices'][0]['ST_total_order']})")


if __name__ == "__main__":
    main()
