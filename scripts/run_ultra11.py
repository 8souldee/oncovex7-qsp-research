#!/usr/bin/env python3
"""
ONCOVEX-9 Ultra 1.1 (v9.2.0) Runner
===================================
Executes all 4 Ultra 1.1 upgrades and seals results/oncovex9_ultra11_results.json
plus exports/oncovex9_ultra11_qaoa_8q.qasm.
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from oncovex9.ultra11_engine import (
    export_exact_ising_openqasm3,
    run_ada_immunogenicity_probe,
    run_boin_phase11_trial,
    run_sqa_full_ode_showdown,
)


def _sha256_canonical(obj: dict) -> str:
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


def main() -> None:
    t0 = time.time()
    print("=== ONCOVEX-9 ULTRA 1.1 (v9.2.0) · MULTI-FIDELITY + BOIN + ADA + EXACT QASM ===", flush=True)

    print("[1/4] Exact Pauli-Z OpenQASM 3.0 compilation (256-state verification)...", flush=True)
    qasm_info = export_exact_ising_openqasm3(ROOT / "exports" / "oncovex9_ultra11_qaoa_8q.qasm")
    print(f"      -> max_err={qasm_info['pauli_z_reconstruction_max_err']} | exact={qasm_info['exact_match_pass']} | 1-local={qasm_info['n_one_local_terms']} 2-local={qasm_info['n_two_local_terms']}", flush=True)

    print("[2/4] Direct 66-state ODE showdown: Legacy vs X2 vs SQA-Winner U11 (18 sims, 84d)...", flush=True)
    showdown = run_sqa_full_ode_showdown(max_workers=4, days=84)
    print(f"      -> Verdict: {showdown['verdict']}", flush=True)
    for k, s in showdown["summary"].items():
        print(f"         {k:<7} | Safe={s['safe_count']}/{s['total_worlds']} | ALT={s['mean_peak_ALT']:>5} | PNEU={s['mean_peak_PNEU']:.3f} | GI={s['mean_peak_GI']:.2f} | minTGFb={s['min_TGFB_worst']:.3f} | FVC={s['mean_FVC_mL_yr']:>6}", flush=True)

    print("[3/4] Adaptive Phase 1.1 BOIN Dose-Escalation (18 virtual humans, 6 cohorts)...", flush=True)
    boin = run_boin_phase11_trial(seed=11, max_workers=4)
    print(f"      -> MTD selected={boin['selected_mtd_mg']} mg | DLTs={boin['total_dlts']}/{boin['total_virtual_patients']} | lam_e={boin['lambda_e']} lam_d={boin['lambda_d']}", flush=True)

    print("[4/4] Dynamic ADA Immunogenicity & PD-1 Trough RO Probe (3 sims, 168d)...", flush=True)
    ada = run_ada_immunogenicity_probe(max_workers=3)
    for r in ada["scenarios"]:
        print(f"      -> {r['scenario']:<24} | peakADA={r['peak_ada_titer']:.3f} | minTroughRO={r['min_trough_pd1_ro_pct']:.2f}% | dD={r['end_d_change_pct']}% | ORR={r['orr_retained']} | driftB={r['drug_b_molar_drift']:.2e}", flush=True)

    elapsed = round(time.time() - t0, 2)
    payload = {
        "model_version": "ONCOVEX-9-v9.2.0-Ultra1.1",
        "status": "IN_SILICO_RESEARCH_UPGRADE_NOT_CLINICAL_PROOF",
        "tier_c_wet_lab_and_human_validation": "NOT_COMPLETED",
        "quantum_honesty_disclosure": "Exact Pauli-Z OpenQASM 3.0 compilation verified classically on CPU (NOT real QPU).",
        "frozen_efficacy_parameters_unchanged": True,
        "exact_qasm_compilation": qasm_info,
        "sqa_66state_ode_showdown": showdown,
        "boin_phase11_adaptive_trial": boin,
        "ada_immunogenicity_probe": ada,
    }
    digest = _sha256_canonical(payload)
    out = dict(payload)
    out["results_hash"] = digest
    out["elapsed_sec"] = elapsed

    out_path = ROOT / "results" / "oncovex9_ultra11_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nDONE in {elapsed}s | Sealed JSON: {out_path.relative_to(ROOT)} | SHA-256: {digest}", flush=True)


if __name__ == "__main__":
    main()
