#!/usr/bin/env python3
"""
ONCOVEX-9 v9.0.0 Top-Level CLI
==============================
Unified entry point for the zero-leak 66-state engine, quantum-inspired
drug-safety optimizer (classical CPU, NOT real QPU), and 6 safety sandboxes.

Examples:
  python3 run_oncovex9.py --run-all
  python3 run_oncovex9.py --verify
  python3 run_oncovex9.py --qaoa
  python3 run_oncovex9.py --status
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))


def main() -> None:
    parser = argparse.ArgumentParser(description="ONCOVEX-9 v9.4.0 Responsible QSP + Quantum-Inspired Sandbox CLI")
    parser.add_argument("--run-all", action="store_true", help="Run full ONCOVEX-9 verification, QAOA/SQA & 6 sandboxes")
    parser.add_argument("--phase05", action="store_true", help="Run Phase 0.5 ICH M3(R2) microdose & Pre-IND bridge")
    parser.add_argument("--ultra11", action="store_true", help="Run Ultra 1.1 (SQA 66-state showdown, BOIN, ADA & exact QASM)")
    parser.add_argument("--phase21", action="store_true", help="Run Phase 2.1 randomized 3-arm Project Optimus trial")
    parser.add_argument("--v94", action="store_true", help="Run v9.4 real FDA multi-molecule DDI LODO-CV, Bayesian fm_3A4 & C5-E16 66-state promotion")
    parser.add_argument("--phase30", action="store_true", help="Run v9.5.0 (C5-E16 crucible, Phase 3.0 N=664 & T4 calibration)")
    parser.add_argument("--verify", action="store_true", help="Run T1 zero-drug homeostasis & T4 fair FDA DDI checks")
    parser.add_argument("--qaoa", action="store_true", help="Run exact 8-qubit QAOA statevector simulation (CPU)")
    parser.add_argument("--status", action="store_true", help="Print sealed ONCOVEX-9 summary")
    args = parser.parse_args()

    if args.run_all:
        subprocess.run([sys.executable, str(ROOT / "scripts" / "run_oncovex9.py")], check=True)
    elif args.phase05:
        subprocess.run([sys.executable, str(ROOT / "scripts" / "run_phase05.py")], check=True)
    elif args.ultra11:
        subprocess.run([sys.executable, str(ROOT / "scripts" / "run_ultra11.py")], check=True)
    elif args.phase21:
        subprocess.run([sys.executable, str(ROOT / "scripts" / "run_phase21.py")], check=True)
    elif args.v94:
        subprocess.run([sys.executable, str(ROOT / "scripts" / "run_v94_external.py")], check=True)
    elif args.phase30:
        subprocess.run([sys.executable, str(ROOT / "scripts" / "run_phase30.py")], check=True)
    elif args.verify:
        from oncovex9.engine_v9 import verify_t1_zero_drug_homeostasis, verify_t4_fair_fda_ddi
        print(json.dumps({"T1": verify_t1_zero_drug_homeostasis(), "T4": verify_t4_fair_fda_ddi()}, indent=2))
    elif args.qaoa:
        from oncovex9.quantum_optimizer import run_exact_qaoa_8q
        print(json.dumps(run_exact_qaoa_8q(layers=2, seed=9), indent=2))
    else:
        p = ROOT / "results" / "oncovex9_v9_results.json"
        if not p.exists():
            print("No results/oncovex9_v9_results.json yet. Run: python3 run_oncovex9.py --run-all")
            return
        d = json.loads(p.read_text(encoding="utf-8"))
        q = d["quantum_inspired_engine"]["qaoa_8qubit_exact"]
        lg = d["sandboxes"]["sandbox_6_responsibility_ledger"]
        print(f"=== {d['model_version']} ===")
        print(f"Status: {d['status']} | Tier C: {d['tier_c_wet_lab_and_human_validation']}")
        print(f"T1 Homeostasis: {d['audit_fixes']['T1_zero_drug_homeostasis']['status']} (GI leak {d['audit_fixes']['T1_zero_drug_homeostasis']['v83_GI_leak_abs']} -> {d['audit_fixes']['T1_zero_drug_homeostasis']['v9_GI_leak_abs']})")
        print(f"T4 Fair FDA DDI: {d['audit_fixes']['T4_fair_fda_ddi_comparison']['status']} ({d['audit_fixes']['T4_fair_fda_ddi_comparison']['legacy_passed_2fold']}/{d['audit_fixes']['T4_fair_fda_ddi_comparison']['total_scenarios']} within 2-fold)")
        print(f"QAOA 8-Qubit (CPU sim): GS={q['ground_state']['bitstring']} ({q['amplification_factor_x']}x vs uniform) | OpenQASM 3.0 exported")
        print(f"Responsibility Ledger: {lg['passed']}/{lg['total']} PASSED")
        print(f"SHA-256: {d['results_hash']}")
        p94 = ROOT / "results" / "oncovex9_v94_external.json"
        if p94.exists():
            d94 = json.loads(p94.read_text(encoding="utf-8"))
            mm = d94["fda_lodo_cv_ddi"]["model_metrics"]["mechanistic_per_drug_cyp3a4"]
            cp = d94["cloud_champion_promotion"]
            print(f"v9.4 FDA LODO-CV: {mm['within_2fold_count']}/{mm['n_studies']} within 2x (AAFE {mm['aafe']}, log-RMSE {mm['log_rmse']})")
            print(f"v9.4 Cloud Champion: {cp['champion_id']} zero-leak PASS={cp['promoted_zero_leak_pass']} | DDI keto={cp['ddi_resilience_66state_ode']['ketoconazole_aucr']}x rif={cp['ddi_resilience_66state_ode']['rifampin_aucr']}x")
            print(f"v9.4 SHA-256: {d94['results_hash']}")
        p30 = ROOT / "results" / "oncovex9_phase30_results.json"
        if p30.exists():
            d30 = json.loads(p30.read_text(encoding="utf-8"))
            tr = d30["move2_phase30_powered_trial"]
            w = tr["selected_phase30_winner"]
            t4c = d30["move3_t4_fda_calibration"]["calibrated_cabo_ref"]
            print(f"v9.5 Phase 3.0 (N={tr['total_virtual_patients']}): winner={w} ({tr['arm_summaries'][w]['safe_win_pct']}%) | T4 cal GMFE={t4c['gmfe']} ({t4c['passed_2fold']}/4, LOSO {d30['move3_t4_fda_calibration']['loso_honest_cv']['passed_2fold']}/3)")
            print(f"v9.5 SHA-256: {d30['results_hash']}")


if __name__ == "__main__":
    main()
