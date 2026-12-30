#!/usr/bin/env python3
"""
ONCOVEX-7 Unified System CLI
============================
Single entry point to inspect, verify, simulate a single virtual patient,
run the v3.3 calibrated benchmark, or evolve new candidates in Python!

Examples:
  python3 run_system.py --status
  python3 run_system.py --verify
  python3 run_system.py --patient --drug oncovex_x2 --lung ild --renal 0.25 --comed tb --auto-rx
  python3 run_system.py --discover --n 16
  python3 run_system.py --v33
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))


def cmd_status() -> None:
    print("=== ONCOVEX-7 UNIFIED QSP-PBPK SYSTEM STATUS ===")
    print("Status: IN-SILICO HYPOTHESIS GENERATOR (NOT a real or clinically proven drug)")
    print("Live Web Lab: https://8souldee.github.io/oncovex7-qsp-research/\n")
    for label, rel in [
        ("v2.0 8-Arm Trial", "results/oncovex7_v2_results.json"),
        ("v2.1 IL-6R Shield", "results/oncovex7_v21_lung_shield.json"),
        ("v2.2 India + TB", "results/oncovex7_v22_survivability_india.json"),
        ("v3.0 2-Fold Gate", "results/oncovex7_v3_validation.json"),
        ("v3.1 ONCOVEX-X", "results/oncovex7_v31_virtual_lab.json"),
        ("v3.2 Overdose Audit", "results/oncovex7_v32_audit.json"),
        ("v3.3 Unified System", "results/oncovex7_v33_system.json"),
        ("v3.4 Chemistry/Form", "results/oncovex7_v34_chemistry.json"),
        ("Cloud Hall of Fame", "docs/cloud_discoveries.json"),
    ]:
        p = ROOT / rel
        if p.exists():
            d = json.loads(p.read_text(encoding="utf-8"))
            h = str(d.get("results_hash", "n/a"))[:16]
            extra = ""
            if rel.endswith("cloud_discoveries.json"):
                top = d.get("top_candidates", [{}])[0]
                extra = f" | runs={d.get('total_runs')} | tested={d.get('total_candidates_tested')} | #1={top.get('id')} (dD={top.get('mean_end_d_change_pct')}%, minTGFb={top.get('min_TGFB')})"
            print(f"  [OK] {label:22s} | sha256={h}...{extra}")
        else:
            print(f"  [--] {label:22s} | not generated yet")


def cmd_patient(args: argparse.Namespace) -> None:
    import oncovex7_v33_system as v33

    drug = v33.DRUG_REGISTRY[args.drug]
    ild = args.lung == "ild"
    cov = {
        "BW": args.bw,
        "CYP3A4_base": 1.0,
        "CYP2D6_AS": args.cyp2d6,
        "I_3A4": 0.65 if args.comed == "azole" else 0.0,
        "IND_3A4": 3.5 if args.comed == "tb" else 1.0,
        "ADA_susceptible": 0.0,
        "ADA_cl_mult": 0.0,
        "k2_scale": 1.0,
        "pneu_sens": 2.15 if ild else 1.0,
        "IL6_base": 16.0 if ild else 6.0,
        "F_abs_gut": 0.86,
        "e_alv_base": 0.62 if ild else 0.85,
        "chemo_boost": 0.0,
        "fib_base": 1.15 if ild else 1.0,
        "renal_rel": args.renal,
    }
    res = v33.simulate_patient_v33(
        drug, cov,
        dose_a_mg=80.0 * args.dose,
        dose_b_mg_kg=3.0 * min(args.dose, 10.0),
        days=args.days,
        fvc0_ml=2650.0 if ild else 3250.0,
        adaptive_alt_hold=args.auto_rx,
        auto_ckd_dose=args.auto_rx,
    )
    print(json.dumps(res, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser(description="ONCOVEX-7 Unified QSP-PBPK System CLI")
    ap.add_argument("--status", action="store_true", help="Print sealed system & Cloud Hall-of-Fame status")
    ap.add_argument("--integrity", action="store_true", help="Verify all SHA-256 digests, SVG XML, links & Pages sync")
    ap.add_argument("--verify", action="store_true", help="Run full ASME V&V 40 pytest suite")
    ap.add_argument("--v33", action="store_true", help="Run full v3.3 calibrated benchmark")
    ap.add_argument("--discover", action="store_true", help="Run 46-state evolutionary discovery cycle")
    ap.add_argument("--n", type=int, default=16, help="Candidates for --discover")
    ap.add_argument("--patient", action="store_true", help="Simulate one virtual patient")
    ap.add_argument("--drug", choices=["legacy", "ox_tki", "oncovex_x", "oncovex_x2"], default="oncovex_x2")
    ap.add_argument("--lung", choices=["healthy", "ild"], default="ild")
    ap.add_argument("--renal", type=float, default=1.0, help="1.0 healthy, 0.50 CKD-3, 0.25 CKD-4")
    ap.add_argument("--comed", choices=["none", "tb", "azole"], default="none")
    ap.add_argument("--cyp2d6", type=float, default=1.0, help="0.0 PM, 0.5 IM, 1.0 NM, 2.0 UM")
    ap.add_argument("--dose", type=float, default=1.0, help="Dose multiplier (1.0 = 80 mg QD)")
    ap.add_argument("--bw", type=float, default=68.0, help="Body weight (kg)")
    ap.add_argument("--days", type=int, default=168)
    ap.add_argument("--auto-rx", action="store_true", help="Enable automatic CKD/ALT dosing rules")
    args = ap.parse_args()

    if args.integrity:
        sys.exit(subprocess.call([sys.executable, "scripts/verify_all_hashes.py"], cwd=ROOT))
    elif args.verify:
        sys.exit(subprocess.call([sys.executable, "-m", "pytest", "tests/", "-v"], cwd=ROOT))
    elif args.v33:
        sys.exit(subprocess.call([sys.executable, "scripts/run_v33_system.py"], cwd=ROOT))
    elif args.discover:
        sys.exit(subprocess.call([sys.executable, "scripts/run_cloud_discovery.py", "--n-candidates", str(args.n)], cwd=ROOT))
    elif args.patient:
        cmd_patient(args)
    else:
        cmd_status()


if __name__ == "__main__":
    main()
