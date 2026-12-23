#!/usr/bin/env python3
"""
ONCOVEX-8 Unified Command-Line Interface
========================================
Research and hypothesis-generation CLI for ONCOVEX-8 (preserves run_system.py for ONCOVEX-7).

Examples:
  python3 run_oncovex8.py --status
  python3 run_oncovex8.py --validate
  python3 run_oncovex8.py --falsify
  python3 run_oncovex8.py --evidence
  python3 run_oncovex8.py --evolution
  python3 run_oncovex8.py --uq --n-samples 24
  python3 run_oncovex8.py --ask "What are the unsupported assumptions?"
  python3 run_oncovex8.py --snapshot
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

from oncovex8 import __platform__, __status__, __version__
from oncovex8.ai_assistant import ScientificResearchAssistant
from oncovex8.cancer_evolution import compare_treatment_strategies
from oncovex8.engine import run_oncovex8_snapshot
from oncovex8.evidence_registry import EvidenceRegistry
from oncovex8.falsification import ScientificFalsificationEngine
from oncovex8.reproducibility import export_report
from oncovex8.uncertainty import run_monte_carlo_uq
from oncovex8.validation import run_validation_dashboard


def main() -> None:
    ap = argparse.ArgumentParser(description="ONCOVEX-8 Multi-Omics Cancer Digital Twin CLI")
    ap.add_argument("--status", action="store_true", help="Print ONCOVEX-8 platform status")
    ap.add_argument("--validate", action="store_true", help="Run 3-tier Independent Validation Framework")
    ap.add_argument("--falsify", action="store_true", help="Run Scientific Falsification Engine (SFE)")
    ap.add_argument("--evidence", action="store_true", help="Print Scientific Evidence Registry summary")
    ap.add_argument("--evolution", action="store_true", help="Compare 4-clone tumour evolution strategies")
    ap.add_argument("--uq", action="store_true", help="Run Sobol/PRCC Uncertainty Quantification")
    ap.add_argument("--n-samples", type=int, default=16, help="UQ sample count (default: 16)")
    ap.add_argument("--drug", choices=["legacy", "ox_tki", "oncovex_x", "oncovex_x2"], default="oncovex_x2")
    ap.add_argument("--ask", type=str, default=None, help="Query the grounded AI Research Assistant")
    ap.add_argument("--snapshot", action="store_true", help="Generate results/oncovex8_snapshot.json & evidence exports")
    args = ap.parse_args()

    if args.validate:
        print(json.dumps(run_validation_dashboard(), indent=2))
    elif args.falsify:
        print(json.dumps(ScientificFalsificationEngine().generate_full_report(drug_key=args.drug), indent=2))
    elif args.evidence:
        print(json.dumps(EvidenceRegistry().summary(), indent=2))
    elif args.evolution:
        res = compare_treatment_strategies(days=360)
        print(json.dumps(res["summary"], indent=2))
    elif args.uq:
        print(json.dumps(run_monte_carlo_uq(drug_key=args.drug, n_samples=args.n_samples), indent=2))
    elif args.ask is not None:
        print(json.dumps(ScientificResearchAssistant().answer(args.ask), indent=2))
    elif args.snapshot:
        print(f"Generating ONCOVEX-8 snapshot (n_uq={args.n_samples})...", flush=True)
        report = run_oncovex8_snapshot(n_cohort=10, n_uq_samples=args.n_samples, days=168)
        out_json = export_report(report, ROOT / "results" / "oncovex8_snapshot.json")
        reg = EvidenceRegistry()
        reg.export_json(ROOT / "results" / "oncovex8_evidence_registry.json")
        reg.export_csv(ROOT / "results" / "oncovex8_evidence_registry.csv")
        print(f"Saved: {out_json}")
        print(f"SHA-256: {report['results_hash']}")
    else:
        print(f"=== {__platform__} v{__version__} ===")
        print(f"Status: {__status__}")
        print("Scope : Research & hypothesis-generation platform (NOT clinical advice)")
        reg = EvidenceRegistry().summary()
        print(f"Evidence Registry: {reg['total_parameters']} params ({reg['anchored_pct']}% externally anchored, {reg['experimental_measurements_count']} locally lab-measured)")
        snap = ROOT / "results" / "oncovex8_snapshot.json"
        if snap.exists():
            d = json.loads(snap.read_text(encoding="utf-8"))
            print(f"Latest Snapshot  : {d.get('config', {}).get('experiment_id')} | sha256={str(d.get('results_hash',''))[:16]}...")
        else:
            print("Latest Snapshot  : not generated yet (run: python3 run_oncovex8.py --snapshot)")


if __name__ == "__main__":
    main()
