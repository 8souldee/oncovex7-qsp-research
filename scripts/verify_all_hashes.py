#!/usr/bin/env python3
"""
Fast Repository Integrity Checker (< 1 second, zero ODE runtime)
================================================================
Verifies for CI and future researchers:
  1. Every sealed JSON SHA-256 digest matches its canonical payload.
  2. All 5 SVG animations parse as valid XML.
  3. docs/index.html and docs/dashboard.html are byte-identical.
  4. All internal Markdown links and HTML img src paths exist on disk.
  5. Core governance & handoff files exist (LICENSE, CITATION.cff, CHANGELOG.md, CONTRIBUTING.md).
"""

from __future__ import annotations

import hashlib
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def _sha256(obj: dict) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()


def check_json_hashes() -> list[str]:
    errs = []
    targets = [
        ("results/oncovex7_v2_results.json", {"results_hash", "verification_runtime"}),
        ("results/oncovex7_v21_lung_shield.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex7_v22_survivability_india.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex7_v3_validation.json", {"results_hash"}),
        ("results/oncovex7_v31_virtual_lab.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex7_v32_audit.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex7_v33_system.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex7_v34_chemistry.json", {"results_hash"}),
        ("docs/cloud_discoveries.json", {"results_hash", "elapsed_sec"}),
        ("results/cloud_discovery_latest.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex8_snapshot.json", {"results_hash"}),
        ("results/oncovex8_v81_audit.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex8_v82_upgrades.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex8_v83_whole_body.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex8_v84_clinical.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex8_v85_safety_sandbox.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex8_v86_math_reasoning.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex8_v87_virtual_trials.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex8_v88_homeostatic_lab.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex9_v9_results.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex9_phase05_results.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex9_ultra11_results.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex9_phase21_results.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex9_v94_external.json", {"results_hash", "elapsed_sec"}),
        ("results/oncovex9_phase30_results.json", {"results_hash", "elapsed_sec"}),
        ("v1_baseline/fibrovex_results_v1.json", {"results_hash"}),
    ]
    for rel, drop_keys in targets:
        p = ROOT / rel
        if not p.exists():
            errs.append(f"MISSING JSON: {rel}")
            continue
        data = json.loads(p.read_text(encoding="utf-8"))
        saved = data.get("results_hash")
        payload = {k: v for k, v in data.items() if k not in drop_keys}
        if _sha256(payload) != saved:
            errs.append(f"SHA-256 MISMATCH: {rel}")
    # Also ensure clinical_benchmarks.json & ONCOVEX-8 evidence registry parse cleanly
    json.loads((ROOT / "results" / "clinical_benchmarks.json").read_text(encoding="utf-8"))
    json.loads((ROOT / "results" / "oncovex8_evidence_registry.json").read_text(encoding="utf-8"))
    if not (ROOT / "results" / "oncovex8_evidence_registry.csv").exists():
        errs.append("MISSING CSV: results/oncovex8_evidence_registry.csv")
    # Ensure v1_baseline/oncovex7_results_v3.json parses cleanly (known cross-platform drift archive)
    json.loads((ROOT / "v1_baseline" / "oncovex7_results_v3.json").read_text(encoding="utf-8"))
    return errs


def check_svgs() -> list[str]:
    errs = []
    svgs = sorted((ROOT / "docs").glob("*.svg"))
    if len(svgs) < 5:
        errs.append(f"Expected >=5 SVGs in docs/, found {len(svgs)}")
    for s in svgs:
        try:
            ET.parse(s)
        except ET.ParseError as exc:
            errs.append(f"INVALID SVG XML {s.name}: {exc}")
    return errs


def check_pages_sync() -> list[str]:
    idx = (ROOT / "docs" / "index.html").read_bytes()
    dsh = (ROOT / "docs" / "dashboard.html").read_bytes()
    return [] if idx == dsh else ["DESYNC: docs/index.html != docs/dashboard.html"]


def check_markdown_links() -> list[str]:
    errs = []
    md_files = sorted(list(ROOT.glob("*.md")) + list((ROOT / "docs").glob("*.md")))
    link_re = re.compile(r'\[[^\]]+\]\(([^)#\s]+)(?:#[^)]*)?\)|src="([^"]+)"')
    for md in md_files:
        # Strip inline/display math blocks so [TGF-beta](t) is not mistaken for a link
        text = re.sub(r"\$\$[\s\S]*?\$\$|\$[^$\n]+\$", "", md.read_text(encoding="utf-8"))
        for m in link_re.finditer(text):
            target = m.group(1) or m.group(2)
            if not target or target.startswith(("http://", "https://", "mailto:", "data:")):
                continue
            resolved = (md.parent / target).resolve()
            if not resolved.exists():
                errs.append(f"BROKEN LINK in {md.relative_to(ROOT)}: {target}")
    return errs


def check_required_files() -> list[str]:
    req = ["README.md", "LICENSE", "CITATION.cff", "CHANGELOG.md", "CONTRIBUTING.md", "requirements.txt", "run_system.py"]
    return [f"MISSING FILE: {f}" for f in req if not (ROOT / f).exists()]


def main() -> None:
    all_errs: list[str] = []
    for name, fn in [
        ("JSON SHA-256 Digests", check_json_hashes),
        ("SVG XML Validity", check_svgs),
        ("GitHub Pages Sync", check_pages_sync),
        ("Internal Markdown Links", check_markdown_links),
        ("Required Handoff Files", check_required_files),
    ]:
        e = fn()
        print(f"  [{'PASS' if not e else 'FAIL'}] {name}")
        for msg in e:
            print(f"         -> {msg}")
        all_errs.extend(e)

    sbml_files = ("exports/oncovex8_conserved.xml", "exports/oncovex8_v83_12organ.xml")
    for sbml_rel in sbml_files:
        sbml = ROOT / sbml_rel
        if not sbml.exists():
            all_errs.append(f"MISSING SBML EXPORT: {sbml_rel}")
        else:
            try:
                ET.parse(sbml)
            except ET.ParseError as exc:
                all_errs.append(f"INVALID SBML XML ({sbml_rel}): {exc}")
    if all_errs:
        print(f"\nIntegrity check FAILED ({len(all_errs)} issue(s)).")
        sys.exit(1)
    n_svgs = len(list((ROOT / "docs").glob("*.svg")))
    print(f"\nALL INTEGRITY CHECKS PASSED (sealed SHA-256 digests, {n_svgs}/{n_svgs} SVGs, {len(sbml_files)}/{len(sbml_files)} SBML XMLs, links, sync, handoff files).")


if __name__ == "__main__":
    main()
