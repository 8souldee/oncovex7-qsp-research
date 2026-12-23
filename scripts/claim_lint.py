#!/usr/bin/env python3
"""
Epistemic Claim Linter (ONCOVEX-8 v8.2)
=======================================
Scans top-level ONCOVEX-8 documentation for unhedged clinical/marketing hype
phrases (e.g., "clinically proven", "guaranteed safe", "eliminates all risk",
"cures cancer") outside explicit negation/disclaimer lines.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

TARGET_DOCS = [
    "ARCHITECTURE.md",
    "MATHEMATICAL_FRAMEWORK.md",
    "BIOLOGICAL_ASSUMPTIONS.md",
    "DATA_SOURCES.md",
    "VALIDATION_REPORT.md",
    "LIMITATIONS.md",
    "SCIENTIFIC_AUDIT_V81.md",
]

BANNED_PATTERNS = [
    (re.compile(r"\bclinically\s+proven\b", re.I), "clinically proven"),
    (re.compile(r"\bguaranteed\s+(?:safe|effective|cure)\b", re.I), "guaranteed safe/effective/cure"),
    (re.compile(r"\beliminates?\s+all\s+(?:risk|toxicity)\b", re.I), "eliminates all risk/toxicity"),
    (re.compile(r"\bcures?\s+(?:cancer|tumou?rs?)\b", re.I), "cures cancer/tumour"),
    (re.compile(r"\bfda[- ]approved\s+oncovex\b", re.I), "FDA-approved ONCOVEX"),
]

NEGATION_CTX = re.compile(
    r"\b(?:not|no|never|without|does not|is not|nor|cannot|impossible|avoid|flag|warn|banned)\b",
    re.I,
)


def main() -> None:
    issues = []
    for name in TARGET_DOCS:
        p = ROOT / name
        if not p.exists():
            continue
        for lineno, line in enumerate(p.read_text(encoding="utf-8").splitlines(), start=1):
            for pat, label in BANNED_PATTERNS:
                if pat.search(line) and not NEGATION_CTX.search(line):
                    issues.append(f"{name}:{lineno}: unhedged phrase '{label}' -> {line.strip()[:100]}")

    if issues:
        print("CLAIM LINT FAILED:")
        for i in issues:
            print("  -", i)
        sys.exit(1)
    print(f"CLAIM LINT PASSED ({len(TARGET_DOCS)} ONCOVEX-8 docs scanned, 0 unhedged hype claims).")


if __name__ == "__main__":
    main()
