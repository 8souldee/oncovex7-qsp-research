"""Tests for ONCOVEX-8 Scientific Evidence Registry."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from oncovex8.evidence_registry import (  # noqa: E402
    EvidenceCategory,
    EvidenceEntry,
    EvidenceRegistry,
    ValidationStatus,
)


def test_evidence_registry_has_all_required_fields_and_categories():
    reg = EvidenceRegistry()
    entries = reg.all()
    assert len(entries) >= 40
    valid_cats = {c.value for c in EvidenceCategory}
    for e in entries:
        d = e.to_dict()
        for key in (
            "parameter_name", "mathematical_definition", "biological_interpretation",
            "numerical_value", "units", "scientific_source", "evidence_category",
            "uncertainty_range", "validation_status", "traceable_origin",
        ):
            assert key in d and d[key] not in (None, "")
        assert d["evidence_category"] in valid_cats
        assert e.uncertainty_low <= e.uncertainty_high


def test_evidence_registry_rejects_inverted_uncertainty_range():
    with pytest.raises(ValueError):
        EvidenceEntry(
            "BAD", "Bad param", "test", "x", "x", 1.0, "u", "src",
            EvidenceCategory.ASSUMED, 5.0, 2.0, "uniform",
            ValidationStatus.UNVALIDATED, "test",
        )


def test_evidence_registry_filters_and_honest_lab_count():
    reg = EvidenceRegistry()
    summary = reg.summary()
    assert summary["experimental_measurements_count"] == 0
    assert summary["weak_or_assumed_count"] > 0
    assumed = reg.filter(category=EvidenceCategory.ASSUMED)
    assert len(assumed) > 0
    assert all(e.evidence_category == EvidenceCategory.ASSUMED for e in assumed)


def test_evidence_registry_export_json_and_csv(tmp_path: Path):
    reg = EvidenceRegistry()
    jp = reg.export_json(tmp_path / "ev.json")
    cp = reg.export_csv(tmp_path / "ev.csv")
    data = json.loads(jp.read_text(encoding="utf-8"))
    assert data["summary"]["total_parameters"] == len(reg.all())
    assert cp.exists() and cp.stat().st_size > 500
