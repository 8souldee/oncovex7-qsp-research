"""
ONCOVEX-8 Reproducibility & Experiment Tracking Module
======================================================
Provides version-controlled experiment configurations, deterministic seed tracking,
git commit provenance, experiment identifiers, and canonical SHA-256 exportable reports.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import uuid
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Optional

from oncovex8 import __platform__, __status__, __version__

ROOT = Path(__file__).resolve().parents[2]


def canonical_sha256(payload: Any) -> str:
    """Deterministic SHA-256 digest of any JSON-serializable payload."""
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":"), default=str).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def get_git_commit() -> str:
    """Return short git HEAD commit hash if available, else 'unknown'."""
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=ROOT,
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=3,
        ).strip()
        return out or "unknown"
    except Exception:
        return "unknown"


@dataclass
class ExperimentConfig:
    """Version-controlled, seed-tracked simulation configuration."""
    experiment_name: str
    random_seed: int = 20261223
    dataset_version: str = "oncovex8-anchors-2026.12"
    model_version: str = f"{__platform__}-v{__version__}"
    parameters: Dict[str, Any] = field(default_factory=dict)
    description: str = ""
    experiment_id: str = ""
    created_utc: str = ""
    git_commit: str = ""

    def __post_init__(self) -> None:
        if not self.created_utc:
            self.created_utc = datetime.now(timezone.utc).isoformat()
        if not self.git_commit:
            self.git_commit = get_git_commit()
        if not self.experiment_id:
            seed_blob = {
                "name": self.experiment_name,
                "seed": self.random_seed,
                "dataset_version": self.dataset_version,
                "model_version": self.model_version,
                "parameters": self.parameters,
            }
            digest = canonical_sha256(seed_blob)[:12]
            self.experiment_id = f"OX8-{digest}"

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


def generate_run_uid() -> str:
    """Generate a unique wall-clock run identifier (distinct from deterministic experiment_id)."""
    return str(uuid.uuid4())


def build_report(
    config: ExperimentConfig,
    results: Dict[str, Any],
    uncertainty_summary: Optional[Dict[str, Any]] = None,
    validation_summary: Optional[Dict[str, Any]] = None,
    limitations: Optional[list[str]] = None,
) -> Dict[str, Any]:
    """Assemble a canonical, self-contained, SHA-256-sealed simulation report."""
    body: Dict[str, Any] = {
        "platform": __platform__,
        "version": __version__,
        "status": __status__,
        "disclaimer": (
            "In-silico research and hypothesis-generation output only. Not clinical advice, "
            "not a validated medical device, and not evidence that hypothetical compounds are "
            "synthesized, approved, safe, or clinically effective."
        ),
        "config": config.to_dict(),
        "results": results,
    }
    if uncertainty_summary is not None:
        body["uncertainty"] = uncertainty_summary
    if validation_summary is not None:
        body["validation"] = validation_summary
    if limitations is not None:
        body["limitations"] = limitations
    body["results_hash"] = canonical_sha256(body)
    return body


def export_report(report: Dict[str, Any], out_path: Path) -> Path:
    """Write report JSON cleanly with parent directory creation."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2, default=str) + "\n", encoding="utf-8")
    return out_path
