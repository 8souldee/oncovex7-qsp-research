"""
ONCOVEX-8 Multi-Omics Research Module
=====================================
Modular representation across 5 omics layers:
  - Genomics      (EGFR, ALK, KRAS, TP53, MET, BRAF, STK11, KEAP1, ERBB2, TMB, MSI)
  - Transcriptomics (pathway z-scores)
  - Proteomics    (PD-L1, sIL-6, TGF-beta1, VEGF-A, c-MET, CRP, CXCL9/10, KL-6)
  - Epigenomics   (methylation & chromatin accessibility scores)
  - Metabolomics  (lactate, kyn/trp ratio, glutamine, adenosine, ROS, glucose uptake)

IMPORTANT SCIENTIFIC SAFEGUARDS:
  - Does NOT fabricate biological datasets.
  - Synthetic profiles are explicitly tagged is_synthetic=True.
  - External CSV ingestion validates schema and reports missing/invalid values.
  - All mechanistic links are marked ASSUMED / hypothesis-generating unless externally validated.
"""

from __future__ import annotations

import csv
import math
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np
from scipy.stats import spearmanr

from oncovex8.virtual_patient import VirtualPatient


CORE_BIOMARKERS = ("EGFR", "ALK", "KRAS", "TP53", "MET", "PD-L1", "STK11", "KEAP1", "BRAF", "ERBB2")


@dataclass
class MultiOmicsProfile:
    sample_id: str
    is_synthetic: bool = True
    dataset_source: str = "SYNTHETIC_VIRTUAL_PATIENT_GENERATOR"
    genomics: Dict[str, Any] = field(default_factory=dict)
    transcriptomics: Dict[str, float] = field(default_factory=dict)
    proteomics: Dict[str, float] = field(default_factory=dict)
    epigenomics: Dict[str, float] = field(default_factory=dict)
    metabolomics: Dict[str, float] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


def build_synthetic_omics_from_patient(vp: VirtualPatient, seed: int = 0) -> MultiOmicsProfile:
    """
    Generate a consistent *synthetic* 5-layer multi-omics profile from a VirtualPatient.
    Explicitly flagged is_synthetic=True (NOT real patient data!).
    """
    rng = np.random.default_rng(seed + abs(hash(vp.patient_id)) % 100000)
    g = vp.genomics
    sig = vp.signalling
    imm = vp.immune
    org = vp.organs

    genomics = {
        "EGFR": "MUT" if g.egfr_mut else "WT",
        "ALK": "FUSION" if g.alk_fusion else "WT",
        "KRAS": "MUT" if g.kras_mut else "WT",
        "TP53": "MUT" if g.tp53_mut else "WT",
        "MET": "AMP" if g.met_amp else "WT",
        "STK11": "MUT" if g.stk11_mut else "WT",
        "KEAP1": "MUT" if g.keap1_mut else "WT",
        "BRAF": "MUT" if g.braf_mut else "WT",
        "ERBB2": "WT",
        "TMB_mut_Mb": g.tmb_mut_mb,
        "MSI": "MSI-H" if g.msi_high else "MSS",
    }

    cold_penalty = -0.8 if (g.stk11_mut or g.keap1_mut) else 0.0
    transcriptomics = {
        "VEGFR2_ANGIO_z": round(float((sig.vegfr2_activity - 1.0) * 2.0 + rng.normal(0, 0.25)), 3),
        "MET_SIGNAL_z": round(float((sig.met_activity - 1.0) * 2.0 + (1.4 if g.met_amp else 0.0) + rng.normal(0, 0.25)), 3),
        "IFNG_T_CELL_z": round(float((imm.pdl1_tps_pct - 40.0) / 35.0 + cold_penalty + rng.normal(0, 0.30)), 3),
        "TGFB_STROMA_z": round(float((sig.tgfb_baseline - 1.0) * 2.5 + rng.normal(0, 0.25)), 3),
        "EMT_SCORE_z": round(float(0.4 * sig.axl_activity + 0.5 * (sig.tgfb_baseline - 1.0) + rng.normal(0, 0.30)), 3),
        "HYPOXIA_z": round(float((vp.tumour.baseline_hypoxia - 0.35) * 4.0 + rng.normal(0, 0.25)), 3),
        "PROLIFERATION_z": round(float((0.5 if g.tp53_mut else -0.1) + (0.4 if g.kras_mut else 0.0) + rng.normal(0, 0.35)), 3),
    }

    proteomics = {
        "PD_L1_TPS_pct": imm.pdl1_tps_pct,
        "sIL6_pg_mL": imm.il6_base_pg_ml,
        "TGFb1_rel": sig.tgfb_baseline,
        "VEGF_A_pg_mL": round(float(np.clip(80.0 * sig.vegfr2_activity + rng.normal(0, 12.0), 15.0, 450.0)), 1),
        "c_MET_rel": round(float(np.clip(sig.met_activity * (1.8 if g.met_amp else 1.0), 0.3, 4.5)), 3),
        "CRP_mg_L": round(float(np.clip(0.9 * imm.il6_base_pg_ml + rng.normal(0, 2.0), 0.5, 120.0)), 1),
        "CXCL9_rel": round(float(np.clip(1.0 + 0.45 * transcriptomics["IFNG_T_CELL_z"], 0.15, 3.5)), 3),
        "KL6_U_mL": round(float(np.clip((780.0 if org.is_ild_comorbid else 280.0) + rng.normal(0, 65.0), 120.0, 2500.0)), 1),
    }

    epigenomics = {
        "CDKN2A_methyl": round(float(np.clip(0.35 + rng.normal(0, 0.15), 0.0, 1.0)), 3),
        "MLH1_methyl": round(float(np.clip(0.75 if g.msi_high else 0.12 + rng.normal(0, 0.05), 0.0, 1.0)), 3),
        "PDL1_promoter_methyl": round(float(np.clip(0.70 - 0.005 * imm.pdl1_tps_pct + rng.normal(0, 0.08), 0.0, 1.0)), 3),
        "RASSF1A_methyl": round(float(np.clip(0.42 + rng.normal(0, 0.16), 0.0, 1.0)), 3),
        "HOXA_EMT_access": round(float(np.clip(0.45 + 0.15 * transcriptomics["EMT_SCORE_z"], 0.0, 1.0)), 3),
        "global_hypomethyl_idx": round(float(np.clip(0.50 + rng.normal(0, 0.12), 0.0, 1.0)), 3),
    }

    metabolomics = {
        "lactate_mM": round(float(np.clip(2.2 + 2.5 * vp.tumour.baseline_hypoxia + rng.normal(0, 0.35), 0.6, 12.0)), 2),
        "kyn_trp_ratio": round(float(np.clip(0.045 + 0.015 * max(0.0, transcriptomics["IFNG_T_CELL_z"]) + rng.normal(0, 0.008), 0.01, 0.25)), 4),
        "glutamine_mM": round(float(np.clip(0.58 - 0.10 * transcriptomics["PROLIFERATION_z"] + rng.normal(0, 0.06), 0.15, 1.2)), 3),
        "adenosine_idx": round(float(np.clip(1.0 + 0.6 * vp.tumour.baseline_hypoxia + rng.normal(0, 0.15), 0.3, 3.0)), 3),
        "ROS_idx": round(float(np.clip(1.0 + (0.25 if org.is_ild_comorbid else 0.0) + rng.normal(0, 0.15), 0.4, 3.0)), 3),
        "glucose_uptake_rel": round(float(np.clip(1.0 + 0.4 * vp.tumour.baseline_hypoxia + (0.2 if g.kras_mut else 0.0), 0.4, 3.0)), 3),
    }

    return MultiOmicsProfile(
        sample_id=vp.patient_id,
        is_synthetic=True,
        dataset_source="SYNTHETIC_VIRTUAL_PATIENT_GENERATOR",
        genomics=genomics,
        transcriptomics=transcriptomics,
        proteomics=proteomics,
        epigenomics=epigenomics,
        metabolomics=metabolomics,
    )


def compute_omics_modulators(profile: MultiOmicsProfile) -> Dict[str, Any]:
    """
    Transparent, hypothesis-generating mapping from multi-omics features to
    simulated QSP/evolution modifiers. Every rule carries an explicit evidence tag.
    """
    g = profile.genomics
    p = profile.proteomics
    t = profile.transcriptomics
    m = profile.metabolomics

    tki_sens = 1.0
    imm_sens = 1.0
    resistance_pressure = 1.0
    drivers: List[Dict[str, Any]] = []

    if g.get("MET") in ("AMP", "EXON14", True):
        tki_sens *= 1.30
        drivers.append({"marker": "MET", "effect": "tki_sens x1.30", "evidence": "ASSUMED_DIRECTION_FROM_LITERATURE"})
    if g.get("EGFR") in ("MUT", True):
        resistance_pressure *= 1.20
        drivers.append({"marker": "EGFR", "effect": "bypass_resistance_pressure x1.20", "evidence": "ASSUMED"})
    if g.get("KRAS") in ("MUT", True):
        resistance_pressure *= 1.25
        tki_sens *= 0.90
        drivers.append({"marker": "KRAS", "effect": "resistance_pressure x1.25, tki_sens x0.90", "evidence": "ASSUMED"})
    if g.get("TP53") in ("MUT", True):
        resistance_pressure *= 1.15
        drivers.append({"marker": "TP53", "effect": "genomic_instability_mu x1.15", "evidence": "ASSUMED"})
    if g.get("STK11") in ("MUT", True) or g.get("KEAP1") in ("MUT", True):
        imm_sens *= 0.78
        drivers.append({"marker": "STK11/KEAP1", "effect": "imm_sens x0.78 (immune-cold)", "evidence": "ASSUMED_DIRECTION_FROM_LITERATURE"})
    if g.get("ALK") in ("FUSION", True):
        drivers.append({"marker": "ALK", "effect": "distinct_fusion_biology_note (model not ALK-specific)", "evidence": "FLAGGED_SCOPE_LIMIT"})

    pdl1 = float(p.get("PD_L1_TPS_pct", 35.0))
    pdl1_mult = float(np.clip(1.0 + 0.35 * ((pdl1 - 50.0) / 50.0), 0.70, 1.35))
    imm_sens *= pdl1_mult
    drivers.append({"marker": "PD-L1", "effect": f"imm_sens x{pdl1_mult:.2f} (TPS={pdl1}%)", "evidence": "ASSUMED_SLOPE"})

    tmb = float(g.get("TMB_mut_Mb", 8.0))
    if tmb >= 10.0 or g.get("MSI") == "MSI-H":
        imm_sens *= 1.15
        drivers.append({"marker": "TMB/MSI", "effect": "imm_sens x1.15", "evidence": "ASSUMED"})

    kyn_trp = float(m.get("kyn_trp_ratio", 0.045))
    if kyn_trp > 0.07:
        imm_sens *= 0.90
        drivers.append({"marker": "kyn_trp_ratio", "effect": "imm_sens x0.90 (IDO-like suppression)", "evidence": "ASSUMED"})

    if float(t.get("EMT_SCORE_z", 0.0)) > 1.0:
        resistance_pressure *= 1.20
        drivers.append({"marker": "EMT_SCORE_z", "effect": "persister_transition x1.20", "evidence": "ASSUMED"})

    return {
        "sample_id": profile.sample_id,
        "is_synthetic": profile.is_synthetic,
        "tki_sensitivity_mult": round(float(np.clip(tki_sens, 0.5, 2.0)), 3),
        "immune_sensitivity_mult": round(float(np.clip(imm_sens, 0.4, 2.0)), 3),
        "resistance_pressure_mult": round(float(np.clip(resistance_pressure, 0.6, 2.2)), 3),
        "active_marker_drivers": drivers,
        "validation_status": "HYPOTHESIS_ONLY_NOT_CLINICALLY_VALIDATED",
    }


def validate_external_omics_record(row: Dict[str, Any]) -> Dict[str, Any]:
    """Validate a single imported public-dataset omics record (e.g., TCGA/CPTAC/DepMap CSV row)."""
    errors: List[str] = []
    warnings: List[str] = []

    sid = str(row.get("sample_id", "")).strip()
    if not sid:
        errors.append("missing sample_id")

    for num_col, lo, hi in [
        ("PD_L1_TPS_pct", 0.0, 100.0),
        ("TMB_mut_Mb", 0.0, 500.0),
        ("sIL6_pg_mL", 0.0, 5000.0),
    ]:
        val = row.get(num_col)
        if val is None or str(val).strip() == "":
            warnings.append(f"missing {num_col}")
            continue
        try:
            fv = float(val)
            if math.isnan(fv) or not (lo <= fv <= hi):
                errors.append(f"out_of_range {num_col}={fv} (expected [{lo}, {hi}])")
        except ValueError:
            errors.append(f"non_numeric {num_col}={val!r}")

    return {"valid": len(errors) == 0, "errors": errors, "warnings": warnings, "sample_id": sid}


def load_public_omics_csv(csv_path: Path, dataset_source: str) -> Dict[str, Any]:
    """
    Load researcher-supplied public dataset CSV with strict validation.
    Never fabricates missing values or silently drops invalid rows.
    """
    if not csv_path.exists():
        raise FileNotFoundError(f"Omics dataset file not found: {csv_path}")
    valid_profiles: List[MultiOmicsProfile] = []
    rejected_rows: List[Dict[str, Any]] = []
    with csv_path.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for idx, row in enumerate(reader, start=1):
            check = validate_external_omics_record(row)
            if not check["valid"]:
                rejected_rows.append({"row": idx, **check})
                continue
            valid_profiles.append(
                MultiOmicsProfile(
                    sample_id=check["sample_id"],
                    is_synthetic=False,
                    dataset_source=dataset_source,
                    genomics={k: row[k] for k in CORE_BIOMARKERS if k in row and row[k] != ""},
                    proteomics={
                        k: float(row[k])
                        for k in ("PD_L1_TPS_pct", "sIL6_pg_mL", "CRP_mg_L")
                        if k in row and str(row[k]).strip() != ""
                    },
                )
            )
    return {
        "dataset_source": dataset_source,
        "loaded_count": len(valid_profiles),
        "rejected_count": len(rejected_rows),
        "rejected_rows": rejected_rows,
        "profiles": valid_profiles,
    }


def _benjamini_hochberg(pvals: List[float]) -> List[float]:
    m = len(pvals)
    if m == 0:
        return []
    order = np.argsort(pvals)
    adj = np.empty(m, dtype=float)
    prev = 1.0
    for i in range(m - 1, -1, -1):
        idx = order[i]
        val = min(prev, pvals[idx] * m / (i + 1))
        adj[idx] = val
        prev = val
    return [float(x) for x in adj]


def correlate_markers_with_outcomes(
    marker_matrix: Dict[str, List[float]],
    outcome: List[float],
    outcome_name: str,
) -> List[Dict[str, Any]]:
    """Exploratory Spearman correlation with Benjamini-Hochberg FDR correction."""
    y = np.asarray(outcome, dtype=float)
    rows: List[Dict[str, Any]] = []
    pvals: List[float] = []
    for name, vals in marker_matrix.items():
        x = np.asarray(vals, dtype=float)
        if len(x) != len(y) or len(x) < 4 or np.std(x) == 0 or np.std(y) == 0:
            continue
        rho, p = spearmanr(x, y)
        if math.isnan(rho) or math.isnan(p):
            continue
        rows.append({"marker": name, "outcome": outcome_name, "spearman_rho": round(float(rho), 4), "p_raw": float(p)})
        pvals.append(float(p))

    qvals = _benjamini_hochberg(pvals)
    for r, q in zip(rows, qvals):
        r["fdr_q"] = round(q, 5)
        r["p_raw"] = round(r["p_raw"], 5)
        r["classification"] = "HYPOTHESIS_GENERATING_NOT_VALIDATED_BIOMARKER"

    rows.sort(key=lambda r: abs(r["spearman_rho"]), reverse=True)
    return rows
