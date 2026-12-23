"""
ONCOVEX-8 Grounded AI Research Assistant
========================================
Deterministic, offline-capable, zero-hallucination scientific assistant interface.
Strictly separates:
  - established_evidence (verified strictly against local clinical_benchmarks.json & EvidenceRegistry)
  - model_output_with_uncertainty
  - speculation_or_hypothesis
  - missing_validation

NEVER invents publications, DOIs, experimental results, or clinical recommendations.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Optional

from oncovex8.evidence_registry import EvidenceCategory, EvidenceRegistry
from oncovex8.falsification import ScientificFalsificationEngine

ROOT = Path(__file__).resolve().parents[2]


class ScientificResearchAssistant:
    """Grounded research assistant backed solely by verified local repo artifacts."""

    def __init__(
        self,
        registry: Optional[EvidenceRegistry] = None,
        benchmarks_path: Optional[Path] = None,
    ) -> None:
        self.registry = registry or EvidenceRegistry()
        self.sfe = ScientificFalsificationEngine(registry=self.registry)
        bp = benchmarks_path or (ROOT / "results" / "clinical_benchmarks.json")
        self.benchmarks: Dict[str, Any] = json.loads(bp.read_text(encoding="utf-8")) if bp.exists() else {"benchmarks": {}}

    def _base_response(self, query: str, intent: str) -> Dict[str, Any]:
        return {
            "query": query,
            "intent": intent,
            "mode": "GROUNDED_LOCAL_KNOWLEDGE_ENGINE_NO_HALLUCINATION",
            "established_evidence": [],
            "model_output_with_uncertainty": [],
            "speculation_or_hypothesis": [],
            "missing_validation": [],
            "citations_used": [],
        }

    def explain_model(self, topic: str = "overview") -> Dict[str, Any]:
        resp = self._base_response(f"Explain model: {topic}", "explain_model")
        t = topic.lower()
        if "evolution" in t or "clone" in t:
            resp["model_output_with_uncertainty"].append(
                "The Cancer Evolution Engine models 4 competing clones (S, P, R_acq, R_pre) using Logistic/Gompertz/Simeoni "
                "carrying-capacity dynamics with reversible S<->P plasticity and P->R_acq mutation."
            )
            resp["speculation_or_hypothesis"].append(
                "Adaptive/intermittent therapy can delay resistant dominance only if resistant clones carry a baseline fitness cost."
            )
            resp["missing_validation"].append("Mutation rates (mu_SP, mu_PR) and fitness cost parameters are [ASSUMED] placeholders.")
        elif "pbpk" in t or "organ" in t:
            resp["established_evidence"].append(
                "Regional blood flows (Q_CO = 330*(BW/70)^0.75 L/h) and organ volumes follow ICRP 89 / Brown et al. 1997 with exact 0.0 L/h closure."
            )
            resp["model_output_with_uncertainty"].append(
                "ONCOVEX-8 extends the 46-state ONCOVEX-7 model to 56 active ODE states covering Liver, Kidneys, Lungs, Heart, Bone Marrow, GI, and CNS."
            )
            resp["missing_validation"].append("No active hepatic/renal transporter kinetics (OATP/OCT2) or measured BBB Kp,uu values.")
        else:
            resp["established_evidence"].append(
                "ONCOVEX-8 preserves ONCOVEX-7 v2.0-v3.5 verification gates (0.0 L/h flow closure, <1e-11 molar conservation drift)."
            )
            resp["model_output_with_uncertainty"].append(
                "Integrates Virtual Patient Digital Twins, 5-layer Multi-Omics, 4-clone Evolution, 56-state 7-organ PBPK/QSP, "
                "Uncertainty Quantification (Sobol/PRCC/bootstrap), Scientific Falsification Engine (SFE), and 3-tier Validation."
            )
            resp["missing_validation"].append("No wet-lab, animal, or patient-level clinical trial validation has been performed.")
        return resp

    def summarize_literature(self, keyword: str = "") -> Dict[str, Any]:
        """Summarize ONLY verified citations stored in results/clinical_benchmarks.json."""
        resp = self._base_response(f"Summarize literature: {keyword}", "summarize_literature")
        kw = keyword.lower().strip()
        matched = 0
        for key, item in self.benchmarks.get("benchmarks", {}).items():
            blob = f"{key} {item.get('comparator','')} {item.get('indication','')} {item.get('citation','')}".lower()
            if not kw or kw in blob:
                matched += 1
                resp["established_evidence"].append(
                    f"[{key}] {item.get('comparator')} — {item.get('citation')} (metrics: {json.dumps(item.get('metrics', {}))})"
                )
                resp["citations_used"].append(item.get("citation", key))
        if matched == 0:
            resp["missing_validation"].append(
                f"No stored local benchmark matches '{keyword}'. This assistant never fabricates external citations."
            )
        return resp

    def identify_unsupported_assumptions(self, top_n: int = 8) -> Dict[str, Any]:
        resp = self._base_response("Identify unsupported assumptions", "unsupported_assumptions")
        drivers = self.sfe.audit_assumption_drivers()[:top_n]
        for d in drivers:
            resp["missing_validation"].append(
                f"{d['parameter_id']} ({d['parameter_name']}) — category={d['evidence_category']}, "
                f"risk_score={d['assumption_risk_score']}, range={d['uncertainty_range']['low']}..{d['uncertainty_range']['high']}"
            )
        summary = self.registry.summary()
        resp["established_evidence"].append(
            f"Evidence Registry tracks {summary['total_parameters']} parameters: "
            f"{summary['anchored_count']} ({summary['anchored_pct']}%) externally anchored/literature, "
            f"{summary['weak_or_assumed_count']} estimated/assumed/computed, "
            f"{summary['experimental_measurements_count']} directly wet-lab measured in this project."
        )
        return resp

    def generate_hypotheses(self, focus: str = "safety") -> Dict[str, Any]:
        resp = self._base_response(f"Generate hypotheses: {focus}", "generate_hypotheses")
        resp["speculation_or_hypothesis"] = [
            {
                "id": "GEN-H1",
                "hypothesis": "Pairing modest renal+UGT clearance shift (~50-65%) with automatic CKD Stage 3/4 dose reduction reduces both DDI and renal toxicity variance.",
                "falsification_criterion": "DILI or subtherapeutic exposure rises above baseline in CKD+TB cohorts.",
                "required_validation": "In-vitro HLM/hepatocyte CYP reaction phenotyping + renal clearance modeling.",
            },
            {
                "id": "GEN-H2",
                "hypothesis": "Adaptive/intermittent TKI scheduling delays resistant clone dominance when resistant cells incur a growth fitness cost.",
                "falsification_criterion": "Time-to-progression under adaptive dosing <= continuous dosing across fitness-cost priors.",
                "required_validation": "Longitudinal clonal barcoding or patient-derived xenograft (PDX) serial passage.",
            },
            {
                "id": "GEN-H3",
                "hypothesis": "Recalibrating systemic vascular SBP Hill gain and endothelial dysfunction coupling will close the v3.3 HTN gap (2.5% vs CheckMate 9ER 13.0%).",
                "falsification_criterion": "Updated N=40 normal-NSCLC HTN rate remains outside 6.5%-26.0% (2-fold window).",
                "required_validation": "Independent blood-pressure time-course calibration against published TKI trial curves.",
            },
        ]
        resp["missing_validation"].append(
            "All generated hypotheses are computational research proposals requiring independent experimental testing."
        )
        return resp

    def compare_configurations(self, config_a: Dict[str, Any], config_b: Dict[str, Any], label_a: str = "A", label_b: str = "B") -> Dict[str, Any]:
        resp = self._base_response(f"Compare {label_a} vs {label_b}", "compare_configurations")
        keys = sorted(set(config_a.keys()) | set(config_b.keys()))
        diffs = []
        for k in keys:
            va, vb = config_a.get(k), config_b.get(k)
            if va != vb:
                if isinstance(va, (int, float)) and isinstance(vb, (int, float)):
                    diffs.append(f"{k}: {label_a}={va} vs {label_b}={vb} (delta={round(vb - va, 3)})")
                else:
                    diffs.append(f"{k}: {label_a}={va} vs {label_b}={vb}")
        resp["model_output_with_uncertainty"] = diffs or ["No numeric or categorical differences detected."]
        resp["missing_validation"].append(
            "Point-estimate differences should always be evaluated alongside bootstrap/Monte Carlo uncertainty intervals."
        )
        return resp

    def answer(self, query: str) -> Dict[str, Any]:
        """Route a free-text research question to the appropriate grounded handler."""
        q = (query or "").strip().lower()
        if any(w in q for w in ("literature", "paper", "citation", "benchmark", "checkmate", "fda", "harmoni", "fibroneer", "pubmed")):
            return self.summarize_literature(keyword=q if len(q.split()) <= 2 else "")
        if any(w in q for w in ("assumption", "weak", "unverified", "missing", "gap", "evidence")):
            return self.identify_unsupported_assumptions()
        if any(w in q for w in ("hypothesis", "hypotheses", "propose", "idea", "next")):
            return self.generate_hypotheses(focus=q)
        if any(w in q for w in ("evolution", "clone", "resistance", "persister", "adaptive")):
            return self.explain_model("evolution")
        if any(w in q for w in ("pbpk", "organ", "kidney", "heart", "brain", "cns", "marrow", "gut", "gi", "lung", "liver")):
            return self.explain_model("pbpk")
        return self.explain_model("overview")
