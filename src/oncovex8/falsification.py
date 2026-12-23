"""
ONCOVEX-8 Scientific Falsification Engine (SFE)
===============================================
Adversarial module designed to challenge ONCOVEX-8's own predictions instead of
optimizing solely for positive or successful simulation outcomes.

Capabilities:
  1. Assumption Driver Audit: ranks which [ASSUMED] / [ESTIMATED] parameters drive outcomes.
  2. Contradictory Parameter Search: finds plausible perturbations that overturn predicted wins.
  3. Evidence Discrepancy Check: flags every mismatch against real published clinical benchmarks.
  4. Evidence Gap Audit: lists model components lacking experimental/clinical measurements.
  5. Failed Hypothesis Registry: permanently records falsified hypotheses so researchers learn from failures.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional

import oncovex7_v33_system as v33

from oncovex8.evidence_registry import EvidenceCategory, EvidenceRegistry
from oncovex8.multi_organ_pbpk import simulate_patient_v8


@dataclass
class HypothesisRecord:
    hypothesis_id: str
    statement: str
    predicted_outcome: str
    falsification_criterion: str
    status: str                  # "FALSIFIED" | "SUPPORTED_IN_SILICO" | "INCONCLUSIVE" | "UNTESTED"
    evidence_observed: str
    root_cause_or_lesson: str
    recorded_date: str = field(default_factory=lambda: datetime.now(timezone.utc).strftime("%Y-%m-%d"))

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


def _seed_historical_hypotheses() -> List[HypothesisRecord]:
    """Seed real failed / falsified hypotheses documented during ONCOVEX-7 v2.0 -> v3.3 audits."""
    return [
        HypothesisRecord(
            hypothesis_id="HYP-001",
            statement="ONCOVEX-X pan-TGF-beta blockade (0.55) safely prevents lung scarring without systemic toxicity.",
            predicted_outcome="min_t(TGF-beta) >= 0.40 in >= 90% of virtual patients.",
            falsification_criterion="min_t(TGF-beta) < 0.40 in any substantial cohort fraction.",
            status="FALSIFIED",
            evidence_observed="v3.2 trough audit showed min_TGFB = 0.378 (<0.40) in 100% of patients (STRICT Win = 0.0%).",
            root_cause_or_lesson="v3.1 mistakenly logged peak_TGFB (t=0 initial value = 1.000) instead of trough. Matches real-world pan-TGF-beta valve/bleeding/autoimmunity risks (PMC12061708, PMC4575352).",
        ),
        HypothesisRecord(
            hypothesis_id="HYP-002",
            statement="IL-6R shield prevents severe lung injury (DIILD/ARDS) across all drug dose escalations.",
            predicted_outcome="PNEU index remains < 2.2 even at 5x-50x overdose.",
            falsification_criterion="PNEU >= 2.2 or alveolar collapse at super-therapeutic exposure.",
            status="FALSIFIED",
            evidence_observed="v3.2 uncapped overdose run gave PNEU=2.802 at 5x, 5.471 at 10x, 10.000 at 50x.",
            root_cause_or_lesson="Direct chemical oxidative cytotoxicity is unshieldable by anti-IL-6R; v3.1 capped lung toxicity artificially.",
        ),
        HypothesisRecord(
            hypothesis_id="HYP-003",
            statement="v2.0-v3.1 hypertension model reproduces Grade 3+ HTN events (SBP >= 160 mmHg).",
            predicted_outcome="Gr 3+ HTN matches ~13.0% CheckMate 9ER benchmark.",
            falsification_criterion="Mathematical impossibility of reaching SBP >= 160 mmHg.",
            status="FALSIFIED",
            evidence_observed="Legacy cap was 122 + 34 = 156.0 mmHg maximum — Gr 3+ HTN could never trigger.",
            root_cause_or_lesson="Hard asymptote caps can silently suppress severe adverse event flags; fixed in v3.2/v3.3/v8.",
        ),
        HypothesisRecord(
            hypothesis_id="HYP-004",
            statement="Shifting TKI clearance to 60% renal+UGT is toxicity-neutral across kidney disease stages.",
            predicted_outcome="No clinically meaningful ALT/exposure rise in CKD Stage 4.",
            falsification_criterion="ALT rise > 15% when eGFR drops to 25% of normal.",
            status="FALSIFIED",
            evidence_observed="CKD Stage 4 raised ONCOVEX-X ALT by +30.1% (109.4 -> 142.3 U/L) vs +2.6% for Legacy.",
            root_cause_or_lesson="Solving CYP3A4 DDI traps transfers exposure vulnerability to renal impairment; requires auto-CKD dose reduction.",
        ),
        HypothesisRecord(
            hypothesis_id="HYP-005",
            statement="v3.3 recalibrated SBP Hill gain (36.0) accurately predicts CheckMate 9ER Gr 3+ HTN (13.0%).",
            predicted_outcome="Real N=40 normal-NSCLC Gr 3+ HTN falls within 2-fold (6.5%-26.0%).",
            falsification_criterion="Gr 3+ HTN < 6.5% or > 26.0% in normal-NSCLC cohort.",
            status="FALSIFIED",
            evidence_observed="v3.3 N=40 normal-NSCLC run produced 2.5% Gr 3+ HTN (fold error 0.19 vs 13.0% observed).",
            root_cause_or_lesson="Over-correction when lowering SBP gain from 44 -> 36; vascular toxicity model needs independent BP calibration.",
        ),
        HypothesisRecord(
            hypothesis_id="HYP-006",
            statement="High virtual ORR (81.2%) in ONCOVEX-X2 proves superior real-world efficacy over standard of care.",
            predicted_outcome="Real clinical trials match ~81% ORR.",
            falsification_criterion="Absence of synthesized molecule, wet-lab potency, or clinical trial data.",
            status="INCONCLUSIVE",
            evidence_observed="No wet-lab, animal, or human data exist for ONCOVEX-X2; tumor kill constants are [ASSUMED] and CheckMate 9ER observed 55.7%.",
            root_cause_or_lesson="In-silico ORR is a hypothesis-generation readout conditioned on assumed kill kinetics, never proof of clinical efficacy.",
        ),
    ]


class HypothesisLedger:
    """Append-only registry of tested and falsified scientific hypotheses."""

    def __init__(self, initial: Optional[List[HypothesisRecord]] = None) -> None:
        self._records: List[HypothesisRecord] = list(
            initial if initial is not None else _seed_historical_hypotheses()
        )

    def add(self, record: HypothesisRecord) -> None:
        if any(r.hypothesis_id == record.hypothesis_id for r in self._records):
            raise ValueError(f"Duplicate hypothesis_id '{record.hypothesis_id}'")
        self._records.append(record)

    def all(self) -> List[HypothesisRecord]:
        return list(self._records)

    def falsified(self) -> List[HypothesisRecord]:
        return [r for r in self._records if r.status == "FALSIFIED"]

    def summary(self) -> Dict[str, Any]:
        counts: Dict[str, int] = {}
        for r in self._records:
            counts[r.status] = counts.get(r.status, 0) + 1
        return {
            "total_hypotheses": len(self._records),
            "by_status": counts,
            "records": [r.to_dict() for r in self._records],
        }


class ScientificFalsificationEngine:
    """Challenges ONCOVEX-8 model predictions using evidence strength, contradictions & benchmarks."""

    def __init__(self, registry: Optional[EvidenceRegistry] = None, ledger: Optional[HypothesisLedger] = None) -> None:
        self.registry = registry or EvidenceRegistry()
        self.ledger = ledger or HypothesisLedger()

    def audit_assumption_drivers(
        self,
        sensitivity_ranking: Optional[List[Dict[str, Any]]] = None,
    ) -> List[Dict[str, Any]]:
        """
        Rank parameters by Assumption Risk = |sensitivity| * (1 - evidence_strength),
        identifying which unverified assumptions most heavily drive predicted outcomes.
        """
        sens_map: Dict[str, float] = {}
        if sensitivity_ranking:
            for item in sensitivity_ranking:
                val = item.get("prcc") if item.get("prcc") is not None else item.get("spearman_rho", 0.0)
                sens_map[item["parameter"]] = abs(float(val or 0.0))

        # Map simulation covariate names to EvidenceRegistry IDs
        alias_map = {
            "k2_scale": "TUM_KKILL_TKI",
            "CYP3A4_base": "DDI_IL6_CYP3A4_EMAX",
            "CYP2D6_AS": "PGX_CENTRAL_IN_NONNM",
            "F_abs_gut": "PK_A_F_ABS",
            "IL6_base": "DDI_IL6_CYP3A4_EMAX",
            "pneu_sens": "TOX_PNEU_META",
            "renal_rel": "PK_A_FM_REN_X2",
            "BW": "PHYS_Q_CO_70",
        }

        drivers: List[Dict[str, Any]] = []
        for entry in self.registry.all():
            if entry.evidence_category in (
                EvidenceCategory.ASSUMED,
                EvidenceCategory.ESTIMATED,
                EvidenceCategory.COMPUTATIONALLY_GENERATED,
            ):
                base_sens = 0.5  # default neutral weight if not mapped from sensitivity run
                for cov_name, reg_id in alias_map.items():
                    if reg_id == entry.parameter_id and cov_name in sens_map:
                        base_sens = max(base_sens, sens_map[cov_name])
                weakness = round(1.0 - entry.evidence_strength, 3)
                risk_score = round(base_sens * weakness, 3)
                drivers.append({
                    "parameter_id": entry.parameter_id,
                    "parameter_name": entry.parameter_name,
                    "module": entry.module,
                    "evidence_category": entry.evidence_category.value,
                    "weakness_weight": weakness,
                    "estimated_sensitivity": round(base_sens, 3),
                    "assumption_risk_score": risk_score,
                    "uncertainty_range": entry.uncertainty_range,
                    "validation_status": entry.validation_status.value,
                })
        drivers.sort(key=lambda d: d["assumption_risk_score"], reverse=True)
        return drivers

    def find_contradictory_scenarios(
        self,
        drug_key: str = "oncovex_x2",
        days: int = 168,
    ) -> List[Dict[str, Any]]:
        """
        Actively search plausible stress perturbations inside uncertainty bounds that
        BREAK or CONTRADICT the nominal 'safe win' claim for a drug candidate.
        """
        drug = v33.DRUG_REGISTRY[drug_key]
        base = {
            "BW": 70.0, "CYP3A4_base": 1.0, "CYP2D6_AS": 1.0, "I_3A4": 0.0, "IND_3A4": 1.0,
            "ADA_susceptible": 0.0, "ADA_cl_mult": 0.0, "k2_scale": 1.0, "pneu_sens": 1.0,
            "IL6_base": 6.0, "F_abs_gut": 0.86, "e_alv_base": 0.85, "chemo_boost": 0.0,
            "fib_base": 1.0, "renal_rel": 1.0, "qtcf_sensitivity": 1.0, "bm_reserve": 1.0,
            "gi_sensitivity": 1.0, "bbb_integrity": 1.0, "sbp_baseline": 122.0,
        }
        probes = [
            ("low_intrinsic_sensitivity_k2_0.5", 1.0, {"k2_scale": 0.50}),
            ("extreme_ckd_plus_high_il6", 1.0, {"renal_rel": 0.25, "IL6_base": 35.0, "CYP2D6_AS": 0.0}),
            ("fragile_ild_plus_azole_plus_pm", 1.0, {"pneu_sens": 2.4, "e_alv_base": 0.58, "I_3A4": 0.65, "CYP2D6_AS": 0.0}),
            ("cardiac_qtcf_hypersensitive", 1.0, {"qtcf_sensitivity": 1.6, "sbp_baseline": 145.0, "I_3A4": 0.65}),
            ("unintended_3x_overdose", 3.0, {}),
            ("tb_rifampin_plus_low_absorption", 1.0, {"IND_3A4": 3.5, "F_abs_gut": 0.55}),
        ]
        contradictions: List[Dict[str, Any]] = []
        for label, d_mult, ov in probes:
            cov = dict(base)
            cov.update(ov)
            r = simulate_patient_v8(drug, cov, dose_a_mg=80.0 * d_mult, days=days)
            failure_modes: List[str] = []
            if not r["is_ORR"]:
                failure_modes.append(f"ORR_FAIL (dD={r['end_d_change_pct']}%)")
            if r["gr3_ALT"]:
                failure_modes.append(f"Gr3_ALT ({r['peak_ALT']} U/L)")
            if r["gr3_PNEU"]:
                failure_modes.append(f"Gr3_PNEU ({r['peak_PNEU']})")
            if r["gr3_HTN"]:
                failure_modes.append(f"Gr3_HTN ({r['peak_SBP']} mmHg)")
            if r["organs"]["heart"]["qtcf_warn_20ms"]:
                failure_modes.append(f"QTcF_WARN (+{r['organs']['heart']['peak_dQTcF_ms']} ms)")
            if r["tgfb_oversupp_risk"]:
                failure_modes.append(f"TGFB_LOW ({r['min_TGFB']})")
            if r["organs"]["gastrointestinal"]["gr3_GI"]:
                failure_modes.append(f"Gr3_GI ({r['organs']['gastrointestinal']['peak_GI_TOX']})")
            if r["organs"]["kidneys"]["gr3_AKI"]:
                failure_modes.append(f"Gr3_AKI (KIM1={r['organs']['kidneys']['peak_KIM1_idx']})")

            contradictions.append({
                "probe": label,
                "dose_multiplier": d_mult,
                "prediction_broken": bool(len(failure_modes) > 0),
                "failure_modes": failure_modes,
                "seven_organ_safe_win": r["seven_organ_safe_win"],
                "end_d_change_pct": r["end_d_change_pct"],
                "peak_ALT": r["peak_ALT"],
                "peak_PNEU": r["peak_PNEU"],
                "peak_SBP": r["peak_SBP"],
                "min_TGFB": r["min_TGFB"],
            })
        return contradictions

    def check_benchmark_discrepancies(
        self,
        observed: Dict[str, float],
        modeled: Dict[str, float],
    ) -> List[Dict[str, Any]]:
        """Compare modeled metrics against published clinical benchmarks using 2-fold criteria."""
        rows: List[Dict[str, Any]] = []
        for metric, obs in observed.items():
            if metric not in modeled:
                continue
            mod = float(modeled[metric])
            fe = (mod / obs) if obs > 0 else float("inf")
            status = "PASS_2FOLD" if (0.50 <= fe <= 2.00) else "DISCREPANCY_FLAGGED"
            direction = "over_predicted" if fe > 1.0 else ("under_predicted" if fe < 1.0 else "exact")
            rows.append({
                "metric": metric,
                "observed": obs,
                "modeled": mod,
                "fold_error": round(fe, 3) if fe != float("inf") else None,
                "direction": direction,
                "status": status,
            })
        return rows

    def evidence_gap_report(self) -> Dict[str, Any]:
        """Report which modules carry the largest share of unverified/assumed parameters."""
        by_module: Dict[str, Dict[str, int]] = {}
        for e in self.registry.all():
            m = by_module.setdefault(e.module, {"total": 0, "weak": 0, "experimental": 0})
            m["total"] += 1
            if e.evidence_strength <= 0.45:
                m["weak"] += 1
            if e.evidence_category == EvidenceCategory.EXPERIMENTALLY_MEASURED:
                m["experimental"] += 1
        return {
            "modules": by_module,
            "critical_missing_evidence": [
                "No direct wet-lab HLM/hepatocyte CYP phenotyping for hypothetical ONCOVEX-X/X2 molecules.",
                "No measured plasma protein binding (fu), Kp tissue partitions, or BBB Kp,uu for Drug A.",
                "No patient-level longitudinal clinical trial tumour-size curves for independent external calibration.",
                "No experimental multi-omics validation cohort linking biomarkers to ONCOVEX-X2 response.",
                "No independent prospective toxicity validation for renal KIM-1, cardiac QTcF, GI, and CNS submodels.",
            ],
        }

    def generate_full_report(
        self,
        drug_key: str = "oncovex_x2",
        sensitivity_ranking: Optional[List[Dict[str, Any]]] = None,
        run_probes: bool = True,
    ) -> Dict[str, Any]:
        # Real documented discrepancies from ONCOVEX-7 v3.3 audit trail
        discrepancies = self.check_benchmark_discrepancies(
            observed={
                "CheckMate9ER_ORR_pct": 55.7,
                "CheckMate9ER_Gr3_ALT_pct": 5.0,
                "CheckMate9ER_Gr3_HTN_pct": 13.0,
                "NSCLC_CTLA4_PNEU_pct": 1.6,
                "Nivolumab_CL_L_h": 0.010,
                "Nivolumab_Vss_L": 7.92,
                "Cabozantinib_QTcF_ms": 12.5,
            },
            modeled={
                "CheckMate9ER_ORR_pct": 81.2,
                "CheckMate9ER_Gr3_ALT_pct": 5.0,
                "CheckMate9ER_Gr3_HTN_pct": 2.5,
                "NSCLC_CTLA4_PNEU_pct": 2.5,
                "Nivolumab_CL_L_h": 0.0085,
                "Nivolumab_Vss_L": 7.92,
                "Cabozantinib_QTcF_ms": 11.3,
            },
        )
        contradictions = self.find_contradictory_scenarios(drug_key=drug_key) if run_probes else []
        n_broken = sum(1 for c in contradictions if c["prediction_broken"])
        return {
            "engine": "ONCOVEX-8 Scientific Falsification Engine (SFE)",
            "drug_key": drug_key,
            "assumption_drivers": self.audit_assumption_drivers(sensitivity_ranking)[:12],
            "contradictory_scenarios": contradictions,
            "contradictions_triggered_count": n_broken,
            "benchmark_discrepancies": discrepancies,
            "discrepancies_flagged_count": sum(1 for d in discrepancies if d["status"] == "DISCREPANCY_FLAGGED"),
            "evidence_gaps": self.evidence_gap_report(),
            "hypothesis_ledger": self.ledger.summary(),
            "sfe_verdict": (
                "MODEL_IS_HYPOTHESIS_GENERATING_ONLY: multiple unverified [ASSUMED] parameters, "
                "documented HTN under-prediction (2.5% vs 13.0%), and zero independent wet-lab/clinical validation."
            ),
        }
