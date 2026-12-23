"""
ONCOVEX-8 Drug Response Simulation Framework
============================================
Modular pharmacological simulation layer preserving all ONCOVEX-7 hypothetical
drug models (legacy, ox_tki, oncovex_x, oncovex_x2) while adding:
  - Dosing regimens & schedules (continuous, intermittent, adaptive ALT-hold, auto-CKD)
  - Drug-drug interaction (DDI) calculator (CYP3A4 inhibition/induction, IL-6 phenoconversion, Bliss synergy)
  - Unified patient + multi-omics + 56-state 7-organ simulation wrapper

All ONCOVEX drug profiles are IN_SILICO_HYPOTHESIS profiles ONLY — never imply
that hypothetical compounds are synthesized, approved, clinically effective, or safe.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any, Dict, List, Optional

import oncovex7_v31_dual_organ as v31
import oncovex7_v33_system as v33

from oncovex8.multi_omics import build_synthetic_omics_from_patient, compute_omics_modulators
from oncovex8.multi_organ_pbpk import simulate_patient_v8
from oncovex8.virtual_patient import VirtualPatient


DRUG_REGISTRY: Dict[str, v31.DrugCandidateProfile] = dict(v33.DRUG_REGISTRY)


@dataclass(frozen=True)
class DrugRegimen:
    drug_key: str = "oncovex_x2"
    dose_a_mg: float = 80.0
    dose_b_mg_kg: float = 3.0
    schedule: str = "continuous"          # "continuous" | "intermittent_2w_1w" | "placebo"
    days: int = 168
    adaptive_alt_hold: bool = False
    auto_ckd_dose: bool = False

    def __post_init__(self) -> None:
        if self.drug_key not in DRUG_REGISTRY:
            raise ValueError(f"Unknown drug_key '{self.drug_key}'. Options: {list(DRUG_REGISTRY.keys())}")
        if self.dose_a_mg < 0 or self.dose_b_mg_kg < 0:
            raise ValueError("Doses must be non-negative")
        if self.schedule not in ("continuous", "intermittent_2w_1w", "placebo"):
            raise ValueError(f"Unknown schedule '{self.schedule}'")
        if self.days <= 0:
            raise ValueError("days must be > 0")


def compute_ddi_metrics(
    drug: v31.DrugCandidateProfile,
    cyp2d6_as: float = 1.0,
    i_3a4: float = 0.0,
    ind_3a4: float = 1.0,
    renal_rel: float = 1.0,
    il6_pg_ml: float = 6.0,
) -> Dict[str, Any]:
    """
    Analytical steady-state clearance & AUCR interaction estimator for rapid
    drug-interaction screening (complements the full 56-state BDF ODE solver).
    """
    if not (0.0 <= i_3a4 < 1.0):
        raise ValueError("i_3a4 must be within [0, 1)")
    if ind_3a4 <= 0:
        raise ValueError("ind_3a4 must be > 0")
    if renal_rel <= 0:
        raise ValueError("renal_rel must be > 0")

    il6_eff = max(0.0, il6_pg_ml - 5.0) * (1.0 - drug.il6_blockade)
    cyp3a4_rel = max(0.05, 1.0 - 0.65 * il6_eff / (28.0 + il6_eff))

    cl_base = drug.fm_3A4 + drug.fm_2D6 * 1.0 + drug.fm_ren_ugt * 1.0
    cl_mod = (
        drug.fm_3A4 * cyp3a4_rel * (1.0 - i_3a4) * ind_3a4
        + drug.fm_2D6 * max(0.0, cyp2d6_as)
        + drug.fm_ren_ugt * (0.65 * max(0.10, renal_rel) + 0.35)
    )
    aucr = cl_base / max(0.05, cl_mod)
    if aucr >= 1.8:
        zone = "DILI_HIGH_EXPOSURE_RISK"
    elif aucr <= 0.5:
        zone = "SUBTHERAPEUTIC_UNDEREXPOSURE"
    else:
        zone = "OPTIMAL_WINDOW"

    return {
        "drug": drug.name,
        "cyp3a4_rel_after_il6": round(cyp3a4_rel, 3),
        "effective_clearance_rel": round(cl_mod, 3),
        "predicted_AUCR": round(aucr, 3),
        "exposure_zone": zone,
        "method": "ANALYTICAL_STEADY_STATE_SCREEN_ONLY",
    }


def bliss_independence(resp_a: float, resp_b: float) -> float:
    """Bliss independence expected combined fractional response (0..1)."""
    a = max(0.0, min(1.0, resp_a))
    b = max(0.0, min(1.0, resp_b))
    return round(a + b - a * b, 4)


def simulate_drug_response(
    patient: VirtualPatient,
    regimen: DrugRegimen,
    apply_omics_modulators: bool = False,
    capture_timeseries: bool = False,
    seed: int = 20261223,
) -> Dict[str, Any]:
    """
    Simulate complete drug response for a VirtualPatient under a DrugRegimen.
    Preserves frozen ONCOVEX-7 tumor kill physics by default; optional multi-omics
    modulation is clearly flagged as hypothesis-only.
    """
    drug = DRUG_REGISTRY[regimen.drug_key]
    cov = patient.to_v33_covariates()
    omics_info: Optional[Dict[str, Any]] = None

    if apply_omics_modulators:
        omics = build_synthetic_omics_from_patient(patient, seed=seed)
        mods = compute_omics_modulators(omics)
        combined = 0.5 * mods["tki_sensitivity_mult"] + 0.5 * mods["immune_sensitivity_mult"]
        cov["k2_scale"] = float(cov["k2_scale"] * combined)
        omics_info = mods

    ddi_screen = compute_ddi_metrics(
        drug,
        cyp2d6_as=patient.genomics.cyp2d6_activity_score,
        i_3a4=patient.metabolism.i_3a4_inhibition,
        ind_3a4=patient.metabolism.ind_3a4_induction,
        renal_rel=patient.organs.renal_rel,
        il6_pg_ml=patient.immune.il6_base_pg_ml,
    )

    sim = simulate_patient_v8(
        drug=drug,
        cov=cov,
        dose_a_mg=regimen.dose_a_mg,
        dose_b_mg_kg=regimen.dose_b_mg_kg,
        days=regimen.days,
        v0_cm3=patient.tumour.v0_cm3,
        fvc0_ml=patient.organs.fvc0_ml,
        schedule=regimen.schedule,
        adaptive_alt_hold=regimen.adaptive_alt_hold,
        auto_ckd_dose=regimen.auto_ckd_dose,
        capture_timeseries=capture_timeseries,
    )

    return {
        "patient_id": patient.patient_id,
        "data_origin": patient.data_origin,
        "regimen": asdict(regimen),
        "ddi_screen": ddi_screen,
        "omics_modulation_applied": apply_omics_modulators,
        "omics_modulation": omics_info,
        "simulation": sim,
        "safety_notice": (
            "Hypothetical compound profile (IN_SILICO_HYPOTHESIS). Not synthesized, "
            "approved, clinically effective, or safe."
        ),
    }


def list_drug_profiles() -> List[Dict[str, Any]]:
    """Return metadata for all preserved ONCOVEX-7 / ONCOVEX-8 hypothetical compounds."""
    rows = []
    for key, d in DRUG_REGISTRY.items():
        rows.append({
            "key": key,
            "name": d.name,
            "description": d.description,
            "fm_3A4": d.fm_3A4,
            "fm_2D6": d.fm_2D6,
            "fm_ren_ugt": d.fm_ren_ugt,
            "EC50_ALT_nM": d.EC50_ALT_nM,
            "il6_blockade": d.il6_blockade,
            "tgfb_blockade": d.tgfb_blockade,
            "pde4b_antifib": d.pde4b_antifib,
            "k_kill_tki_d": d.k_kill_tki_d,
            "k_kill_imm_d": d.k_kill_imm_d,
            "status": d.status,
        })
    return rows
