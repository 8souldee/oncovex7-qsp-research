"""
ONCOVEX-8 Scientific Evidence Registry
======================================
Structured, traceable database of every major parameter across PBPK, QSP,
tumour evolution, multi-omics markers, multi-organ physiology, drug profiles,
and clinical validation anchors.

Strictly classifies evidence into the 6 required categories:
  - experimentally_measured
  - clinically_observed
  - published_literature_derived
  - estimated
  - assumed
  - computationally_generated

Never silently converts assumptions into established facts.
"""

from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass
from enum import Enum
from pathlib import Path
from typing import Any, Dict, List, Optional


class EvidenceCategory(str, Enum):
    EXPERIMENTALLY_MEASURED = "experimentally_measured"
    CLINICALLY_OBSERVED = "clinically_observed"
    PUBLISHED_LITERATURE_DERIVED = "published_literature_derived"
    ESTIMATED = "estimated"
    ASSUMED = "assumed"
    COMPUTATIONALLY_GENERATED = "computationally_generated"


class ValidationStatus(str, Enum):
    VERIFIED = "verified"
    CALIBRATED = "calibrated"
    UNVALIDATED = "unvalidated"
    FLAGGED = "flagged"
    HYPOTHESIS_ONLY = "hypothesis_only"


# Evidence strength score used by the Scientific Falsification Engine (lower = weaker backing).
EVIDENCE_STRENGTH: Dict[EvidenceCategory, float] = {
    EvidenceCategory.EXPERIMENTALLY_MEASURED: 1.0,
    EvidenceCategory.CLINICALLY_OBSERVED: 0.95,
    EvidenceCategory.PUBLISHED_LITERATURE_DERIVED: 0.80,
    EvidenceCategory.ESTIMATED: 0.45,
    EvidenceCategory.COMPUTATIONALLY_GENERATED: 0.35,
    EvidenceCategory.ASSUMED: 0.15,
}


@dataclass(frozen=True)
class EvidenceEntry:
    parameter_id: str
    parameter_name: str
    module: str
    mathematical_definition: str
    biological_interpretation: str
    numerical_value: float
    units: str
    scientific_source: str
    evidence_category: EvidenceCategory
    uncertainty_low: float
    uncertainty_high: float
    uncertainty_distribution: str
    validation_status: ValidationStatus
    traceable_origin: str
    notes: str = ""

    def __post_init__(self) -> None:
        if self.uncertainty_low > self.uncertainty_high:
            raise ValueError(
                f"Invalid uncertainty range for {self.parameter_id}: "
                f"{self.uncertainty_low} > {self.uncertainty_high}"
            )
        if not isinstance(self.evidence_category, EvidenceCategory):
            raise TypeError(f"evidence_category must be EvidenceCategory for {self.parameter_id}")
        if not isinstance(self.validation_status, ValidationStatus):
            raise TypeError(f"validation_status must be ValidationStatus for {self.parameter_id}")

    @property
    def uncertainty_range(self) -> Dict[str, Any]:
        return {
            "low": self.uncertainty_low,
            "high": self.uncertainty_high,
            "distribution": self.uncertainty_distribution,
        }

    @property
    def evidence_strength(self) -> float:
        return EVIDENCE_STRENGTH[self.evidence_category]

    def to_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        d["evidence_category"] = self.evidence_category.value
        d["validation_status"] = self.validation_status.value
        d["uncertainty_range"] = self.uncertainty_range
        d["evidence_strength"] = self.evidence_strength
        return d


def _build_default_entries() -> List[EvidenceEntry]:
    E = EvidenceCategory
    V = ValidationStatus
    return [
        # --- Multi-Organ Physiology & Allometry ---
        EvidenceEntry(
            "PHYS_Q_CO_70", "Cardiac output (70 kg reference)", "multi_organ_pbpk",
            "Q_CO = 330.0 * (BW / 70)^0.75", "Total systemic blood flow circulating through lungs and organs",
            330.0, "L/h", "Brown RP et al., Toxicol Ind Health 1997;13:407-484",
            E.PUBLISHED_LITERATURE_DERIVED, 290.0, 380.0, "normal", V.VERIFIED,
            "Standard reference adult physiological parameter (5.5 L/min = 330 L/h)",
        ),
        EvidenceEntry(
            "PHYS_V_LIV_70", "Liver volume (70 kg reference)", "multi_organ_pbpk",
            "V_LIV = 1.75 * (BW / 70)", "Well-stirred hepatic parenchymal volume",
            1.75, "L", "ICRP Publication 89 / Brown et al. 1997",
            E.PUBLISHED_LITERATURE_DERIVED, 1.45, 2.05, "normal", V.VERIFIED,
            "Consistent across ONCOVEX-7 v2.0-v3.5 and ONCOVEX-8",
        ),
        EvidenceEntry(
            "PHYS_V_KID_70", "Kidney volume (70 kg reference)", "multi_organ_pbpk",
            "V_KID = 0.31 * (BW / 70)", "Combined bilateral kidney tissue volume",
            0.31, "L", "ICRP Publication 89 / Brown et al. 1997",
            E.PUBLISHED_LITERATURE_DERIVED, 0.25, 0.38, "normal", V.VERIFIED,
            "Adult reference bilateral kidney mass",
        ),
        EvidenceEntry(
            "PHYS_V_LUN_70", "Lung volume (70 kg reference)", "multi_organ_pbpk",
            "V_LUN = 0.53 * (BW / 70)", "Pulmonary parenchymal tissue volume (excluding air)",
            0.53, "L", "ICRP Publication 89 / Brown et al. 1997",
            E.PUBLISHED_LITERATURE_DERIVED, 0.43, 0.65, "normal", V.VERIFIED,
            "Adult reference lung tissue weight",
        ),
        EvidenceEntry(
            "PHYS_V_BRN_70", "Brain volume (70 kg reference)", "multi_organ_pbpk",
            "V_BRN = 1.40 * (BW / 70)", "CNS parenchymal volume behind the blood-brain barrier",
            1.40, "L", "ICRP Publication 89 / Brown et al. 1997",
            E.PUBLISHED_LITERATURE_DERIVED, 1.25, 1.55, "normal", V.VERIFIED,
            "Adult reference brain mass",
        ),
        EvidenceEntry(
            "PHYS_Q_KID_FRAC", "Renal blood flow fraction", "multi_organ_pbpk",
            "Q_kid = 0.20 * Q_CO", "Fraction of cardiac output perfusing both kidneys",
            0.20, "dimensionless", "Brown et al. 1997 (19-21% reference)",
            E.PUBLISHED_LITERATURE_DERIVED, 0.16, 0.24, "normal", V.VERIFIED,
            "Exact flow closure table in get_flows_and_volumes()",
        ),
        EvidenceEntry(
            "PHYS_Q_BRN_FRAC", "Cerebral blood flow fraction", "multi_organ_pbpk",
            "Q_brn = 0.12 * Q_CO", "Fraction of cardiac output perfusing the CNS",
            0.12, "dimensionless", "Brown et al. 1997 (11-13% reference)",
            E.PUBLISHED_LITERATURE_DERIVED, 0.09, 0.15, "normal", V.VERIFIED,
            "Exact flow closure table in get_flows_and_volumes()",
        ),
        EvidenceEntry(
            "PHYS_FVC_HEALTHY", "Baseline FVC (healthy adult)", "multi_organ_pbpk",
            "FVC_0 = 3200 mL", "Baseline forced vital capacity in non-ILD adult reference",
            3200.0, "mL", "ONCOVEX-7 v3.1 / NHANES-scale adult spirometry class anchor",
            E.ESTIMATED, 2600.0, 4200.0, "normal", V.CALIBRATED,
            "oncovex7_v31_dual_organ.py; varies strongly with sex/age/height",
        ),
        EvidenceEntry(
            "PHYS_FVC_LOSS_IPF", "Placebo FVC decline rate (IPF/ILD)", "multi_organ_pbpk",
            "dFVC/dt|_ILD ~ -0.589 mL/d (-215 mL/yr baseline)", "Annual untreated fibrotic lung function decline",
            -170.0, "mL/yr", "FIBRONEER-IPF NCT05321069 (PubMed 40387033, 2025)",
            E.CLINICALLY_OBSERVED, -250.0, -110.0, "normal", V.CALIBRATED,
            "results/clinical_benchmarks.json::Nerandomilast_FIBRONEER_IPF_2025",
            notes="Model baseline fragile-ILD loss (-215 mL/yr unshielded) slightly exceeds -170 mL/yr placebo average.",
        ),
        EvidenceEntry(
            "PHYS_BM_PLT_BASE", "Baseline platelet count", "multi_organ_pbpk",
            "PLT_0 = 250 x10^9/L", "Normal adult circulating platelet baseline",
            250.0, "10^9/L", "Standard adult hematology reference range (150-400)",
            E.CLINICALLY_OBSERVED, 150.0, 400.0, "normal", V.VERIFIED,
            "multi_organ_pbpk.py state S50",
        ),
        EvidenceEntry(
            "PHYS_BM_HGB_BASE", "Baseline hemoglobin", "multi_organ_pbpk",
            "HGB_0 = 13.8 g/dL", "Normal mixed-sex adult hemoglobin baseline",
            13.8, "g/dL", "WHO / standard adult hematology reference range",
            E.CLINICALLY_OBSERVED, 12.0, 16.5, "normal", V.VERIFIED,
            "multi_organ_pbpk.py state S51",
        ),
        EvidenceEntry(
            "PHYS_BBB_PERM_BASE", "Baseline BBB permeability factor (TKI)", "multi_organ_pbpk",
            "P_BBB = 0.22 * (1 + 1.5 * (1 - S_CNS_BBB))", "Effective small-molecule unbound CNS penetration ratio",
            0.22, "dimensionless", "ONCOVEX-8 CNS model placeholder (Kp,uu,brain range 0.05-0.60)",
            E.ASSUMED, 0.05, 0.60, "lognormal", V.HYPOTHESIS_ONLY,
            "Requires wet-lab MDCK-MDR1 / brain-homogenate Kp,uu measurement",
        ),
        # --- Small-Molecule Drug A PK & Metabolism ---
        EvidenceEntry(
            "PK_A_FU", "Drug A unbound fraction in plasma (fu)", "drug_framework",
            "C_u = fu_A * C_total", "Fraction of circulating small molecule not bound to plasma proteins",
            0.08, "dimensionless", "Class-representative TKI assumption (cabozantinib fu ~ 0.01)",
            E.ASSUMED, 0.01, 0.20, "lognormal", V.HYPOTHESIS_ONLY,
            "oncovex7_v31_dual_organ.py::DrugCandidateProfile.fu_A",
            notes="8x higher than FDA reference cabozantinib fu=0.01; major PK uncertainty driver.",
        ),
        EvidenceEntry(
            "PK_A_CL_INT", "Drug A intrinsic clearance (NM baseline)", "drug_framework",
            "CL_tot = CL_tot_NM_int * (BW/70)^0.75", "Total unbound intrinsic clearance across hepatic and renal+UGT pathways",
            48.0, "L/h", "Estimated to match steady-state TKI exposures in ONCOVEX-7",
            E.ESTIMATED, 24.0, 96.0, "lognormal", V.CALIBRATED,
            "oncovex7_v31_dual_organ.py::DrugCandidateProfile.CL_tot_NM_int",
        ),
        EvidenceEntry(
            "PK_A_FM3A4_LEGACY", "Legacy ONCOVEX-7 CYP3A4 fraction (fm,3A4)", "drug_framework",
            "CL_3A4 = CL_tot * fm_3A4 * CYP3A4_rel * (1-I) * IND", "Fraction metabolized by CYP3A4 in Legacy profile",
            0.75, "dimensionless", "Class-representative assumption anchored to cabozantinib CYP3A4 liability",
            E.ASSUMED, 0.50, 0.90, "uniform", V.HYPOTHESIS_ONLY,
            "FDA NDA 203756 rifampin -77% AUC / ketoconazole +38% AUC",
        ),
        EvidenceEntry(
            "PK_A_FM_REN_X2", "ONCOVEX-X2 renal+UGT clearance fraction", "drug_framework",
            "CL_ren_ugt = CL_tot * 0.67 * (0.65*renal + 0.35)", "Hypothetical redesigned metabolic clearance split (C1-R08 cloud winner)",
            0.67, "dimensionless", "ONCOVEX-7 cloud discovery C1-R08 (computational optimization)",
            E.COMPUTATIONALLY_GENERATED, 0.40, 0.80, "uniform", V.HYPOTHESIS_ONLY,
            "docs/cloud_discoveries.json & oncovex7_v33_system.py",
            notes="No synthesized compound exists yet; requires medicinal chemistry & HLM/hepatocyte assays.",
        ),
        EvidenceEntry(
            "PK_A_KA", "Drug A oral absorption rate constant (ka)", "drug_framework",
            "abs_flux = ka * A_GI_LUM", "First-order luminal absorption rate constant",
            0.90, "1/h", "Class-representative oral TKI absorption rate",
            E.ESTIMATED, 0.35, 2.00, "lognormal", V.UNVALIDATED,
            "oncovex7_v33_system.py line 139",
        ),
        EvidenceEntry(
            "PK_A_F_ABS", "Drug A gut absorption fraction (F_abs)", "drug_framework",
            "dA_ENT += F_abs * (1 - E_gut) * abs_flux", "Fraction absorbed across enterocyte wall prior to gut CYP3A4 extraction",
            0.86, "dimensionless", "Class-representative assumption for oral TKI",
            E.ESTIMATED, 0.50, 0.95, "uniform", V.UNVALIDATED,
            "oncovex7_v33_system.py line 135",
        ),
        EvidenceEntry(
            "PK_A_KP_LIV", "Liver-to-plasma partition coefficient (Kp,liv)", "multi_organ_pbpk",
            "C_liv_v = C_liv / Kp_liv", "Steady-state liver tissue partitioning for Drug A",
            2.60, "dimensionless", "Class-representative lipophilic base TKI assumption",
            E.ASSUMED, 1.20, 6.00, "lognormal", V.UNVALIDATED,
            "oncovex7_v33_system.py line 118",
        ),
        EvidenceEntry(
            "PK_A_KP_LUN", "Lung-to-plasma partition coefficient (Kp,lun)", "multi_organ_pbpk",
            "C_lun_v = C_lun / Kp_lun", "Steady-state lung tissue partitioning for Drug A",
            2.20, "dimensionless", "Class-representative assumption (no measured Kp,lun)",
            E.ASSUMED, 1.00, 5.00, "lognormal", V.UNVALIDATED,
            "oncovex7_v33_system.py line 118",
        ),
        # --- Biologic Drug B PopPK & TMDD ---
        EvidenceEntry(
            "PK_B_CL_NIV_REF", "Nivolumab reference clearance", "drug_framework",
            "CL_ref = 0.010 L/h", "Published human IgG4 anti-PD-1 linear clearance benchmark",
            0.010, "L/h", "TGA AusPAR Clinical Evaluation Report (nivolumab, 2014)",
            E.CLINICALLY_OBSERVED, 0.007, 0.014, "lognormal", V.VERIFIED,
            "results/clinical_benchmarks.json::Nivolumab_PopPK_TGA",
        ),
        EvidenceEntry(
            "PK_B_CL_LIN", "Drug B linear clearance", "drug_framework",
            "CL_b_eff = CL_lin_B * (BW/70)^0.75 * (1 + ADA_mult*ADA)", "Central compartment clearance of bispecific PD-1/CTLA-4 IgG1",
            0.0085, "L/h", "Scaled from Nivolumab TGA AusPAR (0.010 L/h; fold error 0.85)",
            E.ESTIMATED, 0.006, 0.013, "lognormal", V.CALIBRATED,
            "oncovex7_v31_dual_organ.py::DrugCandidateProfile.CL_lin_B",
        ),
        EvidenceEntry(
            "PK_B_VSS", "Drug B steady-state distribution volume", "drug_framework",
            "V_ss = V_c_B + V_p_B = 3.20 + 4.72", "Two-compartment antibody distribution volume",
            7.92, "L", "TGA AusPAR Clinical Evaluation Report (nivolumab, 2014)",
            E.CLINICALLY_OBSERVED, 5.80, 10.50, "lognormal", V.VERIFIED,
            "results/clinical_benchmarks.json::Nivolumab_PopPK_TGA",
        ),
        EvidenceEntry(
            "PK_B_KD_PD1", "Drug B PD-1 equilibrium dissociation constant", "drug_framework",
            "k_off_pd1 = Kd_PD1 * k_on", "Binding affinity for PD-1 target receptor",
            0.50, "nM", "Class-representative IgG1 anti-PD-1 affinity assumption",
            E.ASSUMED, 0.05, 5.00, "lognormal", V.HYPOTHESIS_ONLY,
            "oncovex7_v31_dual_organ.py::DrugCandidateProfile.Kd_PD1_nM",
        ),
        EvidenceEntry(
            "PK_B_KD_CTLA4", "Drug B CTLA-4 equilibrium dissociation constant", "drug_framework",
            "k_off_ctla4 = Kd_CTLA4 * k_on", "Binding affinity for CTLA-4 target receptor",
            1.20, "nM", "Class-representative bispecific anti-CTLA-4 affinity assumption",
            E.ASSUMED, 0.15, 10.00, "lognormal", V.HYPOTHESIS_ONLY,
            "oncovex7_v31_dual_organ.py::DrugCandidateProfile.Kd_CTLA4_nM",
        ),
        EvidenceEntry(
            "PK_B_ADA_RATE", "ICI treatment-emergent ADA incidence anchor", "drug_framework",
            "p_ADA = 0.112", "Observed nivolumab ADA incidence in 141-trial meta-analysis",
            11.2, "%", "PMC10806538 (2024) & Clin Cancer Res 2020;26(4):787",
            E.PUBLISHED_LITERATURE_DERIVED, 5.4, 29.6, "uniform", V.VERIFIED,
            "results/clinical_benchmarks.json::ICI_ADA_Meta_Analysis",
        ),
        # --- IL-6 / CYP3A4 Phenoconversion & DDI ---
        EvidenceEntry(
            "DDI_IL6_CYP3A4_EMAX", "IL-6 CYP3A4 suppression Emax", "drug_framework",
            "CYP3A4_target = base * (1 - 0.65 * IL6_eff / (28 + IL6_eff))", "Maximum cytokine-mediated hepatic CYP3A4 downregulation",
            0.65, "fraction", "PMC8841519 (20-70% CYP3A4 suppression in inflammation/cancer)",
            E.PUBLISHED_LITERATURE_DERIVED, 0.20, 0.75, "uniform", V.CALIBRATED,
            "oncovex7_v33_system.py line 253",
        ),
        EvidenceEntry(
            "DDI_RIFAMPIN_IND", "Rifampin CYP3A4 induction multiplier", "drug_framework",
            "IND_3A4 = 3.5", "Strong PXR-mediated CYP3A4 induction during concurrent TB therapy",
            3.5, "fold", "FDA NDA 203756 (rifampin reduces cabozantinib AUC by -77%)",
            E.PUBLISHED_LITERATURE_DERIVED, 2.0, 5.5, "lognormal", V.CALIBRATED,
            "run_system.py / oncovex7_v22_upgrades.py",
        ),
        EvidenceEntry(
            "DDI_AZOLE_INH", "Strong azole CYP3A4 inhibition fraction", "drug_framework",
            "I_3A4 = 0.65", "Fractional CYP3A4 inhibition (itraconazole/ketoconazole-class)",
            0.65, "fraction", "FDA NDA 203756 (ketoconazole +38% cabozantinib AUC)",
            E.ESTIMATED, 0.35, 0.85, "uniform", V.CALIBRATED,
            "oncovex7_v22_upgrades.py",
        ),
        # --- Tumour Evolution & QSP ---
        EvidenceEntry(
            "TUM_LAM0", "Baseline tumor exponential growth rate", "cancer_evolution",
            "lam0 = 0.0068 / 24 h^-1", "Intrinsic proliferation rate in Simeoni tumor growth model",
            0.0068, "1/d", "Estimated to approximate solid-tumor doubling time ~102 days",
            E.ESTIMATED, 0.003, 0.015, "lognormal", V.CALIBRATED,
            "oncovex7_v33_system.py line 256 (frozen across drug candidates)",
        ),
        EvidenceEntry(
            "TUM_LAM1", "Linear tumor growth transition rate", "cancer_evolution",
            "lam1 = 0.95 / 24 cm^3/h", "Maximum linear-phase volumetric growth rate (Simeoni psi=12)",
            0.95, "cm^3/d", "Estimated Simeoni volumetric cap",
            E.ESTIMATED, 0.30, 2.00, "lognormal", V.UNVALIDATED,
            "oncovex7_v33_system.py line 256",
        ),
        EvidenceEntry(
            "TUM_KKILL_TKI", "Drug A tumor cell kill constant (frozen)", "cancer_evolution",
            "tki_kill = (k_kill_tki_d/24) * k2_scale * (E_MET + 0.35*chemo)", "First-order TKI-mediated sensitive-clone kill rate",
            0.0056, "1/d", "Calibrated in ONCOVEX-7 v2.0 to Arm 3/6 response; frozen in v3.1-v3.5",
            E.ASSUMED, 0.0025, 0.0110, "lognormal", V.CALIBRATED,
            "oncovex7_v31_dual_organ.py::DrugCandidateProfile.k_kill_tki_d",
        ),
        EvidenceEntry(
            "TUM_KKILL_IMM", "Immune CD8/IFN-g tumor kill constant (frozen)", "cancer_evolution",
            "imm_kill = (k_kill_imm_d/24) * k2_scale * max(0,(IFNG-0.45)/2.2)*(1+syn*norm*E_VEGFR2)", "T-cell-mediated cytolytic tumor kill rate",
            0.0033, "1/d", "Calibrated in ONCOVEX-7 v2.0; frozen across candidate comparisons",
            E.ASSUMED, 0.0012, 0.0070, "lognormal", V.CALIBRATED,
            "oncovex7_v31_dual_organ.py::DrugCandidateProfile.k_kill_imm_d",
        ),
        EvidenceEntry(
            "TUM_MU_SP", "Sensitive -> Persister plasticity rate", "cancer_evolution",
            "mu_SP = 2.0e-4 / 24 h^-1", "Rate of phenotypic transition to drug-tolerant persister state",
            2.0e-4, "1/d", "Order-of-magnitude cancer evolution literature assumption",
            E.ASSUMED, 5.0e-5, 1.0e-3, "lognormal", V.HYPOTHESIS_ONLY,
            "oncovex7_v33_system.py line 261",
        ),
        EvidenceEntry(
            "TUM_MU_PR", "Persister -> Resistant mutation rate", "cancer_evolution",
            "mu_PR = 3.0e-5 / 24 h^-1", "Rate of permanent acquired resistance emergence from persister pool",
            3.0e-5, "1/d", "Order-of-magnitude evolutionary assumption",
            E.ASSUMED, 5.0e-6, 2.0e-4, "lognormal", V.HYPOTHESIS_ONLY,
            "oncovex7_v33_system.py line 261",
        ),
        # --- Organ Toxicity & Safety Anchors ---
        EvidenceEntry(
            "TOX_EC50_ALT_LEGACY", "Legacy Drug A hepatotoxicity EC50", "multi_organ_pbpk",
            "alt_hill = 7.0 * C_u,liv^2 / (EC50^2 + C_u,liv^2)", "Unbound liver concentration for half-maximal ALT elevation drive",
            165.0, "nM", "Calibrated in ONCOVEX-7 v3.3 toward CheckMate 9ER Gr 3+ ALT (5.0%)",
            E.ESTIMATED, 90.0, 280.0, "lognormal", V.CALIBRATED,
            "oncovex7_v31_dual_organ.py / oncovex7_v33_system.py",
        ),
        EvidenceEntry(
            "TOX_EC50_ALT_X2", "ONCOVEX-X2 hepatotoxicity EC50 (hypothesis)", "multi_organ_pbpk",
            "EC50_ALT_nM = 245.0", "Hypothetical 1.48x liver selectivity improvement (C1-R08)",
            245.0, "nM", "ONCOVEX-7 cloud discovery C1-R08 (computational target)",
            E.COMPUTATIONALLY_GENERATED, 150.0, 350.0, "lognormal", V.HYPOTHESIS_ONLY,
            "oncovex7_v33_system.py::DRUG_CANDIDATE_ONCOVEX_X2",
        ),
        EvidenceEntry(
            "TOX_TGFB_FLOOR", "Minimum safe systemic TGF-beta level", "falsification",
            "min_t(TGFB) >= 0.40", "Safety gate against pan-TGF-beta cardiac valve/bleeding/autoimmunity risk",
            0.40, "normalized", "Preclinical/clinical pan-TGF-beta safety literature (PMC12061708, PMC4575352)",
            E.PUBLISHED_LITERATURE_DERIVED, 0.30, 0.60, "uniform", V.CALIBRATED,
            "oncovex7_v32_overdose_audit.py / oncovex7_v33_system.py",
        ),
        EvidenceEntry(
            "TOX_CM9ER_ORR", "CheckMate 9ER ORR benchmark", "validation",
            "ORR_obs = 55.7%", "Observed objective response rate (nivo + cabo 1L aRCC)",
            55.7, "%", "Motzer RJ et al., Lancet Oncol 2022;23(7):888-898",
            E.CLINICALLY_OBSERVED, 50.1, 61.2, "normal", V.VERIFIED,
            "results/clinical_benchmarks.json::CheckMate_9ER_aRCC",
        ),
        EvidenceEntry(
            "TOX_CM9ER_ALT", "CheckMate 9ER Gr 3+ ALT benchmark", "validation",
            "Gr3_ALT_obs = 5.0%", "Observed Grade 3+ ALT elevation rate (nivo + cabo 1L aRCC)",
            5.0, "%", "Motzer RJ et al., Lancet Oncol 2022;23(7):888-898",
            E.CLINICALLY_OBSERVED, 2.9, 8.0, "normal", V.VERIFIED,
            "results/clinical_benchmarks.json::CheckMate_9ER_aRCC",
        ),
        EvidenceEntry(
            "TOX_CM9ER_HTN", "CheckMate 9ER Gr 3+ HTN benchmark", "validation",
            "Gr3_HTN_obs = 13.0%", "Observed Grade 3+ hypertension rate (nivo + cabo 1L aRCC)",
            13.0, "%", "Motzer RJ et al., Lancet Oncol 2022;23(7):888-898",
            E.CLINICALLY_OBSERVED, 9.5, 17.2, "normal", V.FLAGGED,
            "results/clinical_benchmarks.json::CheckMate_9ER_aRCC",
            notes="ONCOVEX-7 v3.3 N=40 normal-NSCLC run produced 2.5% vs 13.0% (flagged under-prediction).",
        ),
        EvidenceEntry(
            "TOX_PNEU_META", "NSCLC CTLA-4 Gr 3-5 pneumonitis benchmark", "validation",
            "Gr3_5_PNEU_obs = 1.6% (95% CI 0.5-2.6%)", "Published high-grade pneumonitis meta-analysis rate",
            1.6, "%", "Front Med 2025 (PMC12364688)",
            E.CLINICALLY_OBSERVED, 0.5, 2.6, "normal", V.VERIFIED,
            "results/clinical_benchmarks.json::NSCLC_CTLA4_Pneumonitis_Meta",
        ),
        EvidenceEntry(
            "TOX_QTCF_FDA", "Cabozantinib QTcF prolongation anchor", "multi_organ_pbpk",
            "dQTcF_obs ~ +10 to +15 ms", "Observed mean QTcF increase at therapeutic cabozantinib exposure",
            12.5, "ms", "FDA Clinical Pharmacology Review NDA 203756Orig1s000",
            E.CLINICALLY_OBSERVED, 10.0, 15.0, "uniform", V.CALIBRATED,
            "results/clinical_benchmarks.json::Cabozantinib_FDA_DDI_Label",
        ),
        # --- Multi-Omics & Ancestry ---
        EvidenceEntry(
            "PGX_CENTRAL_IN_NONNM", "Central Indian non-normal CYP2D6 fraction", "virtual_patient",
            "p_non_NM = 0.462 (UM 0.053)", "Observed CYP2D6 phenotype distribution in Central Indian cohort",
            46.2, "%", "Frontiers in Pharmacology 2025",
            E.CLINICALLY_OBSERVED, 38.0, 54.0, "normal", V.VERIFIED,
            "oncovex7_v22_upgrades.py / README.md",
        ),
        EvidenceEntry(
            "PGX_SOUTH_IN_PM", "South Indian CYP2D6 PM fraction", "virtual_patient",
            "p_PM = 0.006", "Observed CYP2D6 poor-metabolizer rate in South Indian population",
            0.6, "%", "PubMed 16880622",
            E.CLINICALLY_OBSERVED, 0.2, 1.5, "normal", V.VERIFIED,
            "oncovex7_v22_upgrades.py",
        ),
        EvidenceEntry(
            "OMICS_PDL1_IMM_GAIN", "PD-L1 expression immune engagement gain", "multi_omics",
            "m_PDL1 = 1 + 0.35 * ((TPS - 50) / 50) [clipped 0.70..1.35]", "Hypothetical modifier scaling PD-1 axis efficacy sensitivity by PD-L1 TPS",
            0.35, "dimensionless", "Qualitative direction from HARMONi-2 / NSCLC ICI trials; slope assumed",
            E.ASSUMED, 0.10, 0.65, "uniform", V.HYPOTHESIS_ONLY,
            "multi_omics.py::compute_omics_modulators",
        ),
        EvidenceEntry(
            "OMICS_MET_TKI_GAIN", "MET amplification TKI sensitivity gain", "multi_omics",
            "m_MET = 1 + 0.30 * met_amp_flag", "Hypothetical modifier reflecting increased c-MET dependency",
            0.30, "dimensionless", "Qualitative oncology biology; numerical gain assumed",
            E.ASSUMED, 0.05, 0.60, "uniform", V.HYPOTHESIS_ONLY,
            "multi_omics.py::compute_omics_modulators",
        ),
        EvidenceEntry(
            "OMICS_STK11_COLD", "STK11/KEAP1 immune-cold penalty", "multi_omics",
            "m_cold = 0.78 when STK11 or KEAP1 mutated", "Hypothetical dampening of ICI-mediated CD8+ activation",
            0.78, "multiplier", "Qualitative NSCLC literature direction; exact factor assumed",
            E.ASSUMED, 0.55, 0.95, "uniform", V.HYPOTHESIS_ONLY,
            "multi_omics.py::compute_omics_modulators",
        ),
    ]


class EvidenceRegistry:
    """In-memory queryable & exportable Scientific Evidence Registry."""

    def __init__(self, entries: Optional[List[EvidenceEntry]] = None) -> None:
        self._entries: Dict[str, EvidenceEntry] = {}
        for entry in (entries if entries is not None else _build_default_entries()):
            self.register(entry)

    def register(self, entry: EvidenceEntry) -> None:
        self._entries[entry.parameter_id] = entry

    def get(self, parameter_id: str) -> EvidenceEntry:
        if parameter_id not in self._entries:
            raise KeyError(f"Parameter '{parameter_id}' not found in EvidenceRegistry.")
        return self._entries[parameter_id]

    def all(self) -> List[EvidenceEntry]:
        return list(self._entries.values())

    def filter(
        self,
        module: Optional[str] = None,
        category: Optional[EvidenceCategory] = None,
        status: Optional[ValidationStatus] = None,
    ) -> List[EvidenceEntry]:
        out = self.all()
        if module is not None:
            out = [e for e in out if e.module == module]
        if category is not None:
            out = [e for e in out if e.evidence_category == category]
        if status is not None:
            out = [e for e in out if e.validation_status == status]
        return out

    def weak_parameters(self, max_strength: float = 0.45) -> List[EvidenceEntry]:
        """Return parameters backed only by assumed/estimated/computationally_generated evidence."""
        return [e for e in self.all() if e.evidence_strength <= max_strength]

    def summary(self) -> Dict[str, Any]:
        entries = self.all()
        total = len(entries)
        by_cat: Dict[str, int] = {c.value: 0 for c in EvidenceCategory}
        by_status: Dict[str, int] = {s.value: 0 for s in ValidationStatus}
        by_mod: Dict[str, int] = {}
        for e in entries:
            by_cat[e.evidence_category.value] += 1
            by_status[e.validation_status.value] += 1
            by_mod[e.module] = by_mod.get(e.module, 0) + 1
        anchored_count = (
            by_cat[EvidenceCategory.EXPERIMENTALLY_MEASURED.value]
            + by_cat[EvidenceCategory.CLINICALLY_OBSERVED.value]
            + by_cat[EvidenceCategory.PUBLISHED_LITERATURE_DERIVED.value]
        )
        return {
            "total_parameters": total,
            "by_category": by_cat,
            "by_validation_status": by_status,
            "by_module": by_mod,
            "anchored_count": anchored_count,
            "anchored_pct": round(100.0 * anchored_count / max(1, total), 1),
            "weak_or_assumed_count": len(self.weak_parameters()),
            "experimental_measurements_count": by_cat[EvidenceCategory.EXPERIMENTALLY_MEASURED.value],
            "note": (
                "0 parameters in this computational repository are directly wet-lab measured by "
                "this project; published clinical/literature values are cited externally."
            ),
        }

    def export_json(self, path: Path) -> Path:
        path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "schema_version": "1.0",
            "summary": self.summary(),
            "entries": [e.to_dict() for e in self.all()],
        }
        path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        return path

    def export_csv(self, path: Path) -> Path:
        path.parent.mkdir(parents=True, exist_ok=True)
        fieldnames = [
            "parameter_id", "parameter_name", "module", "numerical_value", "units",
            "evidence_category", "uncertainty_low", "uncertainty_high",
            "uncertainty_distribution", "validation_status", "scientific_source",
            "traceable_origin", "mathematical_definition", "biological_interpretation", "notes",
        ]
        with path.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            for e in self.all():
                writer.writerow({
                    "parameter_id": e.parameter_id,
                    "parameter_name": e.parameter_name,
                    "module": e.module,
                    "numerical_value": e.numerical_value,
                    "units": e.units,
                    "evidence_category": e.evidence_category.value,
                    "uncertainty_low": e.uncertainty_low,
                    "uncertainty_high": e.uncertainty_high,
                    "uncertainty_distribution": e.uncertainty_distribution,
                    "validation_status": e.validation_status.value,
                    "scientific_source": e.scientific_source,
                    "traceable_origin": e.traceable_origin,
                    "mathematical_definition": e.mathematical_definition,
                    "biological_interpretation": e.biological_interpretation,
                    "notes": e.notes,
                })
        return path
