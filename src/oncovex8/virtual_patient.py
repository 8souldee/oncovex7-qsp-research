"""
ONCOVEX-8 Virtual Cancer Patient Digital Twin & Synthetic Population Generator
==============================================================================
Modular architecture separating genomic, tumour, signalling, immune, metabolic,
organ-function, and pharmacokinetic profiles.

Strictly distinguishes SYNTHETIC_VIRTUAL_PATIENT profiles from real patient data.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.stats import mannwhitneyu


VALID_POPULATIONS = (
    "EUROPEAN_DEFAULT",
    "SOUTH_INDIAN",
    "CENTRAL_INDIAN",
    "NSCLC_ILD_ENRICHED",
    "CKD_COMORBID",
    "TB_RIFAMPIN_EXPOSED",
    "CUSTOM",
)

# Published CYP2D6 phenotype distributions (PM, IM, NM, UM) -> activity score (0.0, 0.5, 1.0, 2.0)
CYP2D6_DIST_BY_POP: Dict[str, Tuple[float, float, float, float]] = {
    "EUROPEAN_DEFAULT": (0.045, 0.355, 0.568, 0.032),
    "SOUTH_INDIAN": (0.006, 0.240, 0.714, 0.040),      # PubMed 16880622
    "CENTRAL_INDIAN": (0.025, 0.384, 0.538, 0.053),    # Frontiers Pharmacol 2025
    "NSCLC_ILD_ENRICHED": (0.025, 0.384, 0.538, 0.053),
    "CKD_COMORBID": (0.040, 0.340, 0.580, 0.040),
    "TB_RIFAMPIN_EXPOSED": (0.025, 0.384, 0.538, 0.053),
}


@dataclass
class GenomicProfile:
    egfr_mut: bool = False
    alk_fusion: bool = False
    kras_mut: bool = False
    tp53_mut: bool = True
    met_amp: bool = False
    stk11_mut: bool = False
    keap1_mut: bool = False
    braf_mut: bool = False
    tmb_mut_mb: float = 8.0
    msi_high: bool = False
    cyp2d6_activity_score: float = 1.0
    cyp3a4_base_activity: float = 1.0

    def __post_init__(self) -> None:
        if self.tmb_mut_mb < 0:
            raise ValueError("tmb_mut_mb must be >= 0")
        if self.cyp2d6_activity_score < 0 or self.cyp2d6_activity_score > 3.0:
            raise ValueError("cyp2d6_activity_score must be within [0, 3]")
        if self.cyp3a4_base_activity <= 0 or self.cyp3a4_base_activity > 4.0:
            raise ValueError("cyp3a4_base_activity must be within (0, 4]")


@dataclass
class TumourProfile:
    cancer_type: str = "NSCLC"
    stage: str = "IV"
    v0_cm3: float = 35.0
    init_frac_sensitive: float = 0.94
    init_frac_persister: float = 0.05
    init_frac_resistant: float = 0.01
    k2_sensitivity_scale: float = 1.0
    baseline_hypoxia: float = 0.35
    chemo_boost: float = 0.0

    def __post_init__(self) -> None:
        if self.v0_cm3 <= 0:
            raise ValueError("v0_cm3 must be > 0")
        s = self.init_frac_sensitive + self.init_frac_persister + self.init_frac_resistant
        if abs(s - 1.0) > 1e-3:
            raise ValueError(f"Initial clone fractions must sum to 1.0 (got {s:.4f})")


@dataclass
class SignallingProfile:
    vegfr2_activity: float = 1.0
    met_activity: float = 1.0
    axl_activity: float = 0.8
    rtk_bypass_score: float = 0.25
    tgfb_baseline: float = 1.0
    mapk_pi3k_score: float = 0.50


@dataclass
class ImmuneProfile:
    pdl1_tps_pct: float = 35.0
    il6_base_pg_ml: float = 6.0
    cd8_baseline: float = 1.0
    treg_baseline: float = 1.0
    ada_susceptible: bool = False
    ada_cl_mult: float = 0.8

    def __post_init__(self) -> None:
        if not (0.0 <= self.pdl1_tps_pct <= 100.0):
            raise ValueError("pdl1_tps_pct must be within [0, 100]")
        if self.il6_base_pg_ml < 0:
            raise ValueError("il6_base_pg_ml must be >= 0")


@dataclass
class MetabolicProfile:
    f_abs_gut: float = 0.86
    i_3a4_inhibition: float = 0.0
    ind_3a4_induction: float = 1.0
    comedication: str = "none"

    def __post_init__(self) -> None:
        if not (0.0 <= self.f_abs_gut <= 1.0):
            raise ValueError("f_abs_gut must be within [0, 1]")
        if not (0.0 <= self.i_3a4_inhibition < 1.0):
            raise ValueError("i_3a4_inhibition must be within [0, 1)")
        if self.ind_3a4_induction < 0.2:
            raise ValueError("ind_3a4_induction must be >= 0.2")


@dataclass
class OrganFunctionProfile:
    liver_reserve: float = 1.0
    renal_rel: float = 1.0         # 1.0 healthy, 0.50 CKD-3, 0.25 CKD-4
    e_alv_base: float = 0.85       # 0.85 healthy, ~0.60 ILD
    fvc0_ml: float = 3200.0
    fib_base: float = 1.0
    pneu_sens: float = 1.0         # 1.0 healthy, ~2.15 ILD
    sbp_baseline_mmhg: float = 122.0
    qtcf_sensitivity: float = 1.0
    bm_reserve: float = 1.0
    gi_sensitivity: float = 1.0
    bbb_integrity: float = 1.0
    is_ild_comorbid: bool = False

    def __post_init__(self) -> None:
        if not (0.05 <= self.renal_rel <= 1.5):
            raise ValueError("renal_rel must be within [0.05, 1.5]")
        if not (0.10 <= self.e_alv_base <= 1.0):
            raise ValueError("e_alv_base must be within [0.10, 1.0]")
        if self.fvc0_ml < 500.0:
            raise ValueError("fvc0_ml must be >= 500 mL")


@dataclass
class PharmacokineticProfile:
    bw_kg: float = 70.0
    height_cm: float = 170.0
    albumin_g_dl: float = 4.0
    flow_modifier: float = 1.0

    def __post_init__(self) -> None:
        if not (25.0 <= self.bw_kg <= 200.0):
            raise ValueError("bw_kg must be within [25, 200]")

    @property
    def bsa_m2(self) -> float:
        """Mosteller BSA formula (m^2)."""
        return math.sqrt((self.height_cm * self.bw_kg) / 3600.0)


@dataclass
class VirtualPatient:
    patient_id: str
    population: str = "CENTRAL_INDIAN"
    age_yr: int = 62
    sex: str = "M"
    data_origin: str = "SYNTHETIC_VIRTUAL_PATIENT"
    genomics: GenomicProfile = field(default_factory=GenomicProfile)
    tumour: TumourProfile = field(default_factory=TumourProfile)
    signalling: SignallingProfile = field(default_factory=SignallingProfile)
    immune: ImmuneProfile = field(default_factory=ImmuneProfile)
    metabolism: MetabolicProfile = field(default_factory=MetabolicProfile)
    organs: OrganFunctionProfile = field(default_factory=OrganFunctionProfile)
    pk: PharmacokineticProfile = field(default_factory=PharmacokineticProfile)

    def __post_init__(self) -> None:
        if self.data_origin != "SYNTHETIC_VIRTUAL_PATIENT":
            raise ValueError(
                "VirtualPatient must be explicitly labeled data_origin='SYNTHETIC_VIRTUAL_PATIENT' "
                "to prevent confusion with actual clinical patient data."
            )

    def to_v33_covariates(self) -> Dict[str, float]:
        """Convert modular digital twin into exact ONCOVEX-7 v3.3 covariate dict."""
        return {
            "BW": float(self.pk.bw_kg),
            "CYP3A4_base": float(self.genomics.cyp3a4_base_activity),
            "CYP2D6_AS": float(self.genomics.cyp2d6_activity_score),
            "I_3A4": float(self.metabolism.i_3a4_inhibition),
            "IND_3A4": float(self.metabolism.ind_3a4_induction),
            "ADA_susceptible": 1.0 if self.immune.ada_susceptible else 0.0,
            "ADA_cl_mult": float(self.immune.ada_cl_mult if self.immune.ada_susceptible else 0.0),
            "k2_scale": float(self.tumour.k2_sensitivity_scale),
            "pneu_sens": float(self.organs.pneu_sens),
            "IL6_base": float(self.immune.il6_base_pg_ml),
            "F_abs_gut": float(self.metabolism.f_abs_gut),
            "e_alv_base": float(self.organs.e_alv_base),
            "chemo_boost": float(self.tumour.chemo_boost),
            "fib_base": float(self.organs.fib_base),
            "renal_rel": float(self.organs.renal_rel),
            # Extended ONCOVEX-8 organ covariates
            "liver_reserve": float(self.organs.liver_reserve),
            "qtcf_sensitivity": float(self.organs.qtcf_sensitivity),
            "bm_reserve": float(self.organs.bm_reserve),
            "gi_sensitivity": float(self.organs.gi_sensitivity),
            "bbb_integrity": float(self.organs.bbb_integrity),
            "sbp_baseline": float(self.organs.sbp_baseline_mmhg),
            "pdl1_tps_pct": float(self.immune.pdl1_tps_pct),
        }

    def to_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        d["pk"]["bsa_m2"] = round(self.pk.bsa_m2, 3)
        return d


class PopulationGenerator:
    """Seed-controlled synthetic cancer patient cohort generator."""

    def __init__(self, seed: int = 20261223) -> None:
        self.seed = seed
        self.rng = np.random.default_rng(seed)

    def _sample_cyp2d6_as(self, population: str) -> float:
        probs = CYP2D6_DIST_BY_POP.get(population, CYP2D6_DIST_BY_POP["CENTRAL_INDIAN"])
        return float(self.rng.choice([0.0, 0.5, 1.0, 2.0], p=probs))

    def generate(
        self,
        n: int,
        population: str = "CENTRAL_INDIAN",
        ild_fraction: Optional[float] = None,
        tb_rifampin_fraction: Optional[float] = None,
        azole_fraction: float = 0.08,
        ckd_fraction: Optional[float] = None,
        id_prefix: str = "VP",
    ) -> List[VirtualPatient]:
        if n <= 0:
            raise ValueError("Population size n must be > 0")
        if population not in VALID_POPULATIONS:
            raise ValueError(f"Unknown population '{population}'. Choose from {VALID_POPULATIONS}")

        if ild_fraction is None:
            ild_fraction = 0.80 if population == "NSCLC_ILD_ENRICHED" else 0.35
        if tb_rifampin_fraction is None:
            tb_rifampin_fraction = 0.90 if population == "TB_RIFAMPIN_EXPOSED" else (
                0.20 if population == "CENTRAL_INDIAN" else 0.05
            )
        if ckd_fraction is None:
            ckd_fraction = 0.85 if population == "CKD_COMORBID" else 0.15

        patients: List[VirtualPatient] = []
        for i in range(n):
            is_ild = bool(self.rng.random() < ild_fraction)
            has_tb = bool(self.rng.random() < tb_rifampin_fraction)
            has_azole = bool((not has_tb) and self.rng.random() < azole_fraction)
            has_ckd = bool(self.rng.random() < ckd_fraction)
            renal_rel = float(self.rng.choice([0.25, 0.50], p=[0.4, 0.6])) if has_ckd else 1.0

            if population in ("SOUTH_INDIAN", "CENTRAL_INDIAN"):
                bw = float(np.clip(self.rng.normal(64.0, 11.0), 42.0, 105.0))
                ht = float(np.clip(self.rng.normal(164.0, 8.5), 145.0, 190.0))
            else:
                bw = float(np.clip(self.rng.normal(74.0, 13.5), 45.0, 125.0))
                ht = float(np.clip(self.rng.normal(171.0, 9.5), 148.0, 198.0))

            cyp2d6 = self._sample_cyp2d6_as(population)
            cyp3a4 = float(np.clip(self.rng.lognormal(0.0, 0.25), 0.45, 2.10))
            k2_scale = float(np.clip(self.rng.lognormal(0.0, 0.28), 0.45, 2.10))
            v0 = float(np.clip(self.rng.lognormal(math.log(35.0), 0.35), 8.0, 120.0))
            pdl1 = float(np.clip(self.rng.beta(1.4, 1.8) * 100.0, 0.0, 100.0))
            il6 = float(np.clip(self.rng.lognormal(math.log(15.0 if is_ild else 6.0), 0.40), 2.0, 60.0))

            comed = "tb_rifampin" if has_tb else ("azole_cyp3a4i" if has_azole else "none")
            sex = str(self.rng.choice(["M", "F"], p=[0.58, 0.42]))
            age = int(np.clip(self.rng.normal(63.0, 9.5), 32, 86))

            vp = VirtualPatient(
                patient_id=f"{id_prefix}-{i+1:04d}",
                population=population,
                age_yr=age,
                sex=sex,
                genomics=GenomicProfile(
                    egfr_mut=bool(self.rng.random() < (0.30 if "INDIAN" in population else 0.15)),
                    alk_fusion=bool(self.rng.random() < 0.05),
                    kras_mut=bool(self.rng.random() < 0.25),
                    tp53_mut=bool(self.rng.random() < 0.55),
                    met_amp=bool(self.rng.random() < 0.12),
                    stk11_mut=bool(self.rng.random() < 0.14),
                    keap1_mut=bool(self.rng.random() < 0.12),
                    braf_mut=bool(self.rng.random() < 0.04),
                    tmb_mut_mb=round(float(np.clip(self.rng.lognormal(math.log(7.5), 0.65), 0.5, 60.0)), 2),
                    msi_high=bool(self.rng.random() < 0.04),
                    cyp2d6_activity_score=cyp2d6,
                    cyp3a4_base_activity=round(cyp3a4, 3),
                ),
                tumour=TumourProfile(
                    cancer_type="NSCLC",
                    stage=str(self.rng.choice(["IIIB", "IV"], p=[0.22, 0.78])),
                    v0_cm3=round(v0, 2),
                    k2_sensitivity_scale=round(k2_scale, 3),
                    baseline_hypoxia=round(float(np.clip(self.rng.normal(0.38, 0.10), 0.10, 0.80)), 3),
                ),
                signalling=SignallingProfile(
                    vegfr2_activity=round(float(np.clip(self.rng.normal(1.0, 0.20), 0.4, 1.8)), 3),
                    met_activity=round(float(np.clip(self.rng.normal(1.0, 0.25), 0.3, 2.0)), 3),
                    axl_activity=round(float(np.clip(self.rng.normal(0.85, 0.20), 0.2, 1.6)), 3),
                    tgfb_baseline=round(float(np.clip(self.rng.normal(1.15 if is_ild else 0.95, 0.15), 0.6, 1.8)), 3),
                ),
                immune=ImmuneProfile(
                    pdl1_tps_pct=round(pdl1, 1),
                    il6_base_pg_ml=round(il6, 2),
                    cd8_baseline=round(float(np.clip(self.rng.normal(1.0, 0.22), 0.3, 1.9)), 3),
                    treg_baseline=round(float(np.clip(self.rng.normal(1.0, 0.20), 0.4, 1.8)), 3),
                    ada_susceptible=bool(self.rng.random() < 0.112),  # anchored to nivolumab 11.2%
                    ada_cl_mult=0.80,
                ),
                metabolism=MetabolicProfile(
                    f_abs_gut=0.86,
                    i_3a4_inhibition=0.65 if has_azole else 0.0,
                    ind_3a4_induction=3.5 if has_tb else 1.0,
                    comedication=comed,
                ),
                organs=OrganFunctionProfile(
                    liver_reserve=round(float(np.clip(self.rng.normal(1.0, 0.10), 0.55, 1.25)), 3),
                    renal_rel=renal_rel,
                    e_alv_base=round(float(np.clip(self.rng.normal(0.62 if is_ild else 0.86, 0.04), 0.45, 0.96)), 3),
                    fvc0_ml=round(float(np.clip(self.rng.normal(2650.0 if is_ild else 3250.0, 260.0), 1700.0, 4400.0)), 1),
                    fib_base=round(float(1.18 if is_ild else 1.0), 3),
                    pneu_sens=round(float(np.clip(self.rng.normal(2.15 if is_ild else 1.0, 0.15), 0.7, 3.0)), 3),
                    sbp_baseline_mmhg=round(float(np.clip(self.rng.normal(124.0, 10.0), 98.0, 152.0)), 1),
                    qtcf_sensitivity=round(float(np.clip(self.rng.normal(1.0, 0.18), 0.6, 1.6)), 3),
                    bm_reserve=round(float(np.clip(self.rng.normal(1.0, 0.12), 0.6, 1.3)), 3),
                    gi_sensitivity=round(float(np.clip(self.rng.normal(1.0, 0.22), 0.5, 1.8)), 3),
                    bbb_integrity=round(float(np.clip(self.rng.normal(1.0, 0.08), 0.7, 1.15)), 3),
                    is_ild_comorbid=is_ild,
                ),
                pk=PharmacokineticProfile(
                    bw_kg=round(bw, 1),
                    height_cm=round(ht, 1),
                ),
            )
            patients.append(vp)
        return patients


def compare_populations(
    cohort_a: Dict[str, Any],
    cohort_b: Dict[str, Any],
    metrics: Optional[List[str]] = None,
    seed: int = 42,
) -> Dict[str, Any]:
    """
    Compare simulation outcome dicts across two synthetic virtual populations.
    Expects {'name': str, 'values': {metric: list[float]}}.
    """
    vals_a = cohort_a.get("values", {})
    vals_b = cohort_b.get("values", {})
    keys = metrics or sorted(set(vals_a.keys()) & set(vals_b.keys()))
    rng = np.random.default_rng(seed)
    comparisons: Dict[str, Any] = {}

    for m in keys:
        a = np.asarray(vals_a.get(m, []), dtype=float)
        b = np.asarray(vals_b.get(m, []), dtype=float)
        if len(a) == 0 or len(b) == 0:
            comparisons[m] = {"error": "empty_sample"}
            continue
        diffs = []
        for _ in range(500):
            sa = rng.choice(a, size=len(a), replace=True)
            sb = rng.choice(b, size=len(b), replace=True)
            diffs.append(float(np.mean(sb) - np.mean(sa)))
        diffs_arr = np.asarray(diffs)
        _, p_val = mannwhitneyu(a, b, alternative="two-sided")
        comparisons[m] = {
            f"{cohort_a['name']}_mean": round(float(np.mean(a)), 3),
            f"{cohort_a['name']}_median": round(float(np.median(a)), 3),
            f"{cohort_b['name']}_mean": round(float(np.mean(b)), 3),
            f"{cohort_b['name']}_median": round(float(np.median(b)), 3),
            "mean_diff_b_minus_a": round(float(np.mean(b) - np.mean(a)), 3),
            "bootstrap_95ci_low": round(float(np.percentile(diffs_arr, 2.5)), 3),
            "bootstrap_95ci_high": round(float(np.percentile(diffs_arr, 97.5)), 3),
            "mann_whitney_p": round(float(p_val), 5),
        }

    return {
        "cohort_a": cohort_a["name"],
        "cohort_b": cohort_b["name"],
        "n_a": len(next(iter(vals_a.values()), [])),
        "n_b": len(next(iter(vals_b.values()), [])),
        "data_origin": "SYNTHETIC_VIRTUAL_POPULATION_COMPARISON",
        "disclaimer": "Synthetic population contrast only; p-values reflect simulated sample size, not clinical significance.",
        "comparisons": comparisons,
    }
