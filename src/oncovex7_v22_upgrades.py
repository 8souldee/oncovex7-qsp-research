"""
ONCOVEX-7 v2.2 Upgrades: Whole-Body Safety, Survivability, Indian PGx & Co-Medication
=====================================================================================
Extends src/oncovex7_v2.py cleanly without modifying any frozen v2.0/v2.1 physics.

New verified capabilities:
  1. Whole-body adverse-event panel anchored to CheckMate 9ER (PMC9590624) & FDA NDA 203756:
       - Diarrhea / colitis risk (TKI + CTLA-4 synergy)
       - Hand-foot skin reaction / PPE risk (VEGFR2/c-MET exposure)
       - Hypothyroidism risk (ICI + VEGFR2)
       - Cardiac QTcF prolongation (+ms; NDA 203756 range +10 to +15 ms at typical exposure)
  2. Continuous 12-mo / 24-mo PFS & OS survivability model driven by ODE tumor response,
     resistant clone burden (V_R), IL-6 inflammation, and multi-organ toxicity burden.
  3. Published population CYP2D6 phenotype distributions:
       - European default (v1/v2 baseline)
       - South Indian (PubMed 16880622: n=447 TN/KL/KA/AP; PM 0.6%)
       - Central Indian (Frontiers Pharmacol 2025: 46.2% non-normal, UM 5.3%)
"""

from __future__ import annotations

import math
from typing import Dict, List, Optional

import numpy as np
from scipy.stats import lognorm, norm, qmc

import oncovex7_v2 as m


# Published CYP2D6 phenotype cumulative cutoffs [PM, IM, NM, UM]
POPULATION_CYP2D6 = {
    "EUROPEAN_DEFAULT": {
        "PM": 0.045, "IM": 0.355, "NM": 0.568, "UM": 0.032,
        "source": "v1.3.2 / European reference cohort",
    },
    "SOUTH_INDIAN": {
        "PM": 0.006, "IM": 0.240, "NM": 0.714, "UM": 0.040,
        "source": "PubMed 16880622 (n=447: TN/KL/KA/AP; PM *4/*4 & *4/*5 = 0.6%)",
    },
    "CENTRAL_INDIAN": {
        "PM": 0.025, "IM": 0.384, "NM": 0.538, "UM": 0.053,
        "source": "Frontiers Pharmacol 2025 (10.3389/fphar.2025.1697866: 46.2% non-NM, UM 5.3%)",
    },
}


def compute_whole_body_safety(sim_res: Dict, dose_a_mg: float, dose_b_mg_kg: float) -> Dict:
    """
    Computes whole-body organ safety metrics anchored to CheckMate 9ER (PMC9590624)
    and Cabozantinib FDA NDA 203756 (+10-15 ms QTcF prolongation).
    Exposure proxy scales monotonically with hepatic ALT drive & peak SBP signal.
    """
    # Relative systemic TKI exposure proxy (1.0 ~= standard 80 mg QD typical NM)
    exp_proxy = max(0.0, (sim_res["peak_SBP"] - 122.0) / 25.0) if dose_a_mg > 0 else 0.0
    ici_on = 1.0 if dose_b_mg_kg > 0 else 0.0

    # Anchored CheckMate 9ER Gr3+ benchmarks: diarrhea 7%, PPE 8%, any-grade thyroid 34%
    p_gr3_diarrhea = float(np.clip(0.01 + 0.048 * (exp_proxy ** 1.35) + 0.018 * ici_on, 0.0, 0.65))
    p_gr3_ppe = float(np.clip(0.005 + 0.072 * (exp_proxy ** 1.5), 0.0, 0.65))
    p_thyroid_any = float(np.clip(0.02 + 0.14 * exp_proxy + 0.19 * ici_on, 0.0, 0.85))
    # FDA NDA 203756 QTcF prolongation: +10 to +15 ms at standard exposure
    delta_qtcf_ms = float(np.clip(12.5 * (exp_proxy ** 0.85), 0.0, 45.0))
    qtcf_warning = delta_qtcf_ms >= 20.0

    # Whole-body safety penalty score [0..1] combining ODE organ injuries + expanded profile
    tox_penalty = float(np.clip(
        0.30 * (1.0 if sim_res["gr3_ALT"] else 0.0)
        + 0.35 * (1.0 if sim_res["gr3_PNEU"] else 0.0)
        + 0.20 * (1.0 if sim_res["gr3_ANC"] else 0.0)
        + 0.15 * (1.0 if sim_res["gr3_HTN"] else 0.0)
        + 0.30 * p_gr3_diarrhea
        + 0.25 * p_gr3_ppe
        + (0.20 if qtcf_warning else 0.0),
        0.0,
        1.0,
    ))

    # Strict whole-body safe responder: tumor shrinks >=30% AND no severe ALT/PNEU/ANC/HTN/QTcF
    whole_body_safe_win = bool(
        sim_res["is_ORR"]
        and (not sim_res["gr3_ALT"])
        and (not sim_res["gr3_PNEU"])
        and (not sim_res["gr3_ANC"])
        and (not sim_res["gr3_HTN"])
        and (not qtcf_warning)
    )

    return {
        "exp_proxy": round(exp_proxy, 3),
        "p_gr3_diarrhea_pct": round(100.0 * p_gr3_diarrhea, 1),
        "p_gr3_ppe_pct": round(100.0 * p_gr3_ppe, 1),
        "p_thyroid_any_pct": round(100.0 * p_thyroid_any, 1),
        "delta_qtcf_ms": round(delta_qtcf_ms, 1),
        "qtcf_warning_ge20ms": qtcf_warning,
        "whole_body_tox_score": round(tox_penalty, 3),
        "whole_body_safe_win": whole_body_safe_win,
    }


def compute_survivability_profile(sim_res: Dict, wb_safety: Dict) -> Dict:
    """
    Computes continuous 12-mo / 24-mo PFS & OS survival probabilities and expected
    median PFS/OS proxy directly from ODE outcomes (tumor shrinkage, resistant clone V_R,
    IL-6 inflammation, and whole-body toxicity burden).
    """
    dd = sim_res["end_d_change_pct"]  # negative = shrinkage
    vr_frac = sim_res["v_end_R"] / max(1e-3, sim_res["v_end_cm3"])
    il6_norm = max(0.0, (sim_res["peak_IL6"] - 5.0) / 35.0)
    tox = wb_safety["whole_body_tox_score"]

    # Monthly progression hazard (anchored: Placebo ~0.18/mo -> mPFS ~3.8 mo; RP2D ~0.045/mo -> mPFS ~15.4 mo)
    # Clamped safely so survival stays physically bounded.
    h_pfs_base = 0.088
    log_hr_pfs = 0.022 * dd + 0.85 * min(1.0, vr_frac * 8.0) + 0.16 * il6_norm + 0.35 * tox
    h_pfs = float(np.clip(h_pfs_base * math.exp(log_hr_pfs), 0.015, 0.45))

    # Monthly OS hazard (anchored: Placebo ~0.055/mo -> mOS ~12.6 mo; strong responder ~0.014/mo -> mOS ~49 mo)
    h_os_base = 0.032
    log_hr_os = 0.016 * dd + 0.45 * min(1.0, vr_frac * 8.0) + 0.22 * il6_norm + 0.65 * tox
    h_os = float(np.clip(h_os_base * math.exp(log_hr_os), 0.008, 0.22))

    # Mild Weibull shape k=1.15 for PFS, k=1.10 for OS (captures late resistance/tox tail)
    k_pfs, k_os = 1.15, 1.10
    pfs_12 = math.exp(-((h_pfs * 12.0) ** k_pfs))
    pfs_24 = math.exp(-((h_pfs * 24.0) ** k_pfs))
    os_12 = math.exp(-((h_os * 12.0) ** k_os))
    os_24 = math.exp(-((h_os * 24.0) ** k_os))
    mpfs_mo = (math.log(2.0) ** (1.0 / k_pfs)) / h_pfs
    mos_mo = (math.log(2.0) ** (1.0 / k_os)) / h_os

    return {
        "PFS_12mo_pct": round(100.0 * pfs_12, 1),
        "PFS_24mo_pct": round(100.0 * pfs_24, 1),
        "OS_12mo_pct": round(100.0 * os_12, 1),
        "OS_24mo_pct": round(100.0 * os_24, 1),
        "expected_mPFS_mo": round(mpfs_mo, 2),
        "expected_mOS_mo": round(mos_mo, 2),
        "monthly_hazard_PFS": round(h_pfs, 4),
        "monthly_hazard_OS": round(h_os, 4),
    }


def generate_population_cohort(
    n_patients: int,
    p: m.ParamRegistryV2,
    population: str = "SOUTH_INDIAN",
    seed: Optional[int] = None,
    fragile_lung_frac: float = 0.40,
    tb_rifampin_frac: float = 0.25,
) -> List[Dict]:
    """Generates a reproducible LHS cohort using published regional CYP2D6 distributions."""
    if population not in POPULATION_CYP2D6:
        raise ValueError(f"Unknown population '{population}'. Choose from {list(POPULATION_CYP2D6)}")
    dist = POPULATION_CYP2D6[population]
    c_pm = dist["PM"]
    c_im = c_pm + dist["IM"]
    c_nm = c_im + dist["NM"]

    rng_seed = p.master_seed if seed is None else seed
    sampler = qmc.LatinHypercube(d=9, seed=rng_seed)
    u = np.clip(sampler.random(n=n_patients), 1e-4, 1.0 - 1e-4)

    bw = np.clip(norm.ppf(u[:, 0], loc=68.0 if "INDIAN" in population else 75.0, scale=13.0), 42.0, 120.0)
    v0 = np.clip(lognorm.ppf(u[:, 1], s=0.40, scale=35.0), 10.0, 110.0)
    cyp3a4 = np.clip(lognorm.ppf(u[:, 2], s=0.34, scale=0.95), 0.30, 2.30)
    k2_scale = np.clip(lognorm.ppf(u[:, 3], s=0.30, scale=1.0), 0.45, 2.10)
    il6_base = np.clip(lognorm.ppf(u[:, 4], s=0.50, scale=6.5), 1.5, 40.0)

    patients = []
    for i in range(n_patients):
        up = u[i, 5]
        if up < c_pm:
            pheno, as_val = "PM", 0.0
        elif up < c_im:
            pheno, as_val = "IM", 0.5
        elif up < c_nm:
            pheno, as_val = "NM", 1.0
        else:
            pheno, as_val = "UM", 2.0

        ada_susc = 1.0 if u[i, 6] < p.ADA_incidence else 0.0
        fragile = u[i, 7] < fragile_lung_frac
        on_rifampin = u[i, 8] < tb_rifampin_frac

        patients.append({
            "subject_id": f"{population[:3]}-{i+1:03d}",
            "population": population,
            "bw_kg": float(bw[i]),
            "v0_cm3": float(v0[i]),
            "cyp3a4_base": float(cyp3a4[i]),
            "k2_scale": float(k2_scale[i]),
            "il6_base": float(il6_base[i]),
            "cyp2d6_pheno": pheno,
            "cyp2d6_as": float(as_val),
            "ada_susceptible": ada_susc,
            "ada_cl_mult": 0.80 if ada_susc > 0.5 else 0.0,
            "lung_group": "Fragile_ILD" if fragile else "Normal",
            "pneu_sens": 2.15 if fragile else 1.0,
            "e_alv_base": 0.62 if fragile else 0.85,
            "tb_rifampin": bool(on_rifampin),
        })
    return patients
