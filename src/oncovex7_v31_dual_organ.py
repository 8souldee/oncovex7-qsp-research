#!/usr/bin/env python3
"""
ONCOVEX-7 v3.1 & Candidate ONCOVEX-X: Upgraded 46-State Dual Cancer-Lung QSP-PBPK Lab
=====================================================================================
IN-SILICO HYPOTHESIS-GENERATION & CANDIDATE-PROFILE SIMULATOR (NOT a clinical drug).

Structural upgrades over v2.0/v3.0 (42 -> 46 active ODE states, 0 dead placeholders):
  LUNG (FIBROVEX-coupled fibrosis + irILD structural loop):
    - S40 LUNG_E_ALV   : alveolar epithelial integrity (0..1)
    - S41 LUNG_M_FIB   : activated myofibroblast pool (drives collagen scarring!)
    - S42 LUNG_C_ECM   : extracellular matrix / collagen (drives FVC decline & lung stiffness!)
    - S43 LUNG_FVC_ML  : Forced Vital Capacity (mL; baseline 3200 mL healthy / 2650 mL ILD)
    - S44 TOX_PNEU     : immune-related pneumonitis index (amplified by M_FIB/C_ECM stiffness!)
  CANCER (shared TGF-beta tumor-fibrosis continuum, PMC11970718 / MDPI Cells 2026):
    - S45 TME_TGFB     : shared TGF-beta immunosuppressive & pro-fibrotic bridge state!
                         Simultaneously suppresses CD8+ T-cell infiltration in TUMOR
                         AND activates myofibroblasts (M_FIB) in LUNG!

New rationally engineered in-silico candidate profile: **ONCOVEX-X**
  (Tumor kill constants k_kill_tki_d & k_kill_imm_d strictly FROZEN — zero cheating!)
  1. OX-TKI (metabolic redesign): shifts clearance from 75% CYP3A4 / 20% CYP2D6 / 5% renal
     -> 30% CYP3A4 / 10% CYP2D6 / 60% renal+UGT (eliminates rifampin & azole DDI traps!)
  2. OX-TriShield: adds IL-6R blockade (0.80) + selective TGF-beta axis moderation (0.55)
     + PDE4B-like lung antifibrotic (nerandomilast-inspired, FDA 2025) to soothe lungs!
"""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import asdict, dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.stats import lognorm, norm, qmc

# =============================================================================
# 46-STATE INDEX MAP (0-based; 46/46 ACTIVE)
# =============================================================================
# Small Molecule Drug A (umol) — 17 states
S_A_GI_LUM, S_A_GI_ENT, S_A_PV = 0, 1, 2
S_A_VEN, S_A_ART, S_A_LUN, S_A_LIV, S_A_KID, S_A_TUM = 3, 4, 5, 6, 7, 8
S_A_BRN, S_A_MUS, S_A_ADI, S_A_SKN, S_A_BON, S_A_CAR = 9, 10, 11, 12, 13, 14
S_A_M_HEP, S_A_M_REN = 15, 16

# Dynamic IL-6 -> CYP3A4 Phenoconversion — 2 states
S_IL6, S_CYP3A4_REL = 17, 18

# Biologic Drug B (nM; unitless ADA) — 7 states
S_B_CEN, S_B_PER, S_B_TUM_IF = 19, 20, 21
S_B_CPLX_PD1, S_B_CPLX_CTLA4, S_B_LUNG_IF, S_ADA = 22, 23, 24, 25

# Tumor Clones (cm^3) & TME — 6 states
S_T_S, S_T_P, S_T_R = 26, 27, 28
S_TME_NORM, S_TME_HYPOX, S_TME_IFP = 29, 30, 31

# Immune QSP Cycle — 5 states
S_IMM_DC, S_IMM_CD8, S_IMM_TREG, S_IMM_IFNG, S_IMM_EXH = 32, 33, 34, 35, 36

# Systemic Safety — 3 states
S_TOX_ALT, S_TOX_ANC, S_TOX_SBP = 37, 38, 39

# Upgraded Dual-Organ Cancer <-> Lung Structural Bridge — 6 states (NEW!)
S_LUNG_E_ALV = 40    # alveolar epithelial integrity (0..1)
S_LUNG_M_FIB = 41    # activated myofibroblast pool (FIBROVEX bridge)
S_LUNG_C_ECM = 42    # collagen / ECM scarring (stiffens lung & cuts FVC)
S_LUNG_FVC = 43      # Forced Vital Capacity (mL)
S_TOX_PNEU = 44      # checkpoint pneumonitis / irILD index
S_TME_TGFB = 45      # shared TGF-beta tumor-evasion & lung-fibrosis bridge!

N_STATES_V31 = 46


@dataclass(frozen=True)
class DrugCandidateProfile:
    """Explicit in-silico drug profile (FROZEN tumor kill physics across candidates!)."""
    name: str
    description: str
    MW_A: float = 520.0
    fu_A: float = 0.08
    # Metabolic clearance fractions (must sum to 1.0)
    fm_3A4: float = 0.75
    fm_2D6: float = 0.20
    fm_ren_ugt: float = 0.05
    CL_tot_NM_int: float = 48.0   # L/h total unbound intrinsic CL (frozen baseline)
    E_gut_base: float = 0.22      # gut CYP3A4 first-pass extraction
    # Safety selectivity margin (higher EC50_ALT_nM = cleaner liver profile)
    EC50_ALT_nM: float = 165.0
    # Lung-protecting & shared TGF-beta axis modulation
    il6_blockade: float = 0.0     # tocilizumab-like anti-IL-6R (0..0.85)
    tgfb_blockade: float = 0.0    # selective alpha-v-beta-6/8 or localized TGF-beta moderation (0..0.60)
    pde4b_antifib: float = 0.0    # nerandomilast-inspired PDE4B antifibrotic (0..0.70)
    # FROZEN efficacy parameters (identical across old vs new drug!)
    k_kill_tki_d: float = 0.0056
    k_kill_imm_d: float = 0.0033
    syn_tki_imm: float = 0.20
    IC50_VEGFR2_nM: float = 14.0
    IC50_MET_nM: float = 22.0
    # Biologic (identical Nivolumab-anchored PopPK)
    MW_B: float = 150000.0
    CL_lin_B: float = 0.0085
    V_c_B: float = 3.20
    V_p_B: float = 4.72
    Q_dist_B: float = 0.022
    Kd_PD1_nM: float = 0.50
    Kd_CTLA4_nM: float = 1.20
    # Tag clearly
    status: str = "IN_SILICO_HYPOTHESIS"


# Legacy v2.0 baseline drug pair
DRUG_LEGACY_ONCOVEX7 = DrugCandidateProfile(
    name="ONCOVEX-7 (Legacy v2)",
    description="Oral VEGFR2/c-MET/AXL TKI (75% CYP3A4 / 20% CYP2D6) + PD-1/CTLA-4 bispecific (no lung/TGFb shield)",
    fm_3A4=0.75, fm_2D6=0.20, fm_ren_ugt=0.05,
    E_gut_base=0.22, EC50_ALT_nM=165.0,
    il6_blockade=0.0, tgfb_blockade=0.0, pde4b_antifib=0.0,
)

# New rationally engineered in-silico hypothesis candidate
DRUG_CANDIDATE_ONCOVEX_X = DrugCandidateProfile(
    name="ONCOVEX-X (Designed v3.1)",
    description=(
        "Redesigned metabolic TKI (30% CYP3A4 / 10% CYP2D6 / 60% renal+UGT, 1.4x cleaner liver EC50) "
        "+ PD-1/CTLA-4 bispecific + IL-6R shield (0.80) + selective TGF-beta moderation (0.55) "
        "+ PDE4B antifibrotic add-on (0.60, nerandomilast-inspired). Tumor kill rates FROZEN."
    ),
    fm_3A4=0.30, fm_2D6=0.10, fm_ren_ugt=0.60,
    E_gut_base=0.08, EC50_ALT_nM=230.0,
    il6_blockade=0.80, tgfb_blockade=0.55, pde4b_antifib=0.60,
)

# Pure metabolic-only control (proves DDI benefit independently!)
DRUG_OX_TKI_ONLY = DrugCandidateProfile(
    name="OX-TKI Only (Metabolic Fix)",
    description="Same metabolic redesign (30/10/60) & EC50_ALT=230 nM, WITHOUT IL-6R/TGF-beta/PDE4B lung shields",
    fm_3A4=0.30, fm_2D6=0.10, fm_ren_ugt=0.60,
    E_gut_base=0.08, EC50_ALT_nM=230.0,
    il6_blockade=0.0, tgfb_blockade=0.0, pde4b_antifib=0.0,
)


def get_flows_and_volumes(bw: float) -> Tuple[Dict[str, float], Dict[str, float]]:
    sw = bw / 70.0
    sf = sw ** 0.75
    q_co = 330.0 * sf
    q_liv_art = 0.060 * q_co
    q_gut = 0.190 * q_co
    q_kid = 0.200 * q_co
    q_brn = 0.120 * q_co
    q_mus = 0.170 * q_co
    q_adi = 0.050 * q_co
    q_skn = 0.050 * q_co
    q_bon = 0.050 * q_co
    q_car_base = q_co - (q_liv_art + q_gut + q_kid + q_brn + q_mus + q_adi + q_skn + q_bon)
    flows = {
        "Q_CO": q_co, "Q_liv_art": q_liv_art, "Q_gut": q_gut, "Q_liv_tot": q_liv_art + q_gut,
        "Q_kid": q_kid, "Q_brn": q_brn, "Q_mus": q_mus, "Q_adi": q_adi,
        "Q_skn": q_skn, "Q_bon": q_bon, "Q_car_base": q_car_base,
    }
    vols = {
        "GI_ent": 0.65 * sw, "PV": 0.08 * sw, "VEN": 3.40 * sw, "ART": 1.60 * sw,
        "LUN": 0.53 * sw, "LIV": 1.75 * sw, "KID": 0.31 * sw, "BRN": 1.40 * sw,
        "MUS": 28.0 * sw, "ADI": 14.5 * sw, "SKN": 3.30 * sw, "BON": 4.20 * sw, "CAR": 5.20 * sw,
    }
    return flows, vols


def make_initial_state_46(
    v0_cm3: float = 35.0,
    il6_base: float = 5.0,
    cyp3a4_base: float = 1.0,
    e_alv_base: float = 0.85,
    fvc0_ml: float = 3200.0,
    fib_base: float = 1.0,
    tgfb_base: float = 1.0,
) -> np.ndarray:
    y = np.zeros(N_STATES_V31, dtype=float)
    y[S_IL6] = il6_base
    y[S_CYP3A4_REL] = cyp3a4_base
    y[S_T_S] = 0.9980 * v0_cm3
    y[S_T_P] = 0.0019 * v0_cm3
    y[S_T_R] = 0.0001 * v0_cm3
    y[S_TME_NORM] = 0.15
    y[S_TME_HYPOX] = 0.65
    y[S_TME_IFP] = 18.0
    y[S_IMM_DC] = 1.0
    y[S_IMM_CD8] = 1.0
    y[S_IMM_TREG] = 1.0
    y[S_IMM_IFNG] = 1.0
    y[S_IMM_EXH] = 0.45
    y[S_TOX_ALT] = 24.0
    y[S_TOX_ANC] = 4.2
    y[S_TOX_SBP] = 122.0
    y[S_LUNG_E_ALV] = e_alv_base
    y[S_LUNG_M_FIB] = fib_base
    y[S_LUNG_C_ECM] = fib_base
    y[S_LUNG_FVC] = fvc0_ml
    y[S_TOX_PNEU] = 0.50
    y[S_TME_TGFB] = tgfb_base
    return y


def rhs_ode_46(
    t_h: float,
    y: np.ndarray,
    drug: DrugCandidateProfile,
    cov: Dict[str, float],
    flows: Dict[str, float],
    vols: Dict[str, float],
) -> np.ndarray:
    dy = np.zeros(N_STATES_V31, dtype=float)
    bw_scale_cl = (cov["BW"] / 70.0) ** 0.75

    v_s = max(0.0, y[S_T_S])
    v_p = max(0.0, y[S_T_P])
    v_r = max(0.0, y[S_T_R])
    v_tot = v_s + v_p + v_r

    q_tum = min(0.05 * flows["Q_CO"], 0.00035 * v_tot * flows["Q_CO"]) if v_tot > 1e-6 else 0.0
    q_car = flows["Q_car_base"] - q_tum

    kp_org, kp_liv, kp_lun, kp_tum = 1.8, 2.6, 2.2, 2.4
    c_ent = y[S_A_GI_ENT] / vols["GI_ent"]
    c_pv = y[S_A_PV] / vols["PV"]
    c_ven = y[S_A_VEN] / vols["VEN"]
    c_art = y[S_A_ART] / vols["ART"]
    c_lun = y[S_A_LUN] / vols["LUN"]
    c_liv = y[S_A_LIV] / vols["LIV"]
    c_kid = y[S_A_KID] / vols["KID"]
    v_tum_pk = max(0.001, v_tot * 0.001)
    c_tum = (y[S_A_TUM] / v_tum_pk) if v_tot > 1e-6 else 0.0

    c_ent_v = c_ent / kp_org
    c_lun_v = c_lun / kp_lun
    c_liv_v = c_liv / kp_liv
    c_kid_v = c_kid / kp_org
    c_tum_v = (c_tum / kp_tum) if v_tot > 1e-6 else 0.0

    cyp3a4_pool = max(0.05, y[S_CYP3A4_REL])
    i_3a4 = cov["I_3A4"]
    ind_3a4 = cov["IND_3A4"]
    f_abs = cov.get("F_abs_gut", 0.86)

    # Gut extraction scales with drug.E_gut_base (OX-TKI cuts gut CYP3A4 first-pass!)
    e_gut = max(0.0, min(0.95, drug.E_gut_base * cyp3a4_pool * (1.0 - i_3a4) * ind_3a4))
    f_g = 1.0 - e_gut
    abs_flux = 0.90 * y[S_A_GI_LUM]
    dy[S_A_GI_LUM] = -abs_flux
    dy[S_A_GI_ENT] = f_abs * f_g * abs_flux + flows["Q_gut"] * (c_art - c_ent_v)
    gut_loss = (1.0 - f_abs * f_g) * abs_flux
    dy[S_A_PV] = flows["Q_gut"] * (c_ent_v - c_pv)

    # Redesigned clearance partitioning (Legacy 75/20/5 vs ONCOVEX-X 30/10/60)
    cl_3a4 = drug.CL_tot_NM_int * drug.fm_3A4 * bw_scale_cl * cyp3a4_pool * (1.0 - i_3a4) * ind_3a4
    cl_2d6 = drug.CL_tot_NM_int * drug.fm_2D6 * bw_scale_cl * cov["CYP2D6_AS"]
    cl_ren_ugt = drug.CL_tot_NM_int * drug.fm_ren_ugt * bw_scale_cl
    cu_liv_uM = drug.fu_A * c_liv / kp_liv
    cu_kid_uM = drug.fu_A * c_kid / kp_org
    # Route 100% of eliminated mass to explicit sinks (exact conservation!)
    met_hep = (cl_3a4 + cl_2d6) * cu_liv_uM
    exc_ren = cl_ren_ugt * cu_kid_uM

    dy[S_A_LIV] = flows["Q_liv_art"] * c_art + flows["Q_gut"] * c_pv - flows["Q_liv_tot"] * c_liv_v - met_hep
    dy[S_A_M_HEP] = gut_loss + met_hep
    dy[S_A_KID] = flows["Q_kid"] * (c_art - c_kid_v) - exc_ren
    dy[S_A_M_REN] = exc_ren
    dy[S_A_TUM] = q_tum * (c_art - c_tum_v) if v_tot > 1e-6 else 0.0

    ven_return = flows["Q_liv_tot"] * c_liv_v + flows["Q_kid"] * c_kid_v + q_tum * c_tum_v
    for s_idx, q_val, v_key in [
        (S_A_BRN, flows["Q_brn"], "BRN"), (S_A_MUS, flows["Q_mus"], "MUS"),
        (S_A_ADI, flows["Q_adi"], "ADI"), (S_A_SKN, flows["Q_skn"], "SKN"),
        (S_A_BON, flows["Q_bon"], "BON"), (S_A_CAR, q_car, "CAR"),
    ]:
        c_org_v = (y[s_idx] / vols[v_key]) / kp_org
        dy[s_idx] = q_val * (c_art - c_org_v)
        ven_return += q_val * c_org_v

    dy[S_A_VEN] = ven_return - flows["Q_CO"] * c_ven
    dy[S_A_LUN] = flows["Q_CO"] * (c_ven - c_lun_v)
    dy[S_A_ART] = flows["Q_CO"] * (c_lun_v - c_art)

    # Biologic Drug B + Tumor/Lung TMDD + ADA
    c_b_cen = max(0.0, y[S_B_CEN])
    c_b_per = max(0.0, y[S_B_PER])
    c_b_tum = max(0.0, y[S_B_TUM_IF])
    c_b_lun = max(0.0, y[S_B_LUNG_IF])
    cplx_pd1 = max(0.0, y[S_B_CPLX_PD1])
    cplx_ctla4 = max(0.0, y[S_B_CPLX_CTLA4])
    ada = max(0.0, y[S_ADA])

    ada_drive = 1.0 if (cov["ADA_susceptible"] > 0.5 and t_h >= 504.0 and c_b_cen > 0.1) else 0.0
    dy[S_ADA] = 0.0038 * ada_drive * (1.0 - ada) - 0.0005 * (1.0 - ada_drive) * ada
    cl_b_eff = drug.CL_lin_B * bw_scale_cl * (1.0 + cov["ADA_cl_mult"] * ada)

    tme_norm = float(np.clip(y[S_TME_NORM], 0.0, 1.0))
    sigma_tum_eff = max(0.20, 0.60 * (1.0 - 0.55 * tme_norm))
    v_tum_if = max(0.005, 0.030 * (v_tot / 35.0) ** 0.5) if v_tot > 1e-6 else 0.030

    r_tot_pd1 = 1.50 * (0.5 + 0.5 * max(0.0, y[S_IMM_CD8]))
    r_free_pd1 = max(0.0, r_tot_pd1 - cplx_pd1)
    k_on = 0.36
    k_off_pd1 = drug.Kd_PD1_nM * k_on
    r_tot_ctla4 = 0.90 * (0.4 + 0.6 * max(0.0, y[S_IMM_TREG]))
    r_free_ctla4 = max(0.0, r_tot_ctla4 - cplx_ctla4)
    k_off_ctla4 = drug.Kd_CTLA4_nM * k_on

    dy[S_B_CEN] = (
        -cl_b_eff * c_b_cen - drug.Q_dist_B * (c_b_cen - c_b_per)
        - 0.0032 * ((1.0 - sigma_tum_eff) * c_b_cen - c_b_tum)
        - 0.0045 * ((1.0 - 0.55) * c_b_cen - c_b_lun)
    ) / drug.V_c_B
    dy[S_B_PER] = drug.Q_dist_B * (c_b_cen - c_b_per) / drug.V_p_B
    dy[S_B_TUM_IF] = (
        0.0032 * ((1.0 - sigma_tum_eff) * c_b_cen - c_b_tum) / v_tum_if
        - k_on * c_b_tum * r_free_pd1 + k_off_pd1 * cplx_pd1
        - k_on * c_b_tum * r_free_ctla4 + k_off_ctla4 * cplx_ctla4
    )
    dy[S_B_CPLX_PD1] = k_on * c_b_tum * r_free_pd1 - (k_off_pd1 + 0.035) * cplx_pd1
    dy[S_B_CPLX_CTLA4] = k_on * c_b_tum * r_free_ctla4 - (k_off_ctla4 + 0.055) * cplx_ctla4
    dy[S_B_LUNG_IF] = 0.0045 * ((1.0 - 0.55) * c_b_cen - c_b_lun) / 0.120

    ro_pd1 = cplx_pd1 / (r_tot_pd1 + 1e-12)
    ro_ctla4 = cplx_ctla4 / (r_tot_ctla4 + 1e-12)
    ro_lun_pd1 = c_b_lun / (drug.Kd_PD1_nM + c_b_lun)

    cu_tum_nM = 1000.0 * drug.fu_A * c_tum / kp_tum
    cu_lun_nM = 1000.0 * drug.fu_A * c_lun / kp_lun
    cu_liv_nM = 1000.0 * cu_liv_uM
    cu_art_nM = 1000.0 * drug.fu_A * c_art

    e_vegfr2 = cu_tum_nM / (drug.IC50_VEGFR2_nM + cu_tum_nM)
    e_met = cu_tum_nM / (drug.IC50_MET_nM + cu_tum_nM)

    # TME Dynamics
    dy[S_TME_NORM] = 0.025 * ((0.15 + 0.80 * e_vegfr2) - y[S_TME_NORM])
    hypox_t = float(np.clip(0.65 * (1.0 - 0.65 * tme_norm) * (v_tot / (v_tot + 20.0) if v_tot > 0 else 0.0), 0.05, 0.95))
    dy[S_TME_HYPOX] = 0.030 * (hypox_t - y[S_TME_HYPOX])
    ifp_t = 6.0 + 18.0 * (1.0 - 0.55 * tme_norm) * (v_tot / (v_tot + 30.0) if v_tot > 0 else 0.0)
    dy[S_TME_IFP] = 0.035 * (ifp_t - y[S_TME_IFP])

    # SHARED TGF-BETA BRIDGE (links tumor immune exclusion <-> pulmonary fibrosis!)
    tgfb_target = (0.8 + 0.45 * y[S_TME_HYPOX] + 0.35 * max(0.0, y[S_LUNG_M_FIB] - 1.0)) * (1.0 - drug.tgfb_blockade)
    dy[S_TME_TGFB] = 0.020 * (max(0.15, tgfb_target) - y[S_TME_TGFB])
    tgfb_supp = 1.0 / (1.0 + 0.25 * max(0.0, y[S_TME_TGFB] - 0.8))

    # Immune QSP (TGF-beta dampens CD8+ CTL slightly; moderating TGF-beta relieves suppression!)
    icd_drive = 0.8 * e_met + 0.5 * cov.get("chemo_boost", 0.0)
    dy[S_IMM_DC] = 0.030 * ((1.0 + 1.1 * icd_drive + 0.6 * ro_ctla4) - y[S_IMM_DC])
    dy[S_IMM_TREG] = 0.016 * (max(0.25, 1.0 - 0.55 * ro_ctla4) - y[S_IMM_TREG])
    dy[S_IMM_EXH] = 0.020 * (float(np.clip(0.45 * (1.0 - 0.72 * ro_pd1) + 0.25 * y[S_TME_HYPOX], 0.05, 0.90)) - y[S_IMM_EXH])
    cd8_target = max(
        0.2,
        (0.65 + 0.55 * y[S_IMM_DC])
        * (1.0 + 0.95 * ro_pd1 + 0.45 * ro_ctla4)
        * (1.0 + 0.55 * tme_norm)
        * tgfb_supp
        / (0.55 + 0.45 * y[S_IMM_TREG]),
    )
    dy[S_IMM_CD8] = 0.012 * (cd8_target - y[S_IMM_CD8])
    dy[S_IMM_IFNG] = 0.060 * (max(0.2, y[S_IMM_CD8] * (1.0 - 0.65 * y[S_IMM_EXH])) - y[S_IMM_IFNG])

    # Dynamic IL-6 -> CYP3A4 Phenoconversion
    il6_prod = (
        0.14 * cov["IL6_base"]
        + 0.18 * (v_tot / 100.0)
        + 0.65 * max(0.0, y[S_IMM_IFNG] - 1.0) * (0.2 + 0.8 * ro_pd1)
    )
    dy[S_IL6] = il6_prod - 0.14 * y[S_IL6]
    il6_eff = max(0.0, y[S_IL6] - 5.0) * (1.0 - drug.il6_blockade)
    supp = 0.65 * il6_eff / (28.0 + il6_eff)
    dy[S_CYP3A4_REL] = 0.020 * (cov["CYP3A4_base"] * (1.0 - supp) - y[S_CYP3A4_REL])

    # FROZEN 3-Clone (S/P/R) Simeoni Tumor Evolution (IDENTICAL kill rates for legacy & ONCOVEX-X!)
    lam0 = 0.0068 / 24.0
    lam1 = 0.95 / 24.0
    k2_scale = cov["k2_scale"]
    tki_kill = (drug.k_kill_tki_d / 24.0) * k2_scale * (e_met + 0.35 * cov.get("chemo_boost", 0.0))
    imm_eff = max(0.0, (y[S_IMM_IFNG] - 0.45) / 2.2)
    imm_kill = (drug.k_kill_imm_d / 24.0) * k2_scale * imm_eff * (1.0 + drug.syn_tki_imm * tme_norm * e_vegfr2)
    tot_kill_s = tki_kill + imm_kill

    if v_tot > 1e-9:
        denom = (1.0 + (lam0 * v_tot / lam1) ** 12.0) ** (1.0 / 12.0)
        g_s, g_p, g_r = lam0 * v_s / denom, lam0 * v_p / denom, lam0 * v_r / denom
    else:
        g_s = g_p = g_r = 0.0

    mu_sp, mu_ps, mu_pr = 2.0e-4 / 24.0, 2.0e-5 / 24.0, 3.0e-5 / 24.0
    dy[S_T_S] = g_s - tot_kill_s * v_s - mu_sp * v_s + mu_ps * v_p
    dy[S_T_P] = g_p + mu_sp * v_s - (mu_ps + mu_pr) * v_p - (0.22 * tki_kill + 0.30 * imm_kill) * v_p
    dy[S_T_R] = g_r + mu_pr * v_p - (0.02 * tki_kill + 0.25 * imm_kill) * v_r

    # Systemic safety (ALT, ANC, SBP)
    alt_drive = (
        1.0
        + 10.5 * (cu_liv_nM ** 2) / (drug.EC50_ALT_nM ** 2 + cu_liv_nM ** 2)
        + 0.65 * max(0.0, y[S_IMM_IFNG] - 1.0) * (0.25 + 0.75 * ro_ctla4) / 3.0
    )
    dy[S_TOX_ALT] = 0.015 * (24.0 * alt_drive - y[S_TOX_ALT])
    dy[S_TOX_ANC] = 0.025 * (4.2 / (1.0 + 0.008 * cu_art_nM + 1.8 * cov.get("chemo_boost", 0.0)) - y[S_TOX_ANC])
    dy[S_TOX_SBP] = 0.030 * ((122.0 + 34.0 * cu_art_nM / (45.0 + cu_art_nM)) - y[S_TOX_SBP])

    # UPGRADED LUNG STRUCTURAL LOOP (E_ALV <-> M_FIB <-> C_ECM -> FVC & irILD!)
    ici_lung_drive = 0.18 * ro_lun_pd1 * max(0.0, y[S_IMM_IFNG] - 0.6) * cov["pneu_sens"] * (1.0 - 0.65 * drug.il6_blockade)
    tki_lung_drive = 0.40 * (cu_lun_nM / (140.0 + cu_lun_nM)) * cov["pneu_sens"]
    k_inj = (0.0035 * (0.15 / 0.85)) * (1.0 + 0.9 * tki_lung_drive + 0.8 * ici_lung_drive)
    dy[S_LUNG_E_ALV] = 0.0035 * (1.0 + 0.25 * drug.pde4b_antifib) * (1.0 - y[S_LUNG_E_ALV]) - k_inj * y[S_LUNG_E_ALV]

    # Myofibroblast activation driven by epithelial injury + shared TGF-beta; calmed by PDE4B & IL-6R!
    fib_drive = (1.0 + 1.6 * max(0.0, 0.85 - y[S_LUNG_E_ALV]) + 0.45 * max(0.0, y[S_TME_TGFB] - 0.8)) * (1.0 - 0.50 * drug.pde4b_antifib)
    fib_base = cov.get("fib_base", 1.0)
    dy[S_LUNG_M_FIB] = 0.0040 * (fib_base * fib_drive - y[S_LUNG_M_FIB])
    dy[S_LUNG_C_ECM] = 0.0028 * (y[S_LUNG_M_FIB] * (1.0 - 0.35 * drug.pde4b_antifib) - y[S_LUNG_C_ECM])

    # FVC decline (mL/day): mild (~0.10 mL/d) in healthy lung, ~0.589 mL/d (-215 mL/yr) in ILD!
    ild_flag = max(0.0, cov.get("fib_base", 1.0) - 0.9)
    base_loss_day = 0.08 + 0.509 * (1.0 if cov["pneu_sens"] > 1.3 else 0.0)
    ecm_excess = max(0.5, y[S_LUNG_C_ECM] ** 1.15)
    dy[S_LUNG_FVC] = -(base_loss_day / 24.0) * ecm_excess * (1.0 - 0.38 * drug.pde4b_antifib) * (1.0 + 0.0 * ild_flag)

    # Pneumonitis index amplified by BOTH cytokine drive AND fibrotic ECM stiffness
    stiff_mult = 1.0 + 0.35 * max(0.0, y[S_LUNG_C_ECM] - 1.0)
    pneu_target = 0.50 * (1.0 + tki_lung_drive + ici_lung_drive + 2.5 * max(0.0, cov["e_alv_base"] - y[S_LUNG_E_ALV])) * stiff_mult
    dy[S_TOX_PNEU] = 0.018 * (pneu_target - y[S_TOX_PNEU])

    return dy


def check_v31_verification_gates(drug: DrugCandidateProfile = DRUG_CANDIDATE_ONCOVEX_X) -> Dict:
    """ASME V&V 40 verification gate for the upgraded 46-state dual cancer-lung ODE system."""
    flows, vols = get_flows_and_volumes(70.0)
    flow_err = abs(
        flows["Q_CO"] - (
            flows["Q_liv_art"] + flows["Q_gut"] + flows["Q_kid"]
            + flows["Q_brn"] + flows["Q_mus"] + flows["Q_adi"]
            + flows["Q_skn"] + flows["Q_bon"] + flows["Q_car_base"]
        )
    )
    cov = {
        "BW": 70.0, "CYP3A4_base": 1.0, "CYP2D6_AS": 1.0, "I_3A4": 0.0, "IND_3A4": 1.0,
        "ADA_susceptible": 1.0, "ADA_cl_mult": 0.8, "k2_scale": 1.0, "pneu_sens": 1.0,
        "IL6_base": 5.0, "F_abs_gut": 0.86, "e_alv_base": 0.85, "chemo_boost": 0.0, "fib_base": 1.0,
    }
    y0 = make_initial_state_46()
    dose_umol = (80.0 * 1000.0) / drug.MW_A
    y0[S_A_GI_LUM] += dose_umol
    y0[S_B_CEN] += (3.0 * 70.0 * 1e6 / drug.MW_B) / drug.V_c_B

    sol = solve_ivp(rhs_ode_46, (0.0, 72.0), y0, args=(drug, cov, flows, vols), method="BDF", rtol=1e-10, atol=1e-14)
    if not sol.success:
        raise RuntimeError(f"v3.1 verification solve failed: {sol.message}")
    molar_drift = abs(float(np.sum(sol.y[0:17, -1])) - dose_umol) / dose_umol

    dy600 = rhs_ode_46(600.0, sol.y[:, -1], drug, cov, flows, vols)
    inactive = [i for i in range(N_STATES_V31) if dy600[i] == 0.0]
    return {
        "n_states": N_STATES_V31,
        "active_states": N_STATES_V31 - len(inactive),
        "inactive_states": inactive,
        "flow_closure_error_L_h": float(flow_err),
        "molar_drift_72h": float(molar_drift),
        "cyp_fraction_sum": round(drug.fm_3A4 + drug.fm_2D6 + drug.fm_ren_ugt, 6),
    }


def simulate_patient_46(
    drug: DrugCandidateProfile,
    cov: Dict[str, float],
    dose_a_mg: float = 80.0,
    dose_b_mg_kg: float = 3.0,
    days: int = 168,
    v0_cm3: float = 35.0,
    fvc0_ml: float = 3200.0,
    rtol: float = 1e-4,
    atol: float = 1e-7,
) -> Dict:
    flows, vols = get_flows_and_volumes(cov["BW"])
    y = make_initial_state_46(
        v0_cm3=v0_cm3, il6_base=cov["IL6_base"], cyp3a4_base=cov["CYP3A4_base"],
        e_alv_base=cov["e_alv_base"], fvc0_ml=fvc0_ml, fib_base=cov.get("fib_base", 1.0),
    )
    dose_a_umol = (dose_a_mg * 1000.0) / drug.MW_A
    dose_b_nM = (dose_b_mg_kg * cov["BW"] * 1e6 / drug.MW_B) / drug.V_c_B
    cum_umol = 0.0
    v_hist = [v0_cm3]
    peak_alt, peak_pneu, peak_sbp, peak_ecm, peak_tgfb = 24.0, 0.5, 122.0, y[S_LUNG_C_ECM], y[S_TME_TGFB]
    min_cyp = float(y[S_CYP3A4_REL])
    nadir_anc = 4.2

    for day in range(days):
        if dose_a_mg > 0:
            y[S_A_GI_LUM] += dose_a_umol
            cum_umol += dose_a_umol
        if dose_b_mg_kg > 0 and (day % 21 == 0):
            y[S_B_CEN] += dose_b_nM
        sol = solve_ivp(rhs_ode_46, (day * 24.0, (day + 1) * 24.0), y, args=(drug, cov, flows, vols), method="BDF", rtol=rtol, atol=atol, max_step=24.0)
        if not sol.success:
            raise RuntimeError(f"v3.1 BDF failed on day {day}: {sol.message}")
        y = np.maximum(0.0, sol.y[:, -1])
        v_hist.append(float(y[S_T_S] + y[S_T_P] + y[S_T_R]))
        peak_alt = max(peak_alt, float(y[S_TOX_ALT]))
        peak_pneu = max(peak_pneu, float(y[S_TOX_PNEU]))
        peak_sbp = max(peak_sbp, float(y[S_TOX_SBP]))
        peak_ecm = max(peak_ecm, float(y[S_LUNG_C_ECM]))
        peak_tgfb = max(peak_tgfb, float(y[S_TME_TGFB]))
        min_cyp = min(min_cyp, float(y[S_CYP3A4_REL]))
        nadir_anc = min(nadir_anc, float(y[S_TOX_ANC]))

    d_ratio = (np.array(v_hist) / max(1e-6, v0_cm3)) ** (1.0 / 3.0)
    end_dd = float(100.0 * (d_ratio[-1] - 1.0))
    post_base = d_ratio[min(14, len(d_ratio) - 1):]
    is_orr = float(100.0 * (np.min(post_base) - 1.0)) <= -30.0
    molar_drift = (abs(float(np.sum(y[0:17])) - cum_umol) / cum_umol) if cum_umol > 0 else 0.0
    # Annualized FVC decline (mL/yr)
    fvc_loss_yr = (float(y[S_LUNG_FVC]) - fvc0_ml) * (365.0 / days)

    return {
        "drug": drug.name,
        "end_d_change_pct": round(end_dd, 2),
        "is_ORR": bool(is_orr),
        "peak_ALT": round(peak_alt, 1),
        "gr3_ALT": bool(peak_alt >= 200.0),
        "peak_PNEU": round(peak_pneu, 3),
        "gr3_PNEU": bool(peak_pneu >= 2.2),
        "peak_SBP": round(peak_sbp, 1),
        "gr3_HTN": bool(peak_sbp >= 160.0),
        "nadir_ANC": round(nadir_anc, 2),
        "gr3_ANC": bool(nadir_anc < 1.0),
        "peak_ECM_scar": round(peak_ecm, 3),
        "peak_TGFB": round(peak_tgfb, 3),
        "fvc_change_mL_yr": round(fvc_loss_yr, 1),
        "min_CYP3A4_rel": round(min_cyp, 3),
        "v_end_R": round(float(y[S_T_R]), 4),
        "molar_drift": float(f"{molar_drift:.3e}"),
        "safe_win": bool(is_orr and peak_alt < 200.0 and peak_pneu < 2.2 and peak_sbp < 160.0 and nadir_anc >= 1.0),
    }


def canonical_sha256(payload: Dict) -> str:
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()
