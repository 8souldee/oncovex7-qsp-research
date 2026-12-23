#!/usr/bin/env python3
"""
ONCOVEX-7 v3.2 Honest Audit Engine: Uncapped Overdose, CKD Renal Trap & Shield Penalties
=========================================================================================
Fixes the concrete mathematical bugs found during the v3.1 audit:
  1. Uncapped super-therapeutic chemical toxicity (lung DIILD/ARDS, liver necrosis,
     hypertensive crisis SBP >= 160 mmHg) — prevents overdose from looking falsely safe!
     Crucially: anti-IL-6R blunts CYTOKINE pneumonitis, NOT direct chemical overdose injury.
  2. Tracks min_TGFB (actual suppression trough) alongside peak_TGFB and removes dead ild_flag.
  3. Adds real renal clearance scaling (renal_rel: 1.0 healthy, 0.5 CKD-3, 0.25 CKD-4) to
     stress-test ONCOVEX-X's 60% renal+UGT clearance shift.
  4. Adds explicit shield side-effect flags (TGF-beta valve/bleeding risk when min_TGFB < 0.40,
     IL-6R infection-masking risk, PDE4B GI tolerability) — NO free-lunch drugs!
  5. Keeps ALL tumor-kill parameters strictly FROZEN (zero cheating).

IN-SILICO HYPOTHESIS-GENERATION SIMULATOR ONLY — NOT a real or clinically proven drug.
"""

from __future__ import annotations

import hashlib
import json
from typing import Dict, Tuple

import numpy as np
from scipy.integrate import solve_ivp

import oncovex7_v31_dual_organ as v31

# Re-export indices & profiles for clean reuse
N_STATES_V32 = v31.N_STATES_V31


def rhs_ode_v32(
    t_h: float,
    y: np.ndarray,
    drug: v31.DrugCandidateProfile,
    cov: Dict[str, float],
    flows: Dict[str, float],
    vols: Dict[str, float],
) -> np.ndarray:
    """46-state ODE RHS with uncapped overdose cytotoxicity, renal_rel, & fixed SBP/lung physics."""
    dy = np.zeros(N_STATES_V32, dtype=float)
    bw_scale_cl = (cov["BW"] / 70.0) ** 0.75

    v_s = max(0.0, y[v31.S_T_S])
    v_p = max(0.0, y[v31.S_T_P])
    v_r = max(0.0, y[v31.S_T_R])
    v_tot = v_s + v_p + v_r

    q_tum = min(0.05 * flows["Q_CO"], 0.00035 * v_tot * flows["Q_CO"]) if v_tot > 1e-6 else 0.0
    q_car = flows["Q_car_base"] - q_tum

    kp_org, kp_liv, kp_lun, kp_tum = 1.8, 2.6, 2.2, 2.4
    c_ent = y[v31.S_A_GI_ENT] / vols["GI_ent"]
    c_pv = y[v31.S_A_PV] / vols["PV"]
    c_ven = y[v31.S_A_VEN] / vols["VEN"]
    c_art = y[v31.S_A_ART] / vols["ART"]
    c_lun = y[v31.S_A_LUN] / vols["LUN"]
    c_liv = y[v31.S_A_LIV] / vols["LIV"]
    c_kid = y[v31.S_A_KID] / vols["KID"]
    v_tum_pk = max(0.001, v_tot * 0.001)
    c_tum = (y[v31.S_A_TUM] / v_tum_pk) if v_tot > 1e-6 else 0.0

    c_ent_v = c_ent / kp_org
    c_lun_v = c_lun / kp_lun
    c_liv_v = c_liv / kp_liv
    c_kid_v = c_kid / kp_org
    c_tum_v = (c_tum / kp_tum) if v_tot > 1e-6 else 0.0

    cyp3a4_pool = max(0.05, y[v31.S_CYP3A4_REL])
    i_3a4 = cov["I_3A4"]
    ind_3a4 = cov["IND_3A4"]
    f_abs = cov.get("F_abs_gut", 0.86)
    renal_rel = max(0.10, cov.get("renal_rel", 1.0))  # 1.0 healthy, 0.50 CKD-3, 0.25 CKD-4

    e_gut = max(0.0, min(0.95, drug.E_gut_base * cyp3a4_pool * (1.0 - i_3a4) * ind_3a4))
    f_g = 1.0 - e_gut
    abs_flux = 0.90 * y[v31.S_A_GI_LUM]
    dy[v31.S_A_GI_LUM] = -abs_flux
    dy[v31.S_A_GI_ENT] = f_abs * f_g * abs_flux + flows["Q_gut"] * (c_art - c_ent_v)
    gut_loss = (1.0 - f_abs * f_g) * abs_flux
    dy[v31.S_A_PV] = flows["Q_gut"] * (c_ent_v - c_pv)

    # Clearance partitioning — renal+UGT pathway now responds to kidney function (renal_rel)!
    cl_3a4 = drug.CL_tot_NM_int * drug.fm_3A4 * bw_scale_cl * cyp3a4_pool * (1.0 - i_3a4) * ind_3a4
    cl_2d6 = drug.CL_tot_NM_int * drug.fm_2D6 * bw_scale_cl * cov["CYP2D6_AS"]
    # Split renal+UGT conservatively: 65% renal filtration/secretion (sensitive to CKD), 35% UGT glucuronidation
    cl_ren_ugt = drug.CL_tot_NM_int * drug.fm_ren_ugt * bw_scale_cl * (0.65 * renal_rel + 0.35)

    cu_liv_uM = drug.fu_A * c_liv / kp_liv
    cu_kid_uM = drug.fu_A * c_kid / kp_org
    met_hep = (cl_3a4 + cl_2d6) * cu_liv_uM
    exc_ren = cl_ren_ugt * cu_kid_uM

    dy[v31.S_A_LIV] = flows["Q_liv_art"] * c_art + flows["Q_gut"] * c_pv - flows["Q_liv_tot"] * c_liv_v - met_hep
    dy[v31.S_A_M_HEP] = gut_loss + met_hep
    dy[v31.S_A_KID] = flows["Q_kid"] * (c_art - c_kid_v) - exc_ren
    dy[v31.S_A_M_REN] = exc_ren
    dy[v31.S_A_TUM] = q_tum * (c_art - c_tum_v) if v_tot > 1e-6 else 0.0

    ven_return = flows["Q_liv_tot"] * c_liv_v + flows["Q_kid"] * c_kid_v + q_tum * c_tum_v
    for s_idx, q_val, v_key in [
        (v31.S_A_BRN, flows["Q_brn"], "BRN"), (v31.S_A_MUS, flows["Q_mus"], "MUS"),
        (v31.S_A_ADI, flows["Q_adi"], "ADI"), (v31.S_A_SKN, flows["Q_skn"], "SKN"),
        (v31.S_A_BON, flows["Q_bon"], "BON"), (v31.S_A_CAR, q_car, "CAR"),
    ]:
        c_org_v = (y[s_idx] / vols[v_key]) / kp_org
        dy[s_idx] = q_val * (c_art - c_org_v)
        ven_return += q_val * c_org_v

    dy[v31.S_A_VEN] = ven_return - flows["Q_CO"] * c_ven
    dy[v31.S_A_LUN] = flows["Q_CO"] * (c_ven - c_lun_v)
    dy[v31.S_A_ART] = flows["Q_CO"] * (c_lun_v - c_art)

    # Biologic Drug B + Tumor/Lung TMDD + ADA
    c_b_cen = max(0.0, y[v31.S_B_CEN])
    c_b_per = max(0.0, y[v31.S_B_PER])
    c_b_tum = max(0.0, y[v31.S_B_TUM_IF])
    c_b_lun = max(0.0, y[v31.S_B_LUNG_IF])
    cplx_pd1 = max(0.0, y[v31.S_B_CPLX_PD1])
    cplx_ctla4 = max(0.0, y[v31.S_B_CPLX_CTLA4])
    ada = max(0.0, y[v31.S_ADA])

    ada_drive = 1.0 if (cov["ADA_susceptible"] > 0.5 and t_h >= 504.0 and c_b_cen > 0.1) else 0.0
    dy[v31.S_ADA] = 0.0038 * ada_drive * (1.0 - ada) - 0.0005 * (1.0 - ada_drive) * ada
    cl_b_eff = drug.CL_lin_B * bw_scale_cl * (1.0 + cov["ADA_cl_mult"] * ada)

    tme_norm = float(np.clip(y[v31.S_TME_NORM], 0.0, 1.0))
    sigma_tum_eff = max(0.20, 0.60 * (1.0 - 0.55 * tme_norm))
    v_tum_if = max(0.005, 0.030 * (v_tot / 35.0) ** 0.5) if v_tot > 1e-6 else 0.030

    r_tot_pd1 = 1.50 * (0.5 + 0.5 * max(0.0, y[v31.S_IMM_CD8]))
    r_free_pd1 = max(0.0, r_tot_pd1 - cplx_pd1)
    k_on = 0.36
    k_off_pd1 = drug.Kd_PD1_nM * k_on
    r_tot_ctla4 = 0.90 * (0.4 + 0.6 * max(0.0, y[v31.S_IMM_TREG]))
    r_free_ctla4 = max(0.0, r_tot_ctla4 - cplx_ctla4)
    k_off_ctla4 = drug.Kd_CTLA4_nM * k_on

    dy[v31.S_B_CEN] = (
        -cl_b_eff * c_b_cen - drug.Q_dist_B * (c_b_cen - c_b_per)
        - 0.0032 * ((1.0 - sigma_tum_eff) * c_b_cen - c_b_tum)
        - 0.0045 * ((1.0 - 0.55) * c_b_cen - c_b_lun)
    ) / drug.V_c_B
    dy[v31.S_B_PER] = drug.Q_dist_B * (c_b_cen - c_b_per) / drug.V_p_B
    dy[v31.S_B_TUM_IF] = (
        0.0032 * ((1.0 - sigma_tum_eff) * c_b_cen - c_b_tum) / v_tum_if
        - k_on * c_b_tum * r_free_pd1 + k_off_pd1 * cplx_pd1
        - k_on * c_b_tum * r_free_ctla4 + k_off_ctla4 * cplx_ctla4
    )
    dy[v31.S_B_CPLX_PD1] = k_on * c_b_tum * r_free_pd1 - (k_off_pd1 + 0.035) * cplx_pd1
    dy[v31.S_B_CPLX_CTLA4] = k_on * c_b_tum * r_free_ctla4 - (k_off_ctla4 + 0.055) * cplx_ctla4
    dy[v31.S_B_LUNG_IF] = 0.0045 * ((1.0 - 0.55) * c_b_cen - c_b_lun) / 0.120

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
    dy[v31.S_TME_NORM] = 0.025 * ((0.15 + 0.80 * e_vegfr2) - y[v31.S_TME_NORM])
    hypox_t = float(np.clip(0.65 * (1.0 - 0.65 * tme_norm) * (v_tot / (v_tot + 20.0) if v_tot > 0 else 0.0), 0.05, 0.95))
    dy[v31.S_TME_HYPOX] = 0.030 * (hypox_t - y[v31.S_TME_HYPOX])
    ifp_t = 6.0 + 18.0 * (1.0 - 0.55 * tme_norm) * (v_tot / (v_tot + 30.0) if v_tot > 0 else 0.0)
    dy[v31.S_TME_IFP] = 0.035 * (ifp_t - y[v31.S_TME_IFP])

    # Shared TGF-beta bridge
    tgfb_target = (0.8 + 0.45 * y[v31.S_TME_HYPOX] + 0.35 * max(0.0, y[v31.S_LUNG_M_FIB] - 1.0)) * (1.0 - drug.tgfb_blockade)
    dy[v31.S_TME_TGFB] = 0.020 * (max(0.15, tgfb_target) - y[v31.S_TME_TGFB])
    tgfb_supp = 1.0 / (1.0 + 0.25 * max(0.0, y[v31.S_TME_TGFB] - 0.8))

    # Immune QSP
    icd_drive = 0.8 * e_met + 0.5 * cov.get("chemo_boost", 0.0)
    dy[v31.S_IMM_DC] = 0.030 * ((1.0 + 1.1 * icd_drive + 0.6 * ro_ctla4) - y[v31.S_IMM_DC])
    dy[v31.S_IMM_TREG] = 0.016 * (max(0.25, 1.0 - 0.55 * ro_ctla4) - y[v31.S_IMM_TREG])
    dy[v31.S_IMM_EXH] = 0.020 * (float(np.clip(0.45 * (1.0 - 0.72 * ro_pd1) + 0.25 * y[v31.S_TME_HYPOX], 0.05, 0.90)) - y[v31.S_IMM_EXH])
    cd8_target = max(
        0.2,
        (0.65 + 0.55 * y[v31.S_IMM_DC])
        * (1.0 + 0.95 * ro_pd1 + 0.45 * ro_ctla4)
        * (1.0 + 0.55 * tme_norm)
        * tgfb_supp
        / (0.55 + 0.45 * y[v31.S_IMM_TREG]),
    )
    dy[v31.S_IMM_CD8] = 0.012 * (cd8_target - y[v31.S_IMM_CD8])
    dy[v31.S_IMM_IFNG] = 0.060 * (max(0.2, y[v31.S_IMM_CD8] * (1.0 - 0.65 * y[v31.S_IMM_EXH])) - y[v31.S_IMM_IFNG])

    # Dynamic IL-6 -> CYP3A4 Phenoconversion
    il6_prod = (
        0.14 * cov["IL6_base"]
        + 0.18 * (v_tot / 100.0)
        + 0.65 * max(0.0, y[v31.S_IMM_IFNG] - 1.0) * (0.2 + 0.8 * ro_pd1)
    )
    dy[v31.S_IL6] = il6_prod - 0.14 * y[v31.S_IL6]
    il6_eff = max(0.0, y[v31.S_IL6] - 5.0) * (1.0 - drug.il6_blockade)
    supp = 0.65 * il6_eff / (28.0 + il6_eff)
    dy[v31.S_CYP3A4_REL] = 0.020 * (cov["CYP3A4_base"] * (1.0 - supp) - y[v31.S_CYP3A4_REL])

    # FROZEN 3-Clone Simeoni Tumor Evolution
    lam0 = 0.0068 / 24.0
    lam1 = 0.95 / 24.0
    k2_scale = cov["k2_scale"]
    tki_kill = (drug.k_kill_tki_d / 24.0) * k2_scale * (e_met + 0.35 * cov.get("chemo_boost", 0.0))
    imm_eff = max(0.0, (y[v31.S_IMM_IFNG] - 0.45) / 2.2)
    imm_kill = (drug.k_kill_imm_d / 24.0) * k2_scale * imm_eff * (1.0 + drug.syn_tki_imm * tme_norm * e_vegfr2)
    tot_kill_s = tki_kill + imm_kill

    if v_tot > 1e-9:
        denom = (1.0 + (lam0 * v_tot / lam1) ** 12.0) ** (1.0 / 12.0)
        g_s, g_p, g_r = lam0 * v_s / denom, lam0 * v_p / denom, lam0 * v_r / denom
    else:
        g_s = g_p = g_r = 0.0

    mu_sp, mu_ps, mu_pr = 2.0e-4 / 24.0, 2.0e-5 / 24.0, 3.0e-5 / 24.0
    dy[v31.S_T_S] = g_s - tot_kill_s * v_s - mu_sp * v_s + mu_ps * v_p
    dy[v31.S_T_P] = g_p + mu_sp * v_s - (mu_ps + mu_pr) * v_p - (0.22 * tki_kill + 0.30 * imm_kill) * v_p
    dy[v31.S_T_R] = g_r + mu_pr * v_p - (0.02 * tki_kill + 0.25 * imm_kill) * v_r

    # --- FIX 1: UNCAPPED OVERDOSE SYSTEMIC TOXICITY ---
    # Liver: Hill drive in therapeutic range + acute oxidative hepatocyte necrosis above 2x EC50
    alt_hill = 10.5 * (cu_liv_nM ** 2) / (drug.EC50_ALT_nM ** 2 + cu_liv_nM ** 2)
    alt_overdose = 18.0 * (max(0.0, cu_liv_nM - 1.5 * drug.EC50_ALT_nM) / drug.EC50_ALT_nM) ** 1.15
    alt_ir = 0.65 * max(0.0, y[v31.S_IMM_IFNG] - 1.0) * (0.25 + 0.75 * ro_ctla4) / 3.0
    alt_drive = min(120.0, 1.0 + alt_hill + alt_overdose + alt_ir)  # up to ~2,880 U/L acute liver failure!
    dy[v31.S_TOX_ALT] = 0.015 * (24.0 * alt_drive - y[v31.S_TOX_ALT])

    dy[v31.S_TOX_ANC] = 0.025 * (4.2 / (1.0 + 0.008 * cu_art_nM + 1.8 * cov.get("chemo_boost", 0.0)) - y[v31.S_TOX_ANC])

    # SBP: FIX impossible 156 mmHg cap! Now can realistically cross >=160 mmHg Grade 3 HTN!
    sbp_target = min(230.0, 122.0 + 44.0 * cu_art_nM / (45.0 + cu_art_nM) + 0.045 * max(0.0, cu_art_nM - 100.0))
    dy[v31.S_TOX_SBP] = 0.030 * (sbp_target - y[v31.S_TOX_SBP])

    # --- FIX 2: UNCAPPED DIRECT CHEMICAL LUNG OVERDOSE INJURY (UNSHIELDABLE BY IL-6R!) ---
    ici_lung_drive = 0.18 * ro_lun_pd1 * max(0.0, y[v31.S_IMM_IFNG] - 0.6) * cov["pneu_sens"] * (1.0 - 0.65 * drug.il6_blockade)
    tki_lung_hill = 0.40 * (cu_lun_nM / (140.0 + cu_lun_nM)) * cov["pneu_sens"]
    # Direct oxidative / alveolar cytotoxic injury (DIILD / ARDS) above ~140 nM unbound lung exposure
    tki_lung_overdose = 0.85 * (max(0.0, cu_lun_nM - 140.0) / 140.0) ** 1.15 * cov["pneu_sens"]
    tki_lung_drive = tki_lung_hill + tki_lung_overdose

    k_inj = (0.0035 * (0.15 / 0.85)) * (1.0 + 0.9 * tki_lung_drive + 0.8 * ici_lung_drive)
    dy[v31.S_LUNG_E_ALV] = 0.0035 * (1.0 + 0.25 * drug.pde4b_antifib) * (1.0 - y[v31.S_LUNG_E_ALV]) - k_inj * y[v31.S_LUNG_E_ALV]

    fib_drive = (1.0 + 1.6 * max(0.0, 0.85 - y[v31.S_LUNG_E_ALV]) + 0.45 * max(0.0, y[v31.S_TME_TGFB] - 0.8)) * (1.0 - 0.50 * drug.pde4b_antifib)
    fib_base = cov.get("fib_base", 1.0)
    dy[v31.S_LUNG_M_FIB] = 0.0040 * (fib_base * fib_drive - y[v31.S_LUNG_M_FIB])
    dy[v31.S_LUNG_C_ECM] = 0.0028 * (y[v31.S_LUNG_M_FIB] * (1.0 - 0.35 * drug.pde4b_antifib) - y[v31.S_LUNG_C_ECM])

    # FVC decline: removed dead ild_flag; added acute ARDS/edema FVC penalty if E_ALV drops below 0.70!
    base_loss_day = 0.08 + 0.509 * (1.0 if cov["pneu_sens"] > 1.3 else 0.0)
    ecm_excess = max(0.5, y[v31.S_LUNG_C_ECM] ** 1.15)
    ards_loss_day = 2.8 * max(0.0, 0.70 - y[v31.S_LUNG_E_ALV])  # direct overdose alveolar edema loss!
    dy[v31.S_LUNG_FVC] = -((base_loss_day * ecm_excess * (1.0 - 0.38 * drug.pde4b_antifib)) + ards_loss_day) / 24.0

    # Pneumonitis index amplified by cytokine drive, direct chemical overdose injury & ECM stiffness
    stiff_mult = 1.0 + 0.35 * max(0.0, y[v31.S_LUNG_C_ECM] - 1.0)
    pneu_target = min(10.0, 0.50 * (1.0 + tki_lung_drive + ici_lung_drive + 2.5 * max(0.0, cov["e_alv_base"] - y[v31.S_LUNG_E_ALV])) * stiff_mult)
    dy[v31.S_TOX_PNEU] = 0.018 * (pneu_target - y[v31.S_TOX_PNEU])

    return dy


def check_v32_gates(drug: v31.DrugCandidateProfile = v31.DRUG_CANDIDATE_ONCOVEX_X) -> Dict:
    flows, vols = v31.get_flows_and_volumes(70.0)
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
        "IL6_base": 5.0, "F_abs_gut": 0.86, "e_alv_base": 0.85, "chemo_boost": 0.0,
        "fib_base": 1.0, "renal_rel": 1.0,
    }
    y0 = v31.make_initial_state_46()
    dose_umol = (80.0 * 1000.0) / drug.MW_A
    y0[v31.S_A_GI_LUM] += dose_umol
    y0[v31.S_B_CEN] += (3.0 * 70.0 * 1e6 / drug.MW_B) / drug.V_c_B
    sol = solve_ivp(rhs_ode_v32, (0.0, 72.0), y0, args=(drug, cov, flows, vols), method="BDF", rtol=1e-10, atol=1e-14)
    if not sol.success:
        raise RuntimeError(f"v3.2 gate failed: {sol.message}")
    molar_drift = abs(float(np.sum(sol.y[0:17, -1])) - dose_umol) / dose_umol
    dy600 = rhs_ode_v32(600.0, sol.y[:, -1], drug, cov, flows, vols)
    inactive = [i for i in range(N_STATES_V32) if dy600[i] == 0.0]
    return {
        "n_states": N_STATES_V32,
        "active_states": N_STATES_V32 - len(inactive),
        "inactive_states": inactive,
        "flow_closure_error_L_h": float(flow_err),
        "molar_drift_72h": float(molar_drift),
    }


def simulate_patient_v32(
    drug: v31.DrugCandidateProfile,
    cov: Dict[str, float],
    dose_a_mg: float = 80.0,
    dose_b_mg_kg: float = 3.0,
    days: int = 168,
    v0_cm3: float = 35.0,
    fvc0_ml: float = 3200.0,
    rtol: float = 1e-4,
    atol: float = 1e-7,
) -> Dict:
    flows, vols = v31.get_flows_and_volumes(cov["BW"])
    y = v31.make_initial_state_46(
        v0_cm3=v0_cm3, il6_base=cov["IL6_base"], cyp3a4_base=cov["CYP3A4_base"],
        e_alv_base=cov["e_alv_base"], fvc0_ml=fvc0_ml, fib_base=cov.get("fib_base", 1.0),
    )
    dose_a_umol = (dose_a_mg * 1000.0) / drug.MW_A
    dose_b_nM = (dose_b_mg_kg * cov["BW"] * 1e6 / drug.MW_B) / drug.V_c_B
    cum_umol = 0.0
    v_hist = [v0_cm3]
    peak_alt, peak_pneu, peak_sbp = 24.0, 0.5, 122.0
    peak_ecm, peak_tgfb, min_tgfb = float(y[v31.S_LUNG_C_ECM]), float(y[v31.S_TME_TGFB]), float(y[v31.S_TME_TGFB])
    min_e_alv = float(y[v31.S_LUNG_E_ALV])
    nadir_anc = 4.2

    for day in range(days):
        if dose_a_mg > 0:
            y[v31.S_A_GI_LUM] += dose_a_umol
            cum_umol += dose_a_umol
        if dose_b_mg_kg > 0 and (day % 21 == 0):
            y[v31.S_B_CEN] += dose_b_nM
        sol = solve_ivp(rhs_ode_v32, (day * 24.0, (day + 1) * 24.0), y, args=(drug, cov, flows, vols), method="BDF", rtol=rtol, atol=atol, max_step=24.0)
        if not sol.success:
            raise RuntimeError(f"v3.2 BDF failed on day {day}: {sol.message}")
        y = np.maximum(0.0, sol.y[:, -1])
        v_hist.append(float(y[v31.S_T_S] + y[v31.S_T_P] + y[v31.S_T_R]))
        peak_alt = max(peak_alt, float(y[v31.S_TOX_ALT]))
        peak_pneu = max(peak_pneu, float(y[v31.S_TOX_PNEU]))
        peak_sbp = max(peak_sbp, float(y[v31.S_TOX_SBP]))
        peak_ecm = max(peak_ecm, float(y[v31.S_LUNG_C_ECM]))
        peak_tgfb = max(peak_tgfb, float(y[v31.S_TME_TGFB]))
        min_tgfb = min(min_tgfb, float(y[v31.S_TME_TGFB]))
        min_e_alv = min(min_e_alv, float(y[v31.S_LUNG_E_ALV]))
        nadir_anc = min(nadir_anc, float(y[v31.S_TOX_ANC]))

    d_ratio = (np.array(v_hist) / max(1e-6, v0_cm3)) ** (1.0 / 3.0)
    end_dd = float(100.0 * (d_ratio[-1] - 1.0))
    is_orr = float(100.0 * (np.min(d_ratio[min(14, len(d_ratio) - 1):]) - 1.0)) <= -30.0
    molar_drift = (abs(float(np.sum(y[0:17])) - cum_umol) / cum_umol) if cum_umol > 0 else 0.0
    fvc_loss_yr = (float(y[v31.S_LUNG_FVC]) - fvc0_ml) * (365.0 / days)

    # Real shield side-effect flags (NO free-lunch shields!)
    tgfb_oversupp_risk = min_tgfb < 0.40  # systemic TGF-beta cardiac valve / bleeding / autoimmunity concern
    il6r_infection_mask_risk = drug.il6_blockade >= 0.50
    pde4b_gi_burden_risk = drug.pde4b_antifib >= 0.40

    safe_win = bool(
        is_orr
        and peak_alt < 200.0
        and peak_pneu < 2.2
        and peak_sbp < 160.0
        and nadir_anc >= 1.0
    )
    strict_audited_win = bool(safe_win and not tgfb_oversupp_risk)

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
        "min_E_ALV": round(min_e_alv, 3),
        "peak_ECM_scar": round(peak_ecm, 3),
        "peak_TGFB": round(peak_tgfb, 3),
        "min_TGFB": round(min_tgfb, 3),
        "tgfb_oversupp_risk": bool(tgfb_oversupp_risk),
        "il6r_infection_mask_risk": bool(il6r_infection_mask_risk),
        "pde4b_gi_burden_risk": bool(pde4b_gi_burden_risk),
        "fvc_change_mL_yr": round(fvc_loss_yr, 1),
        "molar_drift": float(f"{molar_drift:.3e}"),
        "safe_win": safe_win,
        "strict_audited_win": strict_audited_win,
    }


def canonical_sha256(payload: Dict) -> str:
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()
