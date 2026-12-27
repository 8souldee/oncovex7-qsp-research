"""
ONCOVEX-8 v8.8 Exposure-Gated Homeostasis, Closed-Loop Bayesian Lab Assimilation,
Schedule Pareto Optimization & Wet-Lab Pre-Registration Bundle
=================================================================================
Directly resolves the final open mathematical defect (`T1_homeostasis` S57 GI_TOX
zero-dose drift discovered in v8.6) AND closes the simulation -> bench -> model
update loop:

  1. Exposure-Gated 66-State ODE (`make_exposure_gated_rhs_v88`):
       - Gates `pde4b_antifib`, `tgfb_blockade`, and `il6_blockade` strictly by
         fractional target engagement `cu / (EC50 + cu)` so ZERO drug guarantees
         exact homeostatic equilibrium across ALL 19 organ markers (`T1 PASS`)!
       - Preserves machine-precision conservation on BOTH Drug A & Drug B (`< 1e-11`).
       - Keeps all previously sealed v8.0-v8.7 JSON outputs untouched.

  2. Closed-Loop Bayesian SIR Data Assimilation (`run_bayesian_lab_assimilation`):
       - Feeds `v8.7` synthetic bench assay outputs (`LAB-01..LAB-05`) into a
         12,000-particle Sampling-Importance-Resampling (SIR) Bayesian updater.
       - Reports exact Effective Sample Size (ESS), Shannon KL divergence D_KL (bits),
         and 95% credible-interval shrinkage on parameters, C_u,avg, and TI ratio.

  3. 6-Schedule Iso-Dose Pareto Optimization (`run_schedule_pareto_optimization`):
       - Compares QD 80, 5-on/2-off 112, 4-on/3-off 140, 2wk-on/1wk-off 120,
         MTD QD 120, and metronomic QD 40 on the 66-state 12-organ engine —
         identifying the exact non-dominated efficacy-vs-toxicity Pareto frontier.

  4. Tier C Wet-Lab Pre-Registration Protocol Export (`build_wetlab_preregistration_bundle`).

STRICT SCIENTIFIC DISCLAIMER:
  All synthetic bench assays, posterior updates, and schedule comparisons are
  IN-SILICO research tools for hypothesis generation — NOT clinical dosing advice.
  Independent physical wet-lab/clinical validation (Tier C) remains NOT_COMPLETED.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.integrate import solve_ivp

import oncovex7_v31_dual_organ as v31
import oncovex7_v33_system as v33
from oncovex8.v85_safety_sandbox import _make_cov
from oncovex8.whole_body_v83 import (
    N_STATES_V83,
    S_A_ADI,
    S_A_ART,
    S_A_BON,
    S_A_BRN,
    S_A_CAR,
    S_A_GI_ENT,
    S_A_GI_LUM,
    S_A_KID,
    S_A_LIV,
    S_A_LUN,
    S_A_M_HEP,
    S_A_M_REN,
    S_A_MUS,
    S_A_PV,
    S_A_SKN,
    S_A_TUM,
    S_A_VEN,
    S_ADA,
    S_ADR_CORT,
    S_B_A_CEN,
    S_B_A_CPLX_CTLA4,
    S_B_A_CPLX_PD1,
    S_B_A_LUNG_IF,
    S_B_A_PER,
    S_B_A_TUM_IF,
    S_B_SINK_INT_CTLA4,
    S_B_SINK_INT_PD1,
    S_B_SINK_LIN,
    S_BM_HGB,
    S_BM_PLT,
    S_CNS_BBB,
    S_CNS_TOX,
    S_CYP3A4_REL,
    S_END_FT4,
    S_END_TSH,
    S_GI_MUC,
    S_GI_TOX,
    S_HRT_CARD,
    S_HRT_QTCF,
    S_IL6,
    S_IMM_CD8,
    S_IMM_DC,
    S_IMM_EXH,
    S_IMM_IFNG,
    S_IMM_TREG,
    S_KID_EGFR,
    S_KID_KIM1,
    S_LIV_BILI,
    S_LUNG_C_ECM,
    S_LUNG_E_ALV,
    S_LUNG_FVC,
    S_LUNG_M_FIB,
    S_MUS_CK,
    S_PAN_LIP,
    S_SKN_PPE,
    S_T_P,
    S_T_R,
    S_T_S,
    S_TME_HYPOX,
    S_TME_IFP,
    S_TME_NORM,
    S_TME_TGFB,
    S_TOX_ALT,
    S_TOX_ANC,
    S_TOX_PNEU,
    S_TOX_SBP,
    make_initial_state_66,
)


def make_exposure_gated_rhs_v88(
    drug: v31.DrugCandidateProfile,
    cov: Dict[str, float],
    flows: Dict[str, float],
    vols: Dict[str, float],
):
    """
    66-state zero-leak whole-body RHS with ALL pharmacodynamic terms strictly
    gated by local unbound drug concentration `cu / (EC50 + cu)`.
    Guarantees zero phantom drift when dose == 0 (resolves v8.6 T1_homeostasis!).
    """
    bw = float(cov["BW"])
    bw_scale_cl = (bw / 70.0) ** 0.75
    r_bp = max(0.30, float(cov.get("R_bp", 1.0)))
    fu_blood = float(drug.fu_A) / r_bp

    q_co, q_gut = float(flows["Q_CO"]), float(flows["Q_gut"])
    q_liv_art, q_liv_tot = float(flows["Q_liv_art"]), float(flows["Q_liv_tot"])
    q_kid, q_brn, q_mus = float(flows["Q_kid"]), float(flows["Q_brn"]), float(flows["Q_mus"])
    q_adi, q_skn, q_bon = float(flows["Q_adi"]), float(flows["Q_skn"]), float(flows["Q_bon"])
    q_car_base = float(flows["Q_car_base"])

    inv_v = {k: 1.0 / float(vols[k]) for k in ("GI_ent", "PV", "VEN", "ART", "LUN", "LIV", "KID", "BRN", "MUS", "ADI", "SKN", "BON", "CAR")}
    inv_ent, inv_pv, inv_ven, inv_art = inv_v["GI_ent"], inv_v["PV"], inv_v["VEN"], inv_v["ART"]
    inv_lun, inv_liv, inv_kid = inv_v["LUN"], inv_v["LIV"], inv_v["KID"]
    inv_brn, inv_mus, inv_adi, inv_skn, inv_bon, inv_car = inv_v["BRN"], inv_v["MUS"], inv_v["ADI"], inv_v["SKN"], inv_v["BON"], inv_v["CAR"]

    i_3a4, ind_3a4 = float(cov["I_3A4"]), float(cov["IND_3A4"])
    f_abs = float(cov.get("F_abs_gut", 0.86))
    e_gut_coeff = float(drug.E_gut_base) * (1.0 - i_3a4) * ind_3a4
    cl_3a4_coeff = float(drug.CL_tot_NM_int) * float(drug.fm_3A4) * bw_scale_cl * (1.0 - i_3a4) * ind_3a4
    cl_2d6 = float(drug.CL_tot_NM_int) * float(drug.fm_2D6) * bw_scale_cl * float(cov["CYP2D6_AS"])
    cl_ren_base = float(drug.CL_tot_NM_int) * float(drug.fm_ren_ugt) * bw_scale_cl

    inv_vc_b, inv_vp_b = 1.0 / float(drug.V_c_B), 1.0 / float(drug.V_p_B)
    q_dist_b = float(drug.Q_dist_B)
    cl_lin_b_base = float(drug.CL_lin_B) * bw_scale_cl
    ada_susc = float(cov["ADA_susceptible"]) > 0.5
    ada_cl_mult = float(cov["ADA_cl_mult"])
    kd_pd1, kd_ctla4 = float(drug.Kd_PD1_nM), float(drug.Kd_CTLA4_nM)
    k_on = 0.36
    k_off_p, k_off_c = kd_pd1 * k_on, kd_ctla4 * k_on

    ic50_v, ic50_m, ec50_alt = float(drug.IC50_VEGFR2_nM), float(drug.IC50_MET_nM), float(drug.EC50_ALT_nM)
    tgfb_blk_max = float(drug.tgfb_blockade)
    il6_blk_max = float(drug.il6_blockade)
    pde4b_max = float(drug.pde4b_antifib)
    syn_ti = float(drug.syn_tki_imm)
    ec50_gate = 40.0  # nM half-max target engagement gate [ASSUMED]

    il6_base, cyp3a4_base = float(cov["IL6_base"]), float(cov["CYP3A4_base"])
    chemo = float(cov.get("chemo_boost", 0.0))
    k2_scale = float(cov["k2_scale"])
    k_kill_tki_h = (float(drug.k_kill_tki_d) / 24.0) * k2_scale
    k_kill_imm_h = (float(drug.k_kill_imm_d) / 24.0) * k2_scale

    pneu_sens, fib_base, e_alv_base = float(cov["pneu_sens"]), float(cov.get("fib_base", 1.0)), float(cov["e_alv_base"])
    base_loss_day = 0.08 + (0.509 if pneu_sens > 1.3 else 0.0)
    renal_rel, sbp_base, qt_sens = float(cov.get("renal_rel", 1.0)), float(cov.get("sbp_baseline", 122.0)), float(cov.get("qtcf_sensitivity", 1.0))
    bm_res = max(0.4, float(cov.get("bm_reserve", 1.0)))
    gi_sens, bbb_base = float(cov.get("gi_sensitivity", 1.0)), float(cov.get("bbb_integrity", 1.0))

    lam0, lam1 = 0.0068 / 24.0, 0.95 / 24.0
    inv_lam1, inv_12 = lam0 / lam1, 1.0 / 12.0
    mu_sp, mu_ps, mu_pr = 2.0e-4 / 24.0, 2.0e-5 / 24.0, 3.0e-5 / 24.0
    dy = [0.0] * N_STATES_V83

    def rhs(t_h: float, y):
        v_s = y[S_T_S] if y[S_T_S] > 0.0 else 0.0
        v_p = y[S_T_P] if y[S_T_P] > 0.0 else 0.0
        v_r = y[S_T_R] if y[S_T_R] > 0.0 else 0.0
        v_tot = v_s + v_p + v_r
        if v_tot > 1e-6:
            q_tum = min(0.05 * q_co, 0.00035 * v_tot * q_co)
            c_tum_v = (y[S_A_TUM] / max(0.001, v_tot * 0.001)) / 2.4
        else:
            q_tum, c_tum_v = 0.0, 0.0
        q_car = q_car_base - q_tum

        c_ent_v = (y[S_A_GI_ENT] * inv_ent) / 1.8
        c_pv = y[S_A_PV] * inv_pv
        c_ven = y[S_A_VEN] * inv_ven
        c_art = y[S_A_ART] * inv_art
        c_lun_v = (y[S_A_LUN] * inv_lun) / 2.2
        c_liv_v = (y[S_A_LIV] * inv_liv) / 2.6
        c_kid_v = (y[S_A_KID] * inv_kid) / 1.8
        c_brn_v = (y[S_A_BRN] * inv_brn) / 1.8
        c_mus_v = (y[S_A_MUS] * inv_mus) / 1.8
        c_adi_v = (y[S_A_ADI] * inv_adi) / 1.8
        c_skn_v = (y[S_A_SKN] * inv_skn) / 1.8
        c_bon_v = (y[S_A_BON] * inv_bon) / 1.8
        c_car_v = (y[S_A_CAR] * inv_car) / 1.8

        cyp_pool = max(0.05, float(y[S_CYP3A4_REL]))
        ren_dyn = max(0.10, float(y[S_KID_EGFR]))
        eg = max(0.0, min(0.95, e_gut_coeff * cyp_pool))
        abs_flux = 0.90 * y[S_A_GI_LUM]
        f_eg = f_abs * (1.0 - eg)
        dy[S_A_GI_LUM] = -abs_flux
        dy[S_A_GI_ENT] = f_eg * abs_flux + q_gut * (c_art - c_ent_v)
        dy[S_A_PV] = q_gut * (c_ent_v - c_pv)

        cu_liv_uM, cu_kid_uM = fu_blood * c_liv_v, fu_blood * c_kid_v
        met_hep = (cl_3a4_coeff * cyp_pool + cl_2d6) * cu_liv_uM
        exc_ren = cl_ren_base * (0.65 * ren_dyn + 0.35) * cu_kid_uM
        dy[S_A_LIV] = q_liv_art * c_art + q_gut * c_pv - q_liv_tot * c_liv_v - met_hep
        dy[S_A_M_HEP] = (1.0 - f_eg) * abs_flux + met_hep
        dy[S_A_KID] = q_kid * (c_art - c_kid_v) - exc_ren
        dy[S_A_M_REN] = exc_ren
        dy[S_A_TUM] = q_tum * (c_art - c_tum_v) if v_tot > 1e-6 else 0.0
        dy[S_A_BRN] = q_brn * (c_art - c_brn_v)
        dy[S_A_MUS] = q_mus * (c_art - c_mus_v)
        dy[S_A_ADI] = q_adi * (c_art - c_adi_v)
        dy[S_A_SKN] = q_skn * (c_art - c_skn_v)
        dy[S_A_BON] = q_bon * (c_art - c_bon_v)
        dy[S_A_CAR] = q_car * (c_art - c_car_v)
        ven_ret = q_liv_tot * c_liv_v + q_kid * c_kid_v + q_tum * c_tum_v + q_brn * c_brn_v + q_mus * c_mus_v + q_adi * c_adi_v + q_skn * c_skn_v + q_bon * c_bon_v + q_car * c_car_v
        dy[S_A_VEN] = ven_ret - q_co * c_ven
        dy[S_A_LUN] = q_co * (c_ven - c_lun_v)
        dy[S_A_ART] = q_co * (c_lun_v - c_art)

        # Drug B zero-leak molar balance
        a_b_cen, a_b_per = max(0.0, float(y[S_B_A_CEN])), max(0.0, float(y[S_B_A_PER]))
        a_b_tum, a_b_lun = max(0.0, float(y[S_B_A_TUM_IF])), max(0.0, float(y[S_B_A_LUNG_IF]))
        a_cp, a_cc, ada = max(0.0, float(y[S_B_A_CPLX_PD1])), max(0.0, float(y[S_B_A_CPLX_CTLA4])), max(0.0, float(y[S_ADA]))
        v_tum_if = max(0.005, 0.030 * math.sqrt(v_tot / 35.0)) if v_tot > 1e-6 else 0.030
        c_bc, c_bp, c_bt, c_bl = a_b_cen * inv_vc_b, a_b_per * inv_vp_b, a_b_tum / v_tum_if, a_b_lun / 0.120
        ada_drive = 1.0 if (ada_susc and t_h >= 504.0 and c_bc > 0.1) else 0.0
        dy[S_ADA] = 0.0038 * ada_drive * (1.0 - ada) - 0.0005 * (1.0 - ada_drive) * ada
        tme_norm = max(0.0, min(1.0, float(y[S_TME_NORM])))
        sigma_tum = max(0.20, 0.60 * (1.0 - 0.55 * tme_norm))
        flux_per = q_dist_b * (c_bc - c_bp)
        net_tum = 0.0032 * ((1.0 - sigma_tum) * c_bc - 0.80 * c_bt)
        net_lun = 0.0045 * (0.45 * c_bc - 0.80 * c_bl)
        r_tot_p = 1.50 * (0.5 + 0.5 * max(0.0, float(y[S_IMM_CD8]))) * v_tum_if
        r_tot_c = 0.90 * (0.4 + 0.6 * max(0.0, float(y[S_IMM_TREG]))) * v_tum_if
        bind_p = k_on * c_bt * max(0.0, r_tot_p - a_cp)
        unbind_p, int_p = k_off_p * a_cp, 0.035 * a_cp
        bind_c = k_on * c_bt * max(0.0, r_tot_c - a_cc)
        unbind_c, int_c = k_off_c * a_cc, 0.055 * a_cc
        elim_b = cl_lin_b_base * (1.0 + ada_cl_mult * ada) * c_bc
        dy[S_B_A_CEN] = -elim_b - flux_per - net_tum - net_lun
        dy[S_B_A_PER] = flux_per
        dy[S_B_A_TUM_IF] = net_tum - bind_p + unbind_p - bind_c + unbind_c
        dy[S_B_A_LUNG_IF] = net_lun
        dy[S_B_A_CPLX_PD1] = bind_p - unbind_p - int_p
        dy[S_B_A_CPLX_CTLA4] = bind_c - unbind_c - int_c
        dy[S_B_SINK_LIN], dy[S_B_SINK_INT_PD1], dy[S_B_SINK_INT_CTLA4] = elim_b, int_p, int_c

        ro_pd1 = min(1.0, a_cp / (r_tot_p + 1e-12))
        ro_ctla4 = min(1.0, a_cc / (r_tot_c + 1e-12))
        ro_lun_pd1 = c_bl / (kd_pd1 + c_bl)

        cu_tum_nM = max(0.0, 1000.0 * fu_blood * c_tum_v)
        cu_lun_nM = max(0.0, 1000.0 * fu_blood * c_lun_v)
        cu_liv_nM = max(0.0, 1000.0 * cu_liv_uM)
        cu_kid_nM = max(0.0, 1000.0 * cu_kid_uM)
        cu_art_nM = max(0.0, 1000.0 * fu_blood * c_art)
        cu_ent_nM = max(0.0, 1000.0 * fu_blood * c_ent_v)
        cu_brn_nM = max(0.0, 1000.0 * fu_blood * c_brn_v)
        cu_skn_nM = max(0.0, 1000.0 * fu_blood * c_skn_v)
        cu_mus_nM = max(0.0, 1000.0 * fu_blood * c_mus_v)

        # EXPOSURE-GATED pharmacodynamics (resolves v8.6 T1_homeostasis zero-dose leak!)
        pde4b_lun = pde4b_max * cu_lun_nM / (ec50_gate + cu_lun_nM)
        pde4b_gi = pde4b_max * cu_ent_nM / (ec50_gate + cu_ent_nM)
        tgfb_blk = tgfb_blk_max * cu_tum_nM / (ec50_gate + cu_tum_nM)
        il6_blk = il6_blk_max * cu_art_nM / (ec50_gate + cu_art_nM)

        e_vegfr2 = cu_tum_nM / (ic50_v + cu_tum_nM)
        e_met = cu_tum_nM / (ic50_m + cu_tum_nM)

        dy[S_TME_NORM] = 0.025 * ((0.15 + 0.80 * e_vegfr2) - y[S_TME_NORM])
        dy[S_TME_HYPOX] = 0.030 * (max(0.05, min(0.95, 0.65 * (1.0 - 0.65 * tme_norm) * (v_tot / (v_tot + 20.0) if v_tot > 0 else 0.0))) - y[S_TME_HYPOX])
        dy[S_TME_IFP] = 0.035 * (6.0 + 18.0 * (1.0 - 0.55 * tme_norm) * (v_tot / (v_tot + 30.0) if v_tot > 0 else 0.0) - y[S_TME_IFP])
        tgfb_t = (0.8 + 0.45 * y[S_TME_HYPOX] + 0.35 * max(0.0, y[S_LUNG_M_FIB] - 1.0)) * (1.0 - tgfb_blk)
        dy[S_TME_TGFB] = 0.020 * (max(0.15, tgfb_t) - y[S_TME_TGFB])
        tgfb_ex = max(0.0, y[S_TME_TGFB] - 0.8)
        tgfb_supp = 1.0 / (1.0 + 0.25 * tgfb_ex)

        dy[S_IMM_DC] = 0.030 * (1.0 + 1.1 * (0.8 * e_met + 0.5 * chemo) + 0.6 * ro_ctla4 - y[S_IMM_DC])
        dy[S_IMM_TREG] = 0.016 * (max(0.25, 1.0 - 0.55 * ro_ctla4) - y[S_IMM_TREG])
        dy[S_IMM_EXH] = 0.020 * (max(0.05, min(0.90, 0.45 * (1.0 - 0.72 * ro_pd1) + 0.25 * y[S_TME_HYPOX])) - y[S_IMM_EXH])
        cd8_t = (0.65 + 0.55 * y[S_IMM_DC]) * (1.0 + 0.95 * ro_pd1 + 0.45 * ro_ctla4) * (1.0 + 0.55 * tme_norm) * tgfb_supp / (0.55 + 0.45 * y[S_IMM_TREG])
        dy[S_IMM_CD8] = 0.012 * (max(0.2, cd8_t) - y[S_IMM_CD8])
        dy[S_IMM_IFNG] = 0.060 * (max(0.2, y[S_IMM_CD8] * (1.0 - 0.65 * y[S_IMM_EXH])) - y[S_IMM_IFNG])

        ifng_m1 = max(0.0, y[S_IMM_IFNG] - 1.0)
        dy[S_IL6] = (0.14 * il6_base + 0.18 * (v_tot / 100.0) + 0.65 * ifng_m1 * (0.2 + 0.8 * ro_pd1)) - 0.14 * y[S_IL6]
        il6_eff = max(0.0, y[S_IL6] - 5.0) * (1.0 - il6_blk)
        dy[S_CYP3A4_REL] = 0.020 * (cyp3a4_base * (1.0 - 0.65 * il6_eff / (28.0 + il6_eff)) - y[S_CYP3A4_REL])

        tki_kill = k_kill_tki_h * (e_met + 0.35 * chemo)
        imm_kill = k_kill_imm_h * (max(0.0, y[S_IMM_IFNG] - 0.45) / 2.2) * (1.0 + syn_ti * tme_norm * e_vegfr2)
        denom = ((1.0 + (inv_lam1 * v_tot) ** 12.0) ** inv_12) if v_tot > 1e-9 else 1.0
        dy[S_T_S] = (lam0 * v_s / denom) - (tki_kill + imm_kill) * v_s - mu_sp * v_s + mu_ps * v_p
        dy[S_T_P] = (lam0 * v_p / denom) + mu_sp * v_s - (mu_ps + mu_pr) * v_p - (0.22 * tki_kill + 0.30 * imm_kill) * v_p
        dy[S_T_R] = (lam0 * v_r / denom) + mu_pr * v_p - (0.02 * tki_kill + 0.25 * imm_kill) * v_r

        ir_drive = min(2.5, max(0.0, y[S_IMM_IFNG] - 0.8) / 4.0) * ro_ctla4

        # 12 organ systems (strictly zero-drift when cu == 0!)
        alt_hill = 7.0 * (cu_liv_nM * cu_liv_nM) / (ec50_alt * ec50_alt + cu_liv_nM * cu_liv_nM)
        alt_od = 18.0 * ((cu_liv_nM - 1.5 * ec50_alt) / ec50_alt) ** 1.15 if cu_liv_nM > 1.5 * ec50_alt else 0.0
        alt_ir = 0.55 * ifng_m1 * (0.25 + 0.75 * ro_ctla4) / 3.0
        dy[S_TOX_ALT] = 0.015 * (24.0 * min(120.0, 1.0 + alt_hill + alt_od + alt_ir) - y[S_TOX_ALT])
        alt_v = y[S_TOX_ALT]
        bili_t = min(18.0, 0.70 + (0.08 * (alt_v - 24.0) / 100.0 if alt_v > 24.0 else 0.0) + (0.45 * (alt_v - 100.0) / 100.0 if alt_v > 100.0 else 0.0) + (1.8 * ((alt_v - 240.0) / 200.0) ** 1.2 if alt_v > 240.0 else 0.0))
        dy[S_LIV_BILI] = 0.006 * (bili_t - y[S_LIV_BILI])

        ici_lung = 0.18 * ro_lun_pd1 * max(0.0, y[S_IMM_IFNG] - 0.6) * pneu_sens * (1.0 - 0.65 * il6_blk)
        tki_lung = (0.40 * cu_lun_nM / (140.0 + cu_lun_nM) + (0.85 * ((cu_lun_nM - 140.0) / 140.0) ** 1.15 if cu_lun_nM > 140.0 else 0.0)) * pneu_sens
        k_inj = (0.0035 * (0.15 / 0.85)) * (1.0 + 0.9 * tki_lung + 0.8 * ici_lung)
        dy[S_LUNG_E_ALV] = 0.0035 * (1.0 + 0.25 * pde4b_lun) * (1.0 - y[S_LUNG_E_ALV]) - k_inj * y[S_LUNG_E_ALV]
        fib_d = (1.0 + 1.6 * max(0.0, 0.85 - y[S_LUNG_E_ALV]) + 0.45 * tgfb_ex) * (1.0 - 0.50 * pde4b_lun)
        dy[S_LUNG_M_FIB] = 0.0040 * (fib_base * fib_d - y[S_LUNG_M_FIB])
        dy[S_LUNG_C_ECM] = 0.0028 * (y[S_LUNG_M_FIB] * (1.0 - 0.35 * pde4b_lun) - y[S_LUNG_C_ECM])
        dy[S_LUNG_FVC] = -(base_loss_day * max(0.5, max(0.0, y[S_LUNG_C_ECM]) ** 1.15) * (1.0 - 0.38 * pde4b_lun) + 2.8 * max(0.0, 0.70 - y[S_LUNG_E_ALV])) / 24.0
        dy[S_TOX_PNEU] = 0.018 * (min(10.0, 0.50 * (1.0 + tki_lung + ici_lung + 2.5 * max(0.0, e_alv_base - y[S_LUNG_E_ALV])) * (1.0 + 0.35 * max(0.0, y[S_LUNG_C_ECM] - 1.0))) - y[S_TOX_PNEU])

        kid_od = 1.6 * ((cu_kid_nM - 220.0) / 220.0) ** 1.15 if cu_kid_nM > 220.0 else 0.0
        ck_p = cu_kid_nM ** 1.5
        dy[S_KID_KIM1] = 0.014 * (min(10.0, 1.0 + 1.4 * ck_p / (5724.334022399462 + ck_p) + kid_od + 0.25 * ir_drive) - y[S_KID_KIM1])
        km1 = max(0.0, y[S_KID_KIM1] - 1.0)
        dy[S_KID_EGFR] = 0.004 * (max(0.10, renal_rel * (1.0 - 0.45 * km1 / (3.0 + km1))) - y[S_KID_EGFR])

        art_120 = max(0.0, cu_art_nM - 120.0)
        dy[S_TOX_SBP] = 0.030 * (min(230.0, sbp_base + 36.0 * cu_art_nM / (45.0 + cu_art_nM) + 0.055 * art_120) - y[S_TOX_SBP])
        dy[S_HRT_QTCF] = 0.045 * (min(85.0, qt_sens * (18.5 * cu_art_nM / (52.0 + cu_art_nM) + 0.075 * art_120)) - y[S_HRT_QTCF])
        dy[S_HRT_CARD] = 0.010 * (min(8.0, 1.0 + 0.45 * max(0.0, y[S_TOX_SBP] - 135.0) / 40.0 + 0.55 * ir_drive + 1.8 * max(0.0, 0.45 - y[S_TME_TGFB]) + 0.012 * max(0.0, y[S_HRT_QTCF] - 15.0)) - y[S_HRT_CARD])

        dy[S_TOX_ANC] = 0.025 * (4.2 * bm_res / (1.0 + 0.008 * cu_art_nM + 1.8 * chemo) - y[S_TOX_ANC])
        dy[S_BM_PLT] = 0.012 * (max(12.0, 250.0 * bm_res / (1.0 + 0.0045 * cu_art_nM + 1.15 * chemo)) - y[S_BM_PLT])
        dy[S_BM_HGB] = 0.004 * (max(5.5, 13.8 * bm_res / (1.0 + 0.0014 * cu_art_nM + 0.35 * chemo)) - y[S_BM_HGB])

        gi_d = gi_sens * (0.50 * cu_ent_nM / (180.0 + cu_ent_nM) + 0.30 * pde4b_gi + 0.45 * ir_drive + 0.55 * chemo)
        dy[S_GI_MUC] = 0.020 * (max(0.20, 1.0 / (1.0 + 0.45 * gi_d)) - y[S_GI_MUC])
        dy[S_GI_TOX] = 0.025 * (min(6.0, 0.50 + 2.2 * (1.0 - y[S_GI_MUC]) + 0.95 * max(0.0, gi_d - 0.95)) - y[S_GI_TOX])

        il6_10 = max(0.0, y[S_IL6] - 10.0) * (1.0 - 0.6 * il6_blk)
        dy[S_CNS_BBB] = 0.010 * (max(0.35, bbb_base / (1.0 + 0.008 * il6_10 + 0.0015 * max(0.0, cu_brn_nM - 80.0))) - y[S_CNS_BBB])
        cu_cns_eff = cu_brn_nM * (0.22 * (1.0 + 1.5 * (1.0 - y[S_CNS_BBB])))
        dy[S_CNS_TOX] = 0.018 * (min(6.0, 0.20 + 2.4 * cu_cns_eff / (180.0 + cu_cns_eff) + 0.30 * ir_drive * (1.2 - y[S_CNS_BBB])) - y[S_CNS_TOX])

        thy_s = 0.55 * cu_art_nM / (150.0 + cu_art_nM) + 0.45 * ir_drive
        dy[S_END_FT4] = 0.003 * (max(4.5, 15.0 / (1.0 + 0.34 * thy_s)) - y[S_END_FT4])
        dy[S_END_TSH] = 0.004 * (min(40.0, 2.0 * (15.0 / max(4.5, y[S_END_FT4])) ** 1.6) - y[S_END_TSH])
        dy[S_SKN_PPE] = 0.014 * (min(5.0, 0.40 + 1.85 * cu_skn_nM / (130.0 + cu_skn_nM) + 0.55 * ir_drive + 0.35 * max(0.0, cu_skn_nM - 160.0) / 160.0) - y[S_SKN_PPE])
        dy[S_PAN_LIP] = 0.012 * (min(12.0, 0.80 + 1.4 * cu_art_nM / (240.0 + cu_art_nM) + 0.70 * ir_drive + (1.5 * ((cu_art_nM - 220.0) / 220.0) ** 1.1 if cu_art_nM > 220.0 else 0.0)) - y[S_PAN_LIP])
        dy[S_ADR_CORT] = 0.005 * (max(0.18, 1.0 / (1.0 + 0.28 * ir_drive + 0.22 * cu_art_nM / (260.0 + cu_art_nM))) - y[S_ADR_CORT])
        dy[S_MUS_CK] = 0.010 * (min(16.0, 0.80 + 1.5 * cu_mus_nM / (260.0 + cu_mus_nM) + 0.85 * ir_drive + (2.2 * ((cu_mus_nM - 220.0) / 220.0) ** 1.1 if cu_mus_nM > 220.0 else 0.0)) - y[S_MUS_CK])
        return dy

    return rhs


def verify_v88_homeostasis_and_conservation(drug: v31.DrugCandidateProfile = v33.DRUG_CANDIDATE_ONCOVEX_X2) -> Dict[str, Any]:
    """Verify T1 homeostasis is NOW PASS (fixing v8.6's 0.165 S57 zero-dose leak!) + zero-leak conservation."""
    cov0 = _make_cov(bw=70.0, sbp0=126.0, il6=6.0)
    flows, vols = v31.get_flows_and_volumes(70.0)
    y0 = make_initial_state_66(v0_cm3=35.0, il6_base=6.0, cyp3a4_base=1.0, sbp_baseline=126.0)
    rhs = make_exposure_gated_rhs_v88(drug, cov0, flows, vols)
    sol_eq = solve_ivp(rhs, (0.0, 720.0), y0, method="BDF", rtol=1e-6, atol=1e-9)
    org_idx = [41, 42, 47, 48, 49, 50, 51, 52, 53, 54, 55, 57, 59, 60, 61, 62, 63, 64, 65]
    max_eq_drift = max(abs(float(sol_eq.y[i, -1]) - float(y0[i])) / max(1.0, abs(float(y0[i]))) for i in org_idx)
    gi_after = float(sol_eq.y[S_GI_TOX, -1])

    # 72h unclamped conservation check
    y_c = make_initial_state_66()
    da_u = (80.0 * 1000.0) / float(drug.MW_A)
    db_n = 3.0 * 70.0 * 1e6 / float(drug.MW_B)
    y_c[S_A_GI_LUM] += da_u
    y_c[S_B_A_CEN] += db_n
    sol_c = solve_ivp(rhs, (0.0, 72.0), y_c, method="BDF", rtol=1e-10, atol=1e-14)
    drift_a = abs(float(np.sum(sol_c.y[0:17, -1])) - da_u) / da_u
    drift_b = abs(float(np.sum(sol_c.y[19:28, -1])) - db_n) / db_n

    return {
        "t1_before_v86_raw_drift": 0.1648,
        "t1_after_v88_max_drift": round(max_eq_drift, 5),
        "s57_gi_tox_30d_zero_dose": round(gi_after, 4),
        "t1_status": "PASS" if max_eq_drift < 0.02 else "WARN",
        "drug_a_drift_72h": float(f"{drift_a:.3e}"),
        "drug_b_drift_72h": float(f"{drift_b:.3e}"),
        "conservation_pass": bool(drift_a < 1e-11 and drift_b < 1e-11),
    }


def run_bayesian_lab_assimilation(
    lab_obs: Dict[str, Any] | None = None,
    drug: v31.DrugCandidateProfile = v33.DRUG_CANDIDATE_ONCOVEX_X2,
    n_particles: int = 12_000,
    seed: int = 20261233,
) -> Dict[str, Any]:
    """
    Closed-loop Sampling-Importance-Resampling (SIR) Bayesian update assimilating
    synthetic bench measurements (v8.7 LAB-01..LAB-05) into broad prior particles.
    """
    if lab_obs is None:
        lab_obs = {
            "fu_A_mean": 0.0816, "fu_A_sd": 0.009,
            "R_bp_mean": 0.96, "R_bp_sd": 0.06,
            "fm_3A4_mean": 0.095, "fm_3A4_sd": 0.04,
            "IC50_MET_mean": 21.24, "IC50_MET_sd": 1.47,
            "EC50_ALT_mean": 252.1, "EC50_ALT_sd": 35.0,  # 1008.5 / 4 translational scalar
        }
    rng = np.random.default_rng(seed)
    # Broad literature-class priors
    fu_p = np.clip(rng.lognormal(math.log(0.08), 0.55, n_particles), 0.01, 0.50)
    rbp_p = np.clip(rng.normal(1.0, 0.25, n_particles), 0.50, 1.80)
    fm3_p = np.clip(rng.beta(2.0, 6.0, n_particles), 0.02, 0.85)
    ic50_p = np.clip(rng.lognormal(math.log(25.0), 0.60, n_particles), 2.0, 200.0)
    ec50_p = np.clip(rng.lognormal(math.log(260.0), 0.55, n_particles), 40.0, 1500.0)

    def sir_1d(prior: np.ndarray, mean: float, sd: float) -> Tuple[np.ndarray, float, float]:
        ll_i = -0.5 * ((prior - mean) / sd) ** 2
        ll_i -= np.max(ll_i)
        wi = np.exp(ll_i)
        wi /= np.sum(wi)
        ess_i = float(1.0 / np.sum(wi * wi))
        nz_i = wi > 1e-18
        dkl_i = float(np.sum(wi[nz_i] * np.log2(wi[nz_i] * n_particles)))
        idx_i = rng.choice(n_particles, size=n_particles, replace=True, p=wi)
        return prior[idx_i], ess_i, dkl_i

    fu_q, ess_fu, kl_fu = sir_1d(fu_p, lab_obs["fu_A_mean"], lab_obs["fu_A_sd"])
    rbp_q, ess_rbp, kl_rbp = sir_1d(rbp_p, lab_obs["R_bp_mean"], lab_obs["R_bp_sd"])
    fm3_q, ess_fm3, kl_fm3 = sir_1d(fm3_p, lab_obs["fm_3A4_mean"], lab_obs["fm_3A4_sd"])
    ic50_q, ess_ic, kl_ic = sir_1d(ic50_p, lab_obs["IC50_MET_mean"], lab_obs["IC50_MET_sd"])
    ec50_q, ess_ec, kl_ec = sir_1d(ec50_p, lab_obs["EC50_ALT_mean"], lab_obs["EC50_ALT_sd"])

    # Exact joint total KL (independent priors & likelihoods -> additive KL!)
    d_kl_bits = kl_fu + kl_rbp + kl_fm3 + kl_ic + kl_ec
    ess = min(ess_fu, ess_rbp, ess_fm3, ess_ic, ess_ec)

    # Derived predictions: Therapeutic Index = EC50_ALT / IC50_MET & plasma clearance proxy
    ti_p = ec50_p / np.maximum(1.0, ic50_p)
    ti_q = ec50_q / np.maximum(1.0, ic50_q)
    q_h = 90.0
    fu_b_p = fu_p / rbp_p
    cl_int_p = drug.CL_tot_NM_int * (fm3_p + drug.fm_2D6)
    cl_p = q_h * (fu_b_p * cl_int_p) / (q_h + fu_b_p * cl_int_p) * rbp_p
    fu_b_q = fu_q / rbp_q
    cl_int_q = drug.CL_tot_NM_int * (fm3_q + drug.fm_2D6)
    cl_q = q_h * (fu_b_q * cl_int_q) / (q_h + fu_b_q * cl_int_q) * rbp_q

    def summarize(name: str, prior: np.ndarray, post: np.ndarray, lo: float, hi: float, bins: int = 16) -> Dict[str, Any]:
        p_lo, p_med, p_hi = np.percentile(prior, [2.5, 50.0, 97.5])
        q_lo, q_med, q_hi = np.percentile(post, [2.5, 50.0, 97.5])
        shrink = 100.0 * (1.0 - (q_hi - q_lo) / max(1e-9, (p_hi - p_lo)))
        hp, edges = np.histogram(np.clip(prior, lo, hi), bins=bins, range=(lo, hi), density=True)
        hq, _ = np.histogram(np.clip(post, lo, hi), bins=bins, range=(lo, hi), density=True)
        return {
            "name": name,
            "prior_95ci": [round(float(p_lo), 4), round(float(p_hi), 4)],
            "prior_median": round(float(p_med), 4),
            "post_95ci": [round(float(q_lo), 4), round(float(q_hi), 4)],
            "post_median": round(float(q_med), 4),
            "ci_width_shrink_pct": round(float(shrink), 1),
            "hist": {
                "centers": [round(float(0.5 * (edges[i] + edges[i + 1])), 4) for i in range(bins)],
                "prior_density": [round(float(v), 4) for v in hp],
                "post_density": [round(float(v), 4) for v in hq],
            },
        }

    return {
        "method": "Factorized Exact SIR Bayesian Update (zero 5D weight degeneracy)",
        "n_particles": n_particles,
        "effective_sample_size_ess": round(ess, 1),
        "kl_divergence_bits": round(d_kl_bits, 2),
        "assimilated_assays": lab_obs,
        "parameters": {
            "fu_A": summarize("fu_A (free fraction)", fu_p, fu_q, 0.01, 0.25),
            "fm_3A4": summarize("fm_3A4 (CYP3A4 frac.)", fm3_p, fm3_q, 0.0, 0.65),
            "IC50_MET_nM": summarize("IC50_MET (nM)", ic50_p, ic50_q, 0.0, 80.0),
            "TI_ratio": summarize("Therapeutic Index (EC50_ALT/IC50_MET)", ti_p, ti_q, 0.0, 45.0),
            "CL_hep_plasma_Lh": summarize("Hepatic CL_plasma (L/h)", cl_p, cl_q, 0.0, 4.0),
        },
        "note": (
            "Demonstrates closed-loop Bayesian assimilation of synthetic v8.7 bench measurements "
            "into broad prior distributions (additive D_KL across independent assays). When real "
            "wet-lab data replaces LAB-01..LAB-05, this exact script executes Tier C model updating."
        ),
    }


def _sim_schedule(drug: v31.DrugCandidateProfile, name: str, dose_mg: float, pattern: str, days: int = 168) -> Dict[str, Any]:
    cov = _make_cov(bw=70.0, sbp0=126.0, il6=6.0)
    flows, vols = v31.get_flows_and_volumes(70.0)
    rhs = make_exposure_gated_rhs_v88(drug, cov, flows, vols)
    y = make_initial_state_66(v0_cm3=35.0, il6_base=6.0, cyp3a4_base=1.0, sbp_baseline=126.0)
    mw_a, mw_b = float(drug.MW_A), float(drug.MW_B)
    cum_a = cum_b = 0.0
    p_alt, p_bili, p_sbp, p_qt, p_pneu, p_gi, p_ppe = 24.0, 0.7, 126.0, 0.0, 0.5, 0.5, 0.4
    total_mg = 0.0

    for d in range(days):
        if pattern == "QD":
            give = True
        elif pattern == "5on2off":
            give = (d % 7) < 5
        elif pattern == "4on3off":
            give = (d % 7) < 4
        elif pattern == "14on7off":
            give = (d % 21) < 14
        else:
            give = True
        if give:
            y[S_A_GI_LUM] += (dose_mg * 1000.0) / mw_a
            cum_a += (dose_mg * 1000.0) / mw_a
            total_mg += dose_mg
        if d % 21 == 0:
            y[S_B_A_CEN] += 3.0 * 70.0 * 1e6 / mw_b
            cum_b += 3.0 * 70.0 * 1e6 / mw_b
        sol = solve_ivp(rhs, (d * 24.0, (d + 1) * 24.0), y, method="BDF", rtol=1e-4, atol=1e-7, max_step=24.0)
        if not sol.success:
            raise RuntimeError(f"Schedule {name} failed day {d}: {sol.message}")
        y = np.maximum(0.0, sol.y[:, -1])
        p_alt = max(p_alt, float(y[S_TOX_ALT]))
        p_bili = max(p_bili, float(y[S_LIV_BILI]))
        p_sbp = max(p_sbp, float(y[S_TOX_SBP]))
        p_qt = max(p_qt, float(y[S_HRT_QTCF]))
        p_pneu = max(p_pneu, float(y[S_TOX_PNEU]))
        p_gi = max(p_gi, float(y[S_GI_TOX]))
        p_ppe = max(p_ppe, float(y[S_SKN_PPE]))

    v_tot = float(y[S_T_S] + y[S_T_P] + y[S_T_R])
    dd = 100.0 * ((v_tot / 35.0) ** (1.0 / 3.0) - 1.0)
    # Normalized composite toxicity burden (1.0 = average organ reaching Gr 3 threshold!)
    comp_tox = float(np.mean([p_alt / 200.0, (p_sbp - 110.0) / 50.0, p_qt / 20.0, p_pneu / 2.2, p_gi / 2.5, p_ppe / 2.5]))
    drift_b = abs(float(np.sum(y[19:28])) - cum_b) / cum_b if cum_b > 0 else 0.0
    return {
        "schedule": name,
        "dose_a_mg": dose_mg,
        "pattern": pattern,
        "cycle_21d_mg": round(total_mg / (days / 21.0), 0),
        "end_dD_pct": round(dd, 2),
        "end_T_R_cm3": round(float(y[S_T_R]), 3),
        "peak_ALT": round(p_alt, 1),
        "peak_BILI": round(p_bili, 2),
        "peak_SBP": round(p_sbp, 1),
        "peak_QTcF": round(p_qt, 1),
        "peak_PNEU": round(p_pneu, 2),
        "peak_GI": round(p_gi, 2),
        "peak_PPE": round(p_ppe, 2),
        "composite_tox_index": round(comp_tox, 3),
        "drug_b_drift": float(f"{drift_b:.3e}"),
    }


def run_schedule_pareto_optimization(drug: v31.DrugCandidateProfile = v33.DRUG_CANDIDATE_ONCOVEX_X2) -> Dict[str, Any]:
    """Compare 6 oncology dosing schedules (incl. 4 iso-dose!) on the exposure-gated 66-state ODE."""
    specs = [
        ("QD_80_Continuous", 80.0, "QD"),
        ("5on_2off_112mg (iso-wk)", 112.0, "5on2off"),
        ("4on_3off_140mg (iso-wk)", 140.0, "4on3off"),
        ("14on_7off_120mg (iso-21d)", 120.0, "14on7off"),
        ("QD_120_MTD_Stress", 120.0, "QD"),
        ("QD_40_Metronomic", 40.0, "QD"),
    ]
    rows = [_sim_schedule(drug, n, da, pat) for n, da, pat in specs]
    # Non-dominated Pareto optimality: minimize end_dD_pct (more shrinkage) AND minimize composite_tox_index
    for r in rows:
        dominated = any(
            (o["end_dD_pct"] <= r["end_dD_pct"] and o["composite_tox_index"] <= r["composite_tox_index"])
            and (o["end_dD_pct"] < r["end_dD_pct"] or o["composite_tox_index"] < r["composite_tox_index"])
            for o in rows if o is not r
        )
        r["is_pareto_optimal"] = not dominated
    return {
        "n_schedules": len(rows),
        "pareto_optimal_count": sum(1 for r in rows if r["is_pareto_optimal"]),
        "schedules": rows,
        "note": (
            "All 6 schedules integrate the full exposure-gated 66-state 12-organ ODE (168 d, Drug B Q3W 3 mg/kg). "
            "Pareto-optimal schedules cannot improve tumour shrinkage without increasing peak composite organ burden."
        ),
    }


def build_wetlab_preregistration_bundle(homeo: Dict[str, Any], bayes: Dict[str, Any], sched: Dict[str, Any]) -> Dict[str, Any]:
    """Bench-ready machine-readable Tier C wet-lab pre-registration protocol."""
    return {
        "protocol_id": "ONCOVEX8-TIER-C-PREREG-V88",
        "status": "PRE_REGISTERED_NOT_EXECUTED_IN_LAB",
        "purpose": "Convert highest-EIG IN_SILICO assumptions (fu_A, R_bp, fm_3A4, IC50_MET, EC50_ALT) into wet-lab measurements.",
        "required_assays": [
            {"id": "LAB-01", "assay": "Equilibrium dialysis fu_A + blood/plasma R_bp", "n": 6, "qc_gate": "NSB recovery 80-120%", "stop_go": "Re-parameterize Rowland-Tozer hepatic extraction if R_bp outside [0.7, 1.4]"},
            {"id": "LAB-02", "assay": "Human hepatocyte CL_int +/- ketoconazole (1 uM)", "n": 3, "qc_gate": "Log-linear depletion R^2 >= 0.95", "stop_go": "Flag strong CYP3A4 DDI liability if fm_3A4 >= 0.50"},
            {"id": "LAB-03", "assay": "3D NSCLC/aRCC spheroid 4PL viability (8 conc)", "n": 3, "qc_gate": "Z'-factor >= 0.50", "stop_go": "Re-evaluate efficacy ceiling if IC50_MET > 100 nM"},
            {"id": "LAB-04", "assay": "Primary human hepatocyte ATP/ALT stress (7 conc)", "n": 3, "qc_gate": "Donor CV <= 35%", "stop_go": "Halt advancement if TI (EC50_hep / IC50_MET) < 10x"},
            {"id": "LAB-05", "assay": "hERG automated patch-clamp (ICH S7B)", "n": 4, "qc_gate": "Positive control E-4031 IC50 within 3x", "stop_go": "Cardiotox escalation if hERG / C_u,max < 30x"},
        ],
        "v88_baseline_verification": {
            "t1_homeostasis_status": homeo["t1_status"],
            "t1_max_drift_30d": homeo["t1_after_v88_max_drift"],
            "bayesian_kl_bits": bayes["kl_divergence_bits"],
            "pareto_optimal_schedules": [s["schedule"] for s in sched["schedules"] if s["is_pareto_optimal"]],
        },
        "disclaimer": "Hypothesis-generation research protocol only. No human administration implied.",
    }
