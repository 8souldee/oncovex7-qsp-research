"""
ONCOVEX-8 v8.5 Virtual Human Safety Sandbox & High-Throughput Engine
===================================================================
Transforms ONCOVEX-8 into a realistic, closed-loop *in-silico* Phase I/II
safety sandbox built directly on top of the zero-leak 66-state 12-organ
coupled QSP-PBPK engine (v8.3), preserving machine-precision mass balance:

  1. Fast Zero-Allocation Flat-Scalar RHS (`make_fast_rhs_v85`) — identical
     ODE math to `whole_body_v83.rhs_ode_v83` (verified < 1e-11), removing
     per-step dictionary lookups and NumPy overhead for high throughput.
  2. Closed-Loop CTCAE v5.0 Protocol Safety Controller (`simulate_virtual_human_sandbox`)
     simulating real-world oncology supportive care inside a safe sandbox:
       - Lab/organ surveillance across all 12 organs every 24h
       - Dose holds (Drug A & Drug B) & stepwise RDI reductions (100% -> 75% -> 50%)
       - Antihypertensive rescue (SBP >= 145 mmHg; CCB/ACEi hemodynamic offset)
       - Corticosteroid rescue (Gr 2+ PNEU / irALT / GI / CNS) WITH honest
         immunosuppression & HPA/SBP trade-off!
       - Permanent discontinuation (Hy's Law, Gr 4, or persistent Gr 3+ > 14d)
       - Timestamped Safety Event Audit Log & exact RDI% calculation
  3. 12 Named "Real Person" Virtual Human Archetypes (paired Unmanaged vs Managed).
  4. Powered Paired Cohort (`N` Unmanaged vs `N` Protocol-Managed) with Dual-Trial
     Benchmarking against CheckMate 9ER (cabo+nivo) AND independent out-of-sample
     KEYNOTE-426 (axi+pembro) published safety/efficacy anchors (Wilson 95% CIs).
  5. Vectorized 10,000-Virtual-Human Population PK/DDI/Safety Stress Test using
     exact Rowland & Tozer hepatic clearance + Hill Emax organ toxicity equations.

STRICT SCIENTIFIC DISCLAIMER:
  All virtual humans, rescue offsets, and drug candidates are IN-SILICO research
  and hypothesis-generation abstractions only — NOT clinical advice or predictions
  for real patients. Independent Tier C validation remains NOT_COMPLETED.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.integrate import solve_ivp

import oncovex7_v31_dual_organ as v31
import oncovex7_v33_system as v33
from oncovex8.real_benchmark import wilson_ci_95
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

# Published phase III class anchors for honest dual-trial comparison (aRCC VEGF-TKI + PD-1)
DUAL_TRIAL_BENCHMARKS: Dict[str, Dict[str, float]] = {
    "CheckMate_9ER_cabo_nivo": {
        "ORR_pct": 55.7,
        "Gr3_ALT_pct": 5.0,
        "Gr3_HTN_pct": 13.0,
        "Gr3_GI_pct": 7.0,
        "Gr3_PPE_pct": 8.0,
        "Gr3_PNEU_pct": 1.6,
    },
    "KEYNOTE_426_axi_pembro_OOS": {
        "ORR_pct": 59.3,
        "Gr3_ALT_pct": 13.3,
        "Gr3_HTN_pct": 22.1,
        "Gr3_GI_pct": 9.1,
        "Gr3_PPE_pct": 5.1,
        "Gr3_PNEU_pct": 1.6,
    },
}


def make_fast_rhs_v85(
    drug: v31.DrugCandidateProfile,
    cov: Dict[str, float],
    flows: Dict[str, float],
    vols: Dict[str, float],
    steroid_level: float = 0.0,
    antihtn_mmhg: float = 0.0,
):
    """
    Zero-allocation scalar closure ODE RHS identical to `whole_body_v83.rhs_ode_v83`
    when `steroid_level == 0.0` and `antihtn_mmhg == 0.0`, plus mechanistic
    supportive-care rescue couplings when active inside the safety sandbox.
    """
    bw = float(cov["BW"])
    bw_scale_cl = (bw / 70.0) ** 0.75
    r_bp = max(0.30, float(cov.get("R_bp", 1.0)))
    fu_blood = float(drug.fu_A) / r_bp

    q_co = float(flows["Q_CO"])
    q_gut = float(flows["Q_gut"])
    q_liv_art = float(flows["Q_liv_art"])
    q_liv_tot = float(flows["Q_liv_tot"])
    q_kid = float(flows["Q_kid"])
    q_brn = float(flows["Q_brn"])
    q_mus = float(flows["Q_mus"])
    q_adi = float(flows["Q_adi"])
    q_skn = float(flows["Q_skn"])
    q_bon = float(flows["Q_bon"])
    q_car_base = float(flows["Q_car_base"])

    inv_v_ent = 1.0 / float(vols["GI_ent"])
    inv_v_pv = 1.0 / float(vols["PV"])
    inv_v_ven = 1.0 / float(vols["VEN"])
    inv_v_art = 1.0 / float(vols["ART"])
    inv_v_lun = 1.0 / float(vols["LUN"])
    inv_v_liv = 1.0 / float(vols["LIV"])
    inv_v_kid = 1.0 / float(vols["KID"])
    inv_v_brn = 1.0 / float(vols["BRN"])
    inv_v_mus = 1.0 / float(vols["MUS"])
    inv_v_adi = 1.0 / float(vols["ADI"])
    inv_v_skn = 1.0 / float(vols["SKN"])
    inv_v_bon = 1.0 / float(vols["BON"])
    inv_v_car = 1.0 / float(vols["CAR"])

    inv_kp_org = 1.0 / 1.8
    inv_kp_liv = 1.0 / 2.6
    inv_kp_lun = 1.0 / 2.2
    inv_kp_tum = 1.0 / 2.4

    i_3a4 = float(cov["I_3A4"])
    ind_3a4 = float(cov["IND_3A4"])
    f_abs = float(cov.get("F_abs_gut", 0.86))
    e_gut_coeff = float(drug.E_gut_base) * (1.0 - i_3a4) * ind_3a4
    cl_3a4_coeff = float(drug.CL_tot_NM_int) * float(drug.fm_3A4) * bw_scale_cl * (1.0 - i_3a4) * ind_3a4
    cl_2d6 = float(drug.CL_tot_NM_int) * float(drug.fm_2D6) * bw_scale_cl * float(cov["CYP2D6_AS"])
    cl_ren_base = float(drug.CL_tot_NM_int) * float(drug.fm_ren_ugt) * bw_scale_cl

    inv_v_c_b = 1.0 / float(drug.V_c_B)
    inv_v_p_b = 1.0 / float(drug.V_p_B)
    q_dist_b = float(drug.Q_dist_B)
    cl_lin_b_base = float(drug.CL_lin_B) * bw_scale_cl
    ada_susc = float(cov["ADA_susceptible"]) > 0.5
    ada_cl_mult = float(cov["ADA_cl_mult"])
    kd_pd1 = float(drug.Kd_PD1_nM)
    kd_ctla4 = float(drug.Kd_CTLA4_nM)
    k_on = 0.36
    k_off_p = kd_pd1 * k_on
    k_off_c = kd_ctla4 * k_on

    ic50_vegfr2 = float(drug.IC50_VEGFR2_nM)
    ic50_met = float(drug.IC50_MET_nM)
    ec50_alt = float(drug.EC50_ALT_nM)
    tgfb_blk = float(drug.tgfb_blockade)
    il6_blk = float(drug.il6_blockade)
    pde4b = float(drug.pde4b_antifib)
    syn_ti = float(drug.syn_tki_imm)

    il6_base = float(cov["IL6_base"])
    cyp3a4_base = float(cov["CYP3A4_base"])
    chemo = float(cov.get("chemo_boost", 0.0))
    k2_scale = float(cov["k2_scale"])
    k_kill_tki_h = (float(drug.k_kill_tki_d) / 24.0) * k2_scale
    k_kill_imm_h = (float(drug.k_kill_imm_d) / 24.0) * k2_scale

    pneu_sens = float(cov["pneu_sens"])
    fib_base = float(cov.get("fib_base", 1.0))
    e_alv_base = float(cov["e_alv_base"])
    base_loss_day = 0.08 + (0.509 if pneu_sens > 1.3 else 0.0)
    renal_rel = float(cov.get("renal_rel", 1.0))
    sbp_base = float(cov.get("sbp_baseline", 122.0))
    qt_sens = float(cov.get("qtcf_sensitivity", 1.0))
    bm_res = max(0.4, float(cov.get("bm_reserve", 1.0)))
    gi_sens = float(cov.get("gi_sensitivity", 1.0))
    bbb_base = float(cov.get("bbb_integrity", 1.0))

    # Honest supportive-care pharmacology (zero when unmanaged!)
    st = max(0.0, min(1.0, float(steroid_level)))
    st_ir_atten = 1.0 - 0.55 * st        # dampens irAE inflammatory drive [ASSUMED]
    st_cd8_cost = 1.0 - 0.25 * st        # honest efficacy trade-off [ASSUMED]
    st_sbp_pen = 4.0 * st                # corticosteroid fluid/BP effect (+4 mmHg)
    st_hpa_supp = 0.22 * st              # exogenous steroid suppresses endogenous HPA cortisol
    bp_off = max(0.0, float(antihtn_mmhg))

    lam0 = 0.0068 / 24.0
    lam1 = 0.95 / 24.0
    inv_lam1 = lam0 / lam1
    mu_sp = 2.0e-4 / 24.0
    mu_ps = 2.0e-5 / 24.0
    mu_pr = 3.0e-5 / 24.0
    inv_12 = 1.0 / 12.0

    dy = [0.0] * N_STATES_V83

    def rhs(t_h: float, y):
        v_s = y[S_T_S] if y[S_T_S] > 0.0 else 0.0
        v_p = y[S_T_P] if y[S_T_P] > 0.0 else 0.0
        v_r = y[S_T_R] if y[S_T_R] > 0.0 else 0.0
        v_tot = v_s + v_p + v_r

        if v_tot > 1e-6:
            qt = 0.00035 * v_tot * q_co
            q_tum = qt if qt < 0.05 * q_co else 0.05 * q_co
            v_tum_pk = v_tot * 0.001
            if v_tum_pk < 0.001:
                v_tum_pk = 0.001
            c_tum = y[S_A_TUM] / v_tum_pk
            c_tum_v = c_tum * inv_kp_tum
        else:
            q_tum = 0.0
            c_tum = 0.0
            c_tum_v = 0.0
        q_car = q_car_base - q_tum

        c_ent = y[S_A_GI_ENT] * inv_v_ent
        c_pv = y[S_A_PV] * inv_v_pv
        c_ven = y[S_A_VEN] * inv_v_ven
        c_art = y[S_A_ART] * inv_v_art
        c_lun = y[S_A_LUN] * inv_v_lun
        c_liv = y[S_A_LIV] * inv_v_liv
        c_kid = y[S_A_KID] * inv_v_kid

        c_ent_v = c_ent * inv_kp_org
        c_lun_v = c_lun * inv_kp_lun
        c_liv_v = c_liv * inv_kp_liv
        c_kid_v = c_kid * inv_kp_org

        cyp_pool = y[S_CYP3A4_REL] if y[S_CYP3A4_REL] > 0.05 else 0.05
        ren_dyn = y[S_KID_EGFR] if y[S_KID_EGFR] > 0.10 else 0.10

        eg = e_gut_coeff * cyp_pool
        if eg < 0.0:
            eg = 0.0
        elif eg > 0.95:
            eg = 0.95
        abs_flux = 0.90 * y[S_A_GI_LUM]
        f_eg = f_abs * (1.0 - eg)
        dy[S_A_GI_LUM] = -abs_flux
        dy[S_A_GI_ENT] = f_eg * abs_flux + q_gut * (c_art - c_ent_v)
        gut_loss = (1.0 - f_eg) * abs_flux
        dy[S_A_PV] = q_gut * (c_ent_v - c_pv)

        cu_liv_uM = fu_blood * c_liv_v
        cu_kid_uM = fu_blood * c_kid_v
        met_hep = (cl_3a4_coeff * cyp_pool + cl_2d6) * cu_liv_uM
        exc_ren = cl_ren_base * (0.65 * ren_dyn + 0.35) * cu_kid_uM

        dy[S_A_LIV] = q_liv_art * c_art + q_gut * c_pv - q_liv_tot * c_liv_v - met_hep
        dy[S_A_M_HEP] = gut_loss + met_hep
        dy[S_A_KID] = q_kid * (c_art - c_kid_v) - exc_ren
        dy[S_A_M_REN] = exc_ren
        dy[S_A_TUM] = q_tum * (c_art - c_tum_v) if v_tot > 1e-6 else 0.0

        c_brn = y[S_A_BRN] * inv_v_brn
        c_mus = y[S_A_MUS] * inv_v_mus
        c_adi = y[S_A_ADI] * inv_v_adi
        c_skn = y[S_A_SKN] * inv_v_skn
        c_bon = y[S_A_BON] * inv_v_bon
        c_car = y[S_A_CAR] * inv_v_car

        c_brn_v = c_brn * inv_kp_org
        c_mus_v = c_mus * inv_kp_org
        c_adi_v = c_adi * inv_kp_org
        c_skn_v = c_skn * inv_kp_org
        c_bon_v = c_bon * inv_kp_org
        c_car_v = c_car * inv_kp_org

        dy[S_A_BRN] = q_brn * (c_art - c_brn_v)
        dy[S_A_MUS] = q_mus * (c_art - c_mus_v)
        dy[S_A_ADI] = q_adi * (c_art - c_adi_v)
        dy[S_A_SKN] = q_skn * (c_art - c_skn_v)
        dy[S_A_BON] = q_bon * (c_art - c_bon_v)
        dy[S_A_CAR] = q_car * (c_art - c_car_v)

        ven_ret = (
            q_liv_tot * c_liv_v + q_kid * c_kid_v + q_tum * c_tum_v
            + q_brn * c_brn_v + q_mus * c_mus_v + q_adi * c_adi_v
            + q_skn * c_skn_v + q_bon * c_bon_v + q_car * c_car_v
        )
        dy[S_A_VEN] = ven_ret - q_co * c_ven
        dy[S_A_LUN] = q_co * (c_ven - c_lun_v)
        dy[S_A_ART] = q_co * (c_lun_v - c_art)

        # Drug B zero-leak molar balance
        a_b_cen = y[S_B_A_CEN] if y[S_B_A_CEN] > 0.0 else 0.0
        a_b_per = y[S_B_A_PER] if y[S_B_A_PER] > 0.0 else 0.0
        a_b_tum = y[S_B_A_TUM_IF] if y[S_B_A_TUM_IF] > 0.0 else 0.0
        a_b_lun = y[S_B_A_LUNG_IF] if y[S_B_A_LUNG_IF] > 0.0 else 0.0
        a_cplx_p = y[S_B_A_CPLX_PD1] if y[S_B_A_CPLX_PD1] > 0.0 else 0.0
        a_cplx_c = y[S_B_A_CPLX_CTLA4] if y[S_B_A_CPLX_CTLA4] > 0.0 else 0.0
        ada = y[S_ADA] if y[S_ADA] > 0.0 else 0.0

        if v_tot > 1e-6:
            v_tum_if = 0.030 * math.sqrt(v_tot / 35.0)
            if v_tum_if < 0.005:
                v_tum_if = 0.005
        else:
            v_tum_if = 0.030
        c_b_cen = a_b_cen * inv_v_c_b
        c_b_per = a_b_per * inv_v_p_b
        c_b_tum = a_b_tum / v_tum_if
        c_b_lun = a_b_lun / 0.120

        ada_drive = 1.0 if (ada_susc and t_h >= 504.0 and c_b_cen > 0.1) else 0.0
        dy[S_ADA] = 0.0038 * ada_drive * (1.0 - ada) - 0.0005 * (1.0 - ada_drive) * ada
        cl_b_eff = cl_lin_b_base * (1.0 + ada_cl_mult * ada)

        tme_norm = y[S_TME_NORM]
        if tme_norm < 0.0:
            tme_norm = 0.0
        elif tme_norm > 1.0:
            tme_norm = 1.0
        sigma_tum = 0.60 * (1.0 - 0.55 * tme_norm)
        if sigma_tum < 0.20:
            sigma_tum = 0.20

        flux_per = q_dist_b * (c_b_cen - c_b_per)
        net_tum = 0.0032 * ((1.0 - sigma_tum) * c_b_cen - 0.80 * c_b_tum)
        net_lun = 0.0045 * (0.45 * c_b_cen - 0.80 * c_b_lun)

        cd8_pos = y[S_IMM_CD8] if y[S_IMM_CD8] > 0.0 else 0.0
        treg_pos = y[S_IMM_TREG] if y[S_IMM_TREG] > 0.0 else 0.0
        r_tot_p = 1.50 * (0.5 + 0.5 * cd8_pos) * v_tum_if
        r_tot_c = 0.90 * (0.4 + 0.6 * treg_pos) * v_tum_if
        r_free_p = (r_tot_p - a_cplx_p) / v_tum_if
        if r_free_p < 0.0:
            r_free_p = 0.0
        r_free_c = (r_tot_c - a_cplx_c) / v_tum_if
        if r_free_c < 0.0:
            r_free_c = 0.0

        bind_p = k_on * c_b_tum * r_free_p * v_tum_if
        unbind_p = k_off_p * a_cplx_p
        int_p = 0.035 * a_cplx_p
        bind_c = k_on * c_b_tum * r_free_c * v_tum_if
        unbind_c = k_off_c * a_cplx_c
        int_c = 0.055 * a_cplx_c
        elim_b = cl_b_eff * c_b_cen

        dy[S_B_A_CEN] = -elim_b - flux_per - net_tum - net_lun
        dy[S_B_A_PER] = flux_per
        dy[S_B_A_TUM_IF] = net_tum - bind_p + unbind_p - bind_c + unbind_c
        dy[S_B_A_LUNG_IF] = net_lun
        dy[S_B_A_CPLX_PD1] = bind_p - unbind_p - int_p
        dy[S_B_A_CPLX_CTLA4] = bind_c - unbind_c - int_c
        dy[S_B_SINK_LIN] = elim_b
        dy[S_B_SINK_INT_PD1] = int_p
        dy[S_B_SINK_INT_CTLA4] = int_c

        ro_pd1 = a_cplx_p / (r_tot_p + 1e-12)
        if ro_pd1 > 1.0:
            ro_pd1 = 1.0
        ro_ctla4 = a_cplx_c / (r_tot_c + 1e-12)
        if ro_ctla4 > 1.0:
            ro_ctla4 = 1.0
        ro_lun_pd1 = c_b_lun / (kd_pd1 + c_b_lun)

        cu_tum_nM = 1000.0 * fu_blood * c_tum_v
        cu_lun_nM = 1000.0 * fu_blood * c_lun_v
        cu_liv_nM = 1000.0 * cu_liv_uM
        cu_kid_nM = 1000.0 * cu_kid_uM
        cu_art_nM = 1000.0 * fu_blood * c_art
        cu_ent_nM = 1000.0 * fu_blood * c_ent_v
        cu_brn_nM = 1000.0 * fu_blood * c_brn_v
        cu_skn_nM = 1000.0 * fu_blood * c_skn_v
        cu_mus_nM = 1000.0 * fu_blood * c_mus_v

        e_vegfr2 = cu_tum_nM / (ic50_vegfr2 + cu_tum_nM)
        e_met = cu_tum_nM / (ic50_met + cu_tum_nM)

        # TME + Immune
        dy[S_TME_NORM] = 0.025 * ((0.15 + 0.80 * e_vegfr2) - y[S_TME_NORM])
        ht = 0.65 * (1.0 - 0.65 * tme_norm) * (v_tot / (v_tot + 20.0) if v_tot > 0.0 else 0.0)
        if ht < 0.05:
            ht = 0.05
        elif ht > 0.95:
            ht = 0.95
        dy[S_TME_HYPOX] = 0.030 * (ht - y[S_TME_HYPOX])
        ifp_t = 6.0 + 18.0 * (1.0 - 0.55 * tme_norm) * (v_tot / (v_tot + 30.0) if v_tot > 0.0 else 0.0)
        dy[S_TME_IFP] = 0.035 * (ifp_t - y[S_TME_IFP])

        mfib_ex = y[S_LUNG_M_FIB] - 1.0
        if mfib_ex < 0.0:
            mfib_ex = 0.0
        tgfb_t = (0.8 + 0.45 * y[S_TME_HYPOX] + 0.35 * mfib_ex) * (1.0 - tgfb_blk)
        dy[S_TME_TGFB] = 0.020 * ((tgfb_t if tgfb_t > 0.15 else 0.15) - y[S_TME_TGFB])
        tgfb_ex = y[S_TME_TGFB] - 0.8
        tgfb_supp = 1.0 / (1.0 + 0.25 * (tgfb_ex if tgfb_ex > 0.0 else 0.0))

        icd = 0.8 * e_met + 0.5 * chemo
        dy[S_IMM_DC] = 0.030 * ((1.0 + 1.1 * icd + 0.6 * ro_ctla4) - y[S_IMM_DC])
        tr_t = 1.0 - 0.55 * ro_ctla4
        dy[S_IMM_TREG] = 0.016 * ((tr_t if tr_t > 0.25 else 0.25) - y[S_IMM_TREG])
        exh_t = 0.45 * (1.0 - 0.72 * ro_pd1) + 0.25 * y[S_TME_HYPOX]
        if exh_t < 0.05:
            exh_t = 0.05
        elif exh_t > 0.90:
            exh_t = 0.90
        dy[S_IMM_EXH] = 0.020 * (exh_t - y[S_IMM_EXH])

        cd8_t = (
            (0.65 + 0.55 * y[S_IMM_DC])
            * (1.0 + 0.95 * ro_pd1 + 0.45 * ro_ctla4)
            * (1.0 + 0.55 * tme_norm)
            * tgfb_supp
            * st_cd8_cost
            / (0.55 + 0.45 * y[S_IMM_TREG])
        )
        dy[S_IMM_CD8] = 0.012 * ((cd8_t if cd8_t > 0.2 else 0.2) - y[S_IMM_CD8])
        ifng_t = y[S_IMM_CD8] * (1.0 - 0.65 * y[S_IMM_EXH])
        dy[S_IMM_IFNG] = 0.060 * ((ifng_t if ifng_t > 0.2 else 0.2) - y[S_IMM_IFNG])

        # IL-6 -> CYP3A4
        ifng_m1 = y[S_IMM_IFNG] - 1.0
        if ifng_m1 < 0.0:
            ifng_m1 = 0.0
        il6_prod = 0.14 * il6_base + 0.18 * (v_tot / 100.0) + 0.65 * st_ir_atten * ifng_m1 * (0.2 + 0.8 * ro_pd1)
        dy[S_IL6] = il6_prod - 0.14 * y[S_IL6]
        il6_eff = (y[S_IL6] - 5.0) * (1.0 - il6_blk) * st_ir_atten
        if il6_eff < 0.0:
            il6_eff = 0.0
        dy[S_CYP3A4_REL] = 0.020 * (cyp3a4_base * (1.0 - 0.65 * il6_eff / (28.0 + il6_eff)) - y[S_CYP3A4_REL])

        # Tumour evolution
        tki_kill = k_kill_tki_h * (e_met + 0.35 * chemo)
        ifng_k = y[S_IMM_IFNG] - 0.45
        if ifng_k < 0.0:
            ifng_k = 0.0
        imm_kill = k_kill_imm_h * (ifng_k / 2.2) * (1.0 + syn_ti * tme_norm * e_vegfr2)
        if v_tot > 1e-9:
            ratio = inv_lam1 * v_tot
            denom = (1.0 + ratio ** 12.0) ** inv_12
        else:
            denom = 1.0
        dy[S_T_S] = (lam0 * v_s / denom) - (tki_kill + imm_kill) * v_s - mu_sp * v_s + mu_ps * v_p
        dy[S_T_P] = (lam0 * v_p / denom) + mu_sp * v_s - (mu_ps + mu_pr) * v_p - (0.22 * tki_kill + 0.30 * imm_kill) * v_p
        dy[S_T_R] = (lam0 * v_r / denom) + mu_pr * v_p - (0.02 * tki_kill + 0.25 * imm_kill) * v_r

        ifng_ex = (y[S_IMM_IFNG] - 0.8) / 4.0
        if ifng_ex < 0.0:
            ifng_ex = 0.0
        elif ifng_ex > 2.5:
            ifng_ex = 2.5
        ir_drive = ifng_ex * ro_ctla4 * st_ir_atten

        # [1] Liver + Hy's Law
        liv_sq = cu_liv_nM * cu_liv_nM
        ec_sq = ec50_alt * ec50_alt
        alt_hill = 7.0 * liv_sq / (ec_sq + liv_sq)
        liv_od_ex = cu_liv_nM - 1.5 * ec50_alt
        alt_od = 18.0 * ((liv_od_ex / ec50_alt) ** 1.15) if liv_od_ex > 0.0 else 0.0
        alt_ir = 0.55 * st_ir_atten * ifng_m1 * (0.25 + 0.75 * ro_ctla4) / 3.0
        alt_sum = 1.0 + alt_hill + alt_od + alt_ir
        if alt_sum > 120.0:
            alt_sum = 120.0
        dy[S_TOX_ALT] = 0.015 * (24.0 * alt_sum - y[S_TOX_ALT])

        alt_v = y[S_TOX_ALT]
        bili_t = 0.70
        if alt_v > 24.0:
            bili_t += 0.08 * (alt_v - 24.0) / 100.0
        if alt_v > 100.0:
            bili_t += 0.45 * (alt_v - 100.0) / 100.0
        if alt_v > 240.0:
            bili_t += 1.8 * ((alt_v - 240.0) / 200.0) ** 1.2
        if bili_t > 18.0:
            bili_t = 18.0
        dy[S_LIV_BILI] = 0.006 * (bili_t - y[S_LIV_BILI])

        # [3] Lungs
        ifng_l = y[S_IMM_IFNG] - 0.6
        ici_lung = 0.18 * st_ir_atten * ro_lun_pd1 * (ifng_l if ifng_l > 0.0 else 0.0) * pneu_sens * (1.0 - 0.65 * il6_blk)
        lun_ex = cu_lun_nM - 140.0
        tki_lung = (0.40 * cu_lun_nM / (140.0 + cu_lun_nM) + (0.85 * ((lun_ex / 140.0) ** 1.15) if lun_ex > 0.0 else 0.0)) * pneu_sens
        k_inj = (0.0035 * (0.15 / 0.85)) * (1.0 + 0.9 * tki_lung + 0.8 * ici_lung)
        dy[S_LUNG_E_ALV] = 0.0035 * (1.0 + 0.25 * pde4b) * (1.0 - y[S_LUNG_E_ALV]) - k_inj * y[S_LUNG_E_ALV]
        ealv_drop = 0.85 - y[S_LUNG_E_ALV]
        fib_d = (1.0 + 1.6 * (ealv_drop if ealv_drop > 0.0 else 0.0) + 0.45 * (tgfb_ex if tgfb_ex > 0.0 else 0.0)) * (1.0 - 0.50 * pde4b)
        dy[S_LUNG_M_FIB] = 0.0040 * (fib_base * fib_d - y[S_LUNG_M_FIB])
        dy[S_LUNG_C_ECM] = 0.0028 * (y[S_LUNG_M_FIB] * (1.0 - 0.35 * pde4b) - y[S_LUNG_C_ECM])
        ecm_pow = (y[S_LUNG_C_ECM] ** 1.15) if y[S_LUNG_C_ECM] > 0.0 else 0.0
        if ecm_pow < 0.5:
            ecm_pow = 0.5
        ealv_70 = 0.70 - y[S_LUNG_E_ALV]
        dy[S_LUNG_FVC] = -((base_loss_day * ecm_pow * (1.0 - 0.38 * pde4b)) + 2.8 * (ealv_70 if ealv_70 > 0.0 else 0.0)) / 24.0
        eb_drop = e_alv_base - y[S_LUNG_E_ALV]
        ecm_m1 = y[S_LUNG_C_ECM] - 1.0
        pneu_t = 0.50 * (1.0 + tki_lung + ici_lung + 2.5 * (eb_drop if eb_drop > 0.0 else 0.0)) * (1.0 + 0.35 * (ecm_m1 if ecm_m1 > 0.0 else 0.0))
        if pneu_t > 10.0:
            pneu_t = 10.0
        dy[S_TOX_PNEU] = 0.018 * (pneu_t - y[S_TOX_PNEU])

        # [2] Kidneys
        kid_ex = cu_kid_nM - 220.0
        kid_od = 1.6 * ((kid_ex / 220.0) ** 1.15) if kid_ex > 0.0 else 0.0
        ck_p = cu_kid_nM ** 1.5
        kim1_t = 1.0 + 1.4 * ck_p / (5724.334022399462 + ck_p) + kid_od + 0.25 * ir_drive
        if kim1_t > 10.0:
            kim1_t = 10.0
        dy[S_KID_KIM1] = 0.014 * (kim1_t - y[S_KID_KIM1])
        km1 = y[S_KID_KIM1] - 1.0
        egfr_pen = 0.45 * km1 / (3.0 + km1) if km1 > 0.0 else 0.0
        eg_t = renal_rel * (1.0 - egfr_pen)
        dy[S_KID_EGFR] = 0.004 * ((eg_t if eg_t > 0.10 else 0.10) - y[S_KID_EGFR])

        # [4] Heart (with honest antihypertensive rescue & steroid BP offset!)
        art_120 = cu_art_nM - 120.0
        sbp_t = sbp_base + st_sbp_pen - bp_off + 36.0 * cu_art_nM / (45.0 + cu_art_nM) + (0.055 * art_120 if art_120 > 0.0 else 0.0)
        if sbp_t > 230.0:
            sbp_t = 230.0
        elif sbp_t < 90.0:
            sbp_t = 90.0
        dy[S_TOX_SBP] = 0.030 * (sbp_t - y[S_TOX_SBP])
        qt_t = qt_sens * (18.5 * cu_art_nM / (52.0 + cu_art_nM) + (0.075 * art_120 if art_120 > 0.0 else 0.0))
        if qt_t > 85.0:
            qt_t = 85.0
        dy[S_HRT_QTCF] = 0.045 * (qt_t - y[S_HRT_QTCF])
        sbp_ex = y[S_TOX_SBP] - 135.0
        tgfb_lo = 0.45 - y[S_TME_TGFB]
        qt_ex = y[S_HRT_QTCF] - 15.0
        card_t = 1.0 + (0.45 * sbp_ex / 40.0 if sbp_ex > 0.0 else 0.0) + 0.55 * ir_drive + (1.8 * tgfb_lo if tgfb_lo > 0.0 else 0.0) + (0.012 * qt_ex if qt_ex > 0.0 else 0.0)
        if card_t > 8.0:
            card_t = 8.0
        dy[S_HRT_CARD] = 0.010 * (card_t - y[S_HRT_CARD])

        # [5] Bone Marrow
        dy[S_TOX_ANC] = 0.025 * (4.2 * bm_res / (1.0 + 0.008 * cu_art_nM + 1.8 * chemo) - y[S_TOX_ANC])
        plt_t = 250.0 * bm_res / (1.0 + 0.0045 * cu_art_nM + 1.15 * chemo)
        dy[S_BM_PLT] = 0.012 * ((plt_t if plt_t > 12.0 else 12.0) - y[S_BM_PLT])
        hgb_t = 13.8 * bm_res / (1.0 + 0.0014 * cu_art_nM + 0.35 * chemo)
        dy[S_BM_HGB] = 0.004 * ((hgb_t if hgb_t > 5.5 else 5.5) - y[S_BM_HGB])

        # [6] GI
        gi_d = gi_sens * (0.50 * cu_ent_nM / (180.0 + cu_ent_nM) + 0.30 * pde4b + 0.45 * ir_drive + 0.55 * chemo)
        muc_t = 1.0 / (1.0 + 0.45 * gi_d)
        dy[S_GI_MUC] = 0.020 * ((muc_t if muc_t > 0.20 else 0.20) - y[S_GI_MUC])
        gi_t = 0.50 + 2.2 * (1.0 - y[S_GI_MUC]) + (0.95 * (gi_d - 0.95) if gi_d > 0.95 else 0.0)
        dy[S_GI_TOX] = 0.025 * ((gi_t if gi_t < 6.0 else 6.0) - y[S_GI_TOX])

        # [7] CNS
        il6_10 = (y[S_IL6] - 10.0) * (1.0 - 0.6 * il6_blk) * st_ir_atten
        if il6_10 < 0.0:
            il6_10 = 0.0
        brn_80 = cu_brn_nM - 80.0
        bbb_t = bbb_base / (1.0 + 0.008 * il6_10 + (0.0015 * brn_80 if brn_80 > 0.0 else 0.0))
        dy[S_CNS_BBB] = 0.010 * ((bbb_t if bbb_t > 0.35 else 0.35) - y[S_CNS_BBB])
        cu_cns_eff = cu_brn_nM * (0.22 * (1.0 + 1.5 * (1.0 - y[S_CNS_BBB])))
        cns_t = 0.20 + 2.4 * cu_cns_eff / (180.0 + cu_cns_eff) + 0.30 * ir_drive * (1.2 - y[S_CNS_BBB])
        dy[S_CNS_TOX] = 0.018 * ((cns_t if cns_t < 6.0 else 6.0) - y[S_CNS_TOX])

        # [8] Thyroid
        thy_stress = 0.55 * cu_art_nM / (150.0 + cu_art_nM) + 0.45 * ir_drive
        ft4_t = 15.0 / (1.0 + 0.34 * thy_stress)
        if ft4_t < 4.5:
            ft4_t = 4.5
        ft4_c = y[S_END_FT4] if y[S_END_FT4] > 4.5 else 4.5
        tsh_t = 2.0 * ((15.0 / ft4_c) ** 1.6)
        if tsh_t > 40.0:
            tsh_t = 40.0
        dy[S_END_FT4] = 0.003 * (ft4_t - y[S_END_FT4])
        dy[S_END_TSH] = 0.004 * (tsh_t - y[S_END_TSH])

        # [9] Skin PPE
        skn_160 = cu_skn_nM - 160.0
        ppe_t = 0.40 + 1.85 * cu_skn_nM / (130.0 + cu_skn_nM) + 0.55 * ir_drive + (0.35 * skn_160 / 160.0 if skn_160 > 0.0 else 0.0)
        dy[S_SKN_PPE] = 0.014 * ((ppe_t if ppe_t < 5.0 else 5.0) - y[S_SKN_PPE])

        # [10] Pancreas Lipase
        art_220 = cu_art_nM - 220.0
        lip_t = 0.80 + 1.4 * cu_art_nM / (240.0 + cu_art_nM) + 0.70 * ir_drive + (1.5 * ((art_220 / 220.0) ** 1.1) if art_220 > 0.0 else 0.0)
        dy[S_PAN_LIP] = 0.012 * ((lip_t if lip_t < 12.0 else 12.0) - y[S_PAN_LIP])

        # [11] Adrenal Cortisol (with exogenous steroid HPA suppression trade-off)
        adr_t = 1.0 / (1.0 + 0.28 * ir_drive + 0.22 * cu_art_nM / (260.0 + cu_art_nM) + st_hpa_supp)
        dy[S_ADR_CORT] = 0.005 * ((adr_t if adr_t > 0.18 else 0.18) - y[S_ADR_CORT])

        # [12] Skeletal Muscle CK
        mus_220 = cu_mus_nM - 220.0
        ck_t = 0.80 + 1.5 * cu_mus_nM / (260.0 + cu_mus_nM) + 0.85 * ir_drive + (2.2 * ((mus_220 / 220.0) ** 1.1) if mus_220 > 0.0 else 0.0)
        dy[S_MUS_CK] = 0.010 * ((ck_t if ck_t < 16.0 else 16.0) - y[S_MUS_CK])

        return dy

    return rhs


def _make_cov(
    bw: float = 70.0,
    cyp3a4: float = 1.0,
    cyp2d6: float = 1.0,
    i_3a4: float = 0.0,
    ind_3a4: float = 1.0,
    renal_rel: float = 1.0,
    sbp0: float = 126.0,
    il6: float = 6.0,
    is_ild: bool = False,
    pneu_sens: float = 1.0,
    ada_susc: float = 0.0,
    ada_cl: float = 0.0,
    k2_scale: float = 1.0,
    r_bp: float = 1.0,
    qt_sens: float = 1.0,
    gi_sens: float = 1.0,
    bm_res: float = 1.0,
    bbb: float = 1.0,
) -> Dict[str, float]:
    return {
        "BW": float(bw),
        "CYP3A4_base": float(cyp3a4),
        "CYP2D6_AS": float(cyp2d6),
        "I_3A4": float(i_3a4),
        "IND_3A4": float(ind_3a4),
        "ADA_susceptible": float(ada_susc),
        "ADA_cl_mult": float(ada_cl),
        "k2_scale": float(k2_scale),
        "pneu_sens": float(1.6 if is_ild else pneu_sens),
        "IL6_base": float(il6),
        "F_abs_gut": 0.86,
        "e_alv_base": float(0.66 if is_ild else 0.85),
        "chemo_boost": 0.0,
        "fib_base": float(1.75 if is_ild else 1.0),
        "renal_rel": float(renal_rel),
        "qtcf_sensitivity": float(qt_sens),
        "bm_reserve": float(bm_res),
        "gi_sensitivity": float(gi_sens),
        "bbb_integrity": float(bbb),
        "sbp_baseline": float(sbp0),
        "R_bp": float(r_bp),
    }


def _ctcae_grades_snapshot(y: np.ndarray) -> Dict[str, int]:
    alt, bili = float(y[S_TOX_ALT]), float(y[S_LIV_BILI])
    pneu, sbp, qt = float(y[S_TOX_PNEU]), float(y[S_TOX_SBP]), float(y[S_HRT_QTCF])
    gi, ppe, cns = float(y[S_GI_TOX]), float(y[S_SKN_PPE]), float(y[S_CNS_TOX])
    anc, lip, ck = float(y[S_TOX_ANC]), float(y[S_PAN_LIP]), float(y[S_MUS_CK])
    tsh, cort, kim1 = float(y[S_END_TSH]), float(y[S_ADR_CORT]), float(y[S_KID_KIM1])

    def g_alt():
        if alt >= 480 or (alt >= 120 and bili >= 2.4):
            return 4
        if alt >= 200:
            return 3
        if alt >= 120:
            return 2
        if alt >= 60:
            return 1
        return 0

    def g_htn():
        if sbp >= 180:
            return 4
        if sbp >= 160:
            return 3
        if sbp >= 145:
            return 2
        if sbp >= 135:
            return 1
        return 0

    def g_pneu():
        if pneu >= 3.2:
            return 4
        if pneu >= 2.2:
            return 3
        if pneu >= 1.55:
            return 2
        if pneu >= 1.1:
            return 1
        return 0

    def g_gi():
        if gi >= 3.5:
            return 4
        if gi >= 2.5:
            return 3
        if gi >= 1.75:
            return 2
        if gi >= 1.2:
            return 1
        return 0

    def g_ppe():
        if ppe >= 3.5:
            return 4
        if ppe >= 2.5:
            return 3
        if ppe >= 1.75:
            return 2
        if ppe >= 1.2:
            return 1
        return 0

    def g_qt():
        if qt >= 45:
            return 3
        if qt >= 20:
            return 2
        if qt >= 10:
            return 1
        return 0

    return {
        "liver": g_alt(),
        "lungs": g_pneu(),
        "heart_htn": g_htn(),
        "heart_qt": g_qt(),
        "gi": g_gi(),
        "skin": g_ppe(),
        "kidneys": 3 if kim1 >= 3.0 else (2 if kim1 >= 2.0 else (1 if kim1 >= 1.4 else 0)),
        "bone_marrow": 3 if anc < 1.0 else (2 if anc < 1.5 else (1 if anc < 2.0 else 0)),
        "cns": 3 if cns >= 2.2 else (2 if cns >= 1.5 else (1 if cns >= 0.9 else 0)),
        "thyroid": 3 if tsh >= 10.0 else (2 if tsh >= 4.5 else (1 if tsh >= 3.5 else 0)),
        "pancreas": 3 if lip >= 3.0 else (2 if lip >= 2.0 else (1 if lip >= 1.4 else 0)),
        "adrenal": 3 if cort < 0.45 else (2 if cort < 0.55 else (1 if cort < 0.72 else 0)),
        "muscle": 3 if ck >= 5.0 else (2 if ck >= 3.0 else (1 if ck >= 1.8 else 0)),
    }


def simulate_virtual_human_sandbox(
    drug: v31.DrugCandidateProfile,
    cov: Dict[str, float],
    dose_a_mg: float = 80.0,
    dose_b_mg_kg: float = 3.0,
    days: int = 168,
    v0_cm3: float = 35.0,
    fvc0_ml: float = 3200.0,
    protocol_managed: bool = True,
    auto_ckd_dose: bool = True,
    capture_timeseries: bool = False,
    label: str = "virtual_human",
    rtol: float = 1e-4,
    atol: float = 1e-7,
) -> Dict[str, Any]:
    """
    Simulate ONE virtual human across 12 organ systems (66 active ODE states)
    inside a closed-loop CTCAE v5.0 safety sandbox.

    Protocol rules (when `protocol_managed=True`):
      - Optional renal/hepatic starting dose adjustment (`auto_ckd_dose`)
      - Gr 2+ HTN (SBP >= 145 mmHg): start antihypertensive rescue (-18 mmHg offset)
      - Gr 2+ ALT / PNEU / GI / Skin / CNS: hold Drug A (and Drug B on Gr 2+ irAE)
        until recovery; start corticosteroid rescue on Gr 2+ PNEU / irALT / GI / CNS
      - Upon recovery: resume at 1-step reduced dose level (100% -> 75% -> 50%)
      - Hy's Law (ALT >= 120 & BILI >= 2.4), Gr 4 toxicity, or Gr 3+ lasting > 14d:
        permanent treatment discontinuation
    """
    if dose_a_mg < 0 or dose_b_mg_kg < 0 or days <= 0:
        raise ValueError("Invalid dose or days")

    events: List[Dict[str, Any]] = []
    if auto_ckd_dose and protocol_managed:
        rx = v33.recommend_clinical_dose(drug, cov, dose_a_mg, dose_b_mg_kg)
        start_da = float(rx["dose_a_mg"])
        if start_da < dose_a_mg - 0.1:
            events.append({
                "day": 0, "organ": "kidneys/liver", "grade": 0, "trigger": "baseline_covariate",
                "action": "STARTING_DOSE_ADJUST", "dose_before": round(dose_a_mg, 1), "dose_after": round(start_da, 1),
            })
    else:
        start_da = float(dose_a_mg)

    dose_levels = [start_da, round(0.75 * start_da, 1), round(0.50 * start_da, 1)]
    lvl_idx = 0
    holding_a = False
    holding_b = False
    discontinued = False
    discontinue_day: Optional[int] = None
    steroid_level = 0.0
    steroid_days = 0
    antihtn_mmhg = 0.0
    antihtn_day: Optional[int] = None
    persist_g3_days = 0
    n_holds = 0
    n_reductions = 0

    flows, vols = v31.get_flows_and_volumes(float(cov["BW"]))
    y = make_initial_state_66(
        v0_cm3=v0_cm3,
        il6_base=float(cov["IL6_base"]),
        cyp3a4_base=float(cov["CYP3A4_base"]),
        e_alv_base=float(cov["e_alv_base"]),
        fvc0_ml=fvc0_ml,
        fib_base=float(cov.get("fib_base", 1.0)),
        renal_rel=float(cov.get("renal_rel", 1.0)),
        bbb_integrity=float(cov.get("bbb_integrity", 1.0)),
        sbp_baseline=float(cov.get("sbp_baseline", 126.0)),
    )

    mw_a, mw_b, bw = float(drug.MW_A), float(drug.MW_B), float(cov["BW"])
    cum_a = 0.0
    cum_b = 0.0
    planned_a = dose_a_mg * days
    actual_a = 0.0
    planned_b = dose_b_mg_kg * ((days + 20) // 21)
    actual_b = 0.0

    v_hist = [v0_cm3]
    peak_alt, peak_bili, peak_pneu, peak_sbp, peak_qtcf, peak_card = 24.0, 0.7, 0.5, float(y[S_TOX_SBP]), 0.0, 1.0
    peak_kim1, peak_gi, peak_cns, peak_tsh, peak_ppe, peak_lip, peak_ck = 1.0, 0.5, 0.2, 2.0, 0.4, 0.8, 0.8
    min_egfr, min_anc, min_plt, min_hgb, min_ft4, min_cort = float(y[S_KID_EGFR]), 4.2, 250.0, 13.8, 15.0, 1.0
    max_grade_seen = 0

    ts: Optional[Dict[str, List[float]]] = None
    if capture_timeseries:
        ts = {
            "day": [0], "dose_a": [round(start_da, 1)], "V_tum": [round(v0_cm3, 2)],
            "ALT": [24.0], "BILI": [0.7], "PNEU": [0.5], "SBP": [round(float(y[S_TOX_SBP]), 1)],
            "QTcF": [0.0], "GI": [0.5], "KIM1": [1.0], "eGFR": [round(float(y[S_KID_EGFR]), 3)],
            "TSH": [2.0], "PPE": [0.4], "LIP": [0.8], "CORT": [1.0], "CK": [0.8],
            "CNS": [0.2], "ANC": [4.2], "steroid": [0.0],
        }

    # Cache RHS closure keyed by (steroid_level, antihtn_mmhg) to avoid recreating unnecessarily
    cached_key: Optional[Tuple[float, float]] = None
    rhs_fn = None

    for day in range(days):
        curr_da = 0.0 if (discontinued or holding_a) else dose_levels[lvl_idx]
        curr_db = 0.0 if (discontinued or holding_b) else dose_b_mg_kg
        if curr_da > 0.0:
            y[S_A_GI_LUM] += (curr_da * 1000.0) / mw_a
            cum_a += (curr_da * 1000.0) / mw_a
            actual_a += curr_da
        if curr_db > 0.0 and (day % 21 == 0):
            y[S_B_A_CEN] += curr_db * bw * 1e6 / mw_b
            cum_b += curr_db * bw * 1e6 / mw_b
            actual_b += curr_db

        key = (round(steroid_level, 2), round(antihtn_mmhg, 1))
        if key != cached_key:
            rhs_fn = make_fast_rhs_v85(drug, cov, flows, vols, steroid_level=steroid_level, antihtn_mmhg=antihtn_mmhg)
            cached_key = key

        sol = solve_ivp(rhs_fn, (day * 24.0, (day + 1) * 24.0), y, method="BDF", rtol=rtol, atol=atol, max_step=24.0)
        if not sol.success:
            raise RuntimeError(f"v8.5 BDF failed day {day} ({label}): {sol.message}")
        y = np.maximum(0.0, sol.y[:, -1])
        v_tot = float(y[S_T_S] + y[S_T_P] + y[S_T_R])
        v_hist.append(v_tot)

        # Peaks / nadirs
        peak_alt = max(peak_alt, float(y[S_TOX_ALT]))
        peak_bili = max(peak_bili, float(y[S_LIV_BILI]))
        peak_pneu = max(peak_pneu, float(y[S_TOX_PNEU]))
        peak_sbp = max(peak_sbp, float(y[S_TOX_SBP]))
        peak_qtcf = max(peak_qtcf, float(y[S_HRT_QTCF]))
        peak_card = max(peak_card, float(y[S_HRT_CARD]))
        peak_kim1 = max(peak_kim1, float(y[S_KID_KIM1]))
        peak_gi = max(peak_gi, float(y[S_GI_TOX]))
        peak_cns = max(peak_cns, float(y[S_CNS_TOX]))
        peak_tsh = max(peak_tsh, float(y[S_END_TSH]))
        peak_ppe = max(peak_ppe, float(y[S_SKN_PPE]))
        peak_lip = max(peak_lip, float(y[S_PAN_LIP]))
        peak_ck = max(peak_ck, float(y[S_MUS_CK]))
        min_egfr = min(min_egfr, float(y[S_KID_EGFR]))
        min_anc = min(min_anc, float(y[S_TOX_ANC]))
        min_plt = min(min_plt, float(y[S_BM_PLT]))
        min_hgb = min(min_hgb, float(y[S_BM_HGB]))
        min_ft4 = min(min_ft4, float(y[S_END_FT4]))
        min_cort = min(min_cort, float(y[S_ADR_CORT]))

        grades = _ctcae_grades_snapshot(y)
        day_max_g = max(grades.values())
        max_grade_seen = max(max_grade_seen, day_max_g)

        if steroid_level > 0.0:
            steroid_days += 1

        # Closed-loop CTCAE v5.0 surveillance & rescue
        if protocol_managed and not discontinued:
            # 1. Antihypertensive supportive care (realistic partial CCB/ACEi response ~-14 mmHg)
            if grades["heart_htn"] >= 2 and antihtn_mmhg == 0.0:
                antihtn_mmhg = 14.0
                antihtn_day = day + 1
                events.append({
                    "day": day + 1, "organ": "heart_htn", "grade": grades["heart_htn"],
                    "trigger": f"SBP={y[S_TOX_SBP]:.1f} mmHg", "action": "START_ANTIHTN_RESCUE(-14mmHg)",
                    "dose_before": curr_da, "dose_after": curr_da,
                })

            # 2. Fatal / Hy's Law / Gr 4 stopping rule
            hys_now = (float(y[S_TOX_ALT]) >= 120.0 and float(y[S_LIV_BILI]) >= 2.4)
            severe_g3 = max(grades["liver"], grades["lungs"], grades["gi"], grades["skin"], grades["cns"]) >= 3
            if severe_g3:
                persist_g3_days += 1
            else:
                persist_g3_days = 0

            if hys_now or max(grades["liver"], grades["lungs"], grades["gi"], grades["skin"]) >= 4 or persist_g3_days > 14:
                discontinued = True
                discontinue_day = day + 1
                steroid_level = 1.0 if (grades["lungs"] >= 2 or grades["liver"] >= 2 or grades["gi"] >= 2) else steroid_level
                reason = "HYS_LAW" if hys_now else ("PERSIST_GR3_14D" if persist_g3_days > 14 else "GR4_DLT")
                events.append({
                    "day": day + 1, "organ": max(grades, key=grades.get), "grade": day_max_g,
                    "trigger": reason, "action": "PERMANENT_DISCONTINUE",
                    "dose_before": curr_da, "dose_after": 0.0,
                })
            else:
                # Match real-world oncology protocol (CM9ER / FDA NDA 203756):
                # Gr 2 PPE is managed topically; hold drug on Gr 3+ PPE or Gr 2+ visceral/QT tox.
                need_hold = (
                    grades["liver"] >= 2 or grades["lungs"] >= 2 or grades["gi"] >= 2
                    or grades["skin"] >= 3 or grades["cns"] >= 2 or grades["heart_qt"] >= 2
                )
                need_steroid = (grades["lungs"] >= 2 or grades["liver"] >= 3 or grades["gi"] >= 2 or grades["cns"] >= 2)
                if need_hold and not holding_a:
                    holding_a = True
                    holding_b = (grades["lungs"] >= 2 or grades["liver"] >= 2 or grades["gi"] >= 2 or grades["cns"] >= 2)
                    n_holds += 1
                    worst = max(["liver", "lungs", "gi", "skin", "cns", "heart_qt"], key=lambda k: grades[k])
                    if need_steroid:
                        steroid_level = 1.0
                    events.append({
                        "day": day + 1, "organ": worst, "grade": grades[worst],
                        "trigger": f"Gr{grades[worst]} {worst}",
                        "action": "DOSE_HOLD+STEROID_RESCUE" if need_steroid else "DOSE_HOLD",
                        "dose_before": curr_da, "dose_after": 0.0,
                    })
                elif holding_a:
                    recovered = (
                        float(y[S_TOX_ALT]) < 72.0 and float(y[S_TOX_PNEU]) < 1.25
                        and float(y[S_GI_TOX]) < 1.35 and float(y[S_SKN_PPE]) < 1.65
                        and float(y[S_CNS_TOX]) < 1.0 and float(y[S_HRT_QTCF]) < 15.0
                    )
                    if recovered:
                        holding_a = False
                        holding_b = False
                        if lvl_idx < len(dose_levels) - 1:
                            lvl_idx += 1
                            n_reductions += 1
                        steroid_level = max(0.0, steroid_level - 0.5)
                        events.append({
                            "day": day + 1, "organ": "multi", "grade": day_max_g,
                            "trigger": "TOX_RECOVERY", "action": "RECHALLENGE_REDUCED_DOSE",
                            "dose_before": 0.0, "dose_after": dose_levels[lvl_idx],
                        })
                elif steroid_level > 0.0 and day_max_g <= 1:
                    steroid_level = max(0.0, steroid_level - 0.08)

        if ts is not None and ((day + 1) % 3 == 0 or day == days - 1):
            ts["day"].append(day + 1)
            ts["dose_a"].append(round(curr_da, 1))
            ts["V_tum"].append(round(v_tot, 2))
            ts["ALT"].append(round(float(y[S_TOX_ALT]), 1))
            ts["BILI"].append(round(float(y[S_LIV_BILI]), 2))
            ts["PNEU"].append(round(float(y[S_TOX_PNEU]), 2))
            ts["SBP"].append(round(float(y[S_TOX_SBP]), 1))
            ts["QTcF"].append(round(float(y[S_HRT_QTCF]), 1))
            ts["GI"].append(round(float(y[S_GI_TOX]), 2))
            ts["KIM1"].append(round(float(y[S_KID_KIM1]), 2))
            ts["eGFR"].append(round(float(y[S_KID_EGFR]), 3))
            ts["TSH"].append(round(float(y[S_END_TSH]), 2))
            ts["PPE"].append(round(float(y[S_SKN_PPE]), 2))
            ts["LIP"].append(round(float(y[S_PAN_LIP]), 2))
            ts["CORT"].append(round(float(y[S_ADR_CORT]), 3))
            ts["CK"].append(round(float(y[S_MUS_CK]), 2))
            ts["CNS"].append(round(float(y[S_CNS_TOX]), 2))
            ts["ANC"].append(round(float(y[S_TOX_ANC]), 2))
            ts["steroid"].append(round(steroid_level, 2))

    d_ratio = (np.array(v_hist) / max(1e-6, v0_cm3)) ** (1.0 / 3.0)
    end_dd = float(100.0 * (d_ratio[-1] - 1.0))
    is_orr = bool(float(100.0 * (np.min(d_ratio[min(14, len(d_ratio) - 1):]) - 1.0)) <= -30.0)
    drift_a = (abs(float(np.sum(y[0:17])) - cum_a) / cum_a) if cum_a > 0 else 0.0
    drift_b = (abs(float(np.sum(y[19:28])) - cum_b) / cum_b) if cum_b > 0 else 0.0
    hys_law = bool(peak_alt >= 120.0 and peak_bili >= 2.4)

    out: Dict[str, Any] = {
        "label": label,
        "protocol_managed": protocol_managed,
        "end_d_change_pct": round(end_dd, 2),
        "is_ORR": is_orr,
        "rdi_drug_a_pct": round(100.0 * actual_a / max(1e-6, planned_a), 1),
        "rdi_drug_b_pct": round(100.0 * actual_b / max(1e-6, planned_b), 1),
        "n_holds": n_holds,
        "n_reductions": n_reductions,
        "discontinued": discontinued,
        "discontinue_day": discontinue_day,
        "steroid_days": steroid_days,
        "antihtn_started_day": antihtn_day,
        "max_ctcae_grade": max_grade_seen,
        "n_safety_events": len(events),
        "events": events[:24],
        "drug_a_drift": float(f"{drift_a:.3e}"),
        "drug_b_drift": float(f"{drift_b:.3e}"),
        "hys_law_dili_flag": hys_law,
        "organs_12": {
            "liver": {"peak_ALT": round(peak_alt, 1), "peak_BILI": round(peak_bili, 2), "hys_law": hys_law, "flag": bool(peak_alt >= 200.0 or hys_law)},
            "kidneys": {"min_eGFR": round(min_egfr, 3), "peak_KIM1": round(peak_kim1, 2), "flag": bool(peak_kim1 >= 3.0)},
            "lungs": {"peak_PNEU": round(peak_pneu, 2), "fvc_mL_yr": round((float(y[S_LUNG_FVC]) - fvc0_ml) * (365.0 / days), 1), "flag": bool(peak_pneu >= 2.2)},
            "heart": {"peak_SBP": round(peak_sbp, 1), "peak_dQTcF": round(peak_qtcf, 1), "peak_CARD": round(peak_card, 2), "flag": bool(peak_sbp >= 160.0 or peak_qtcf >= 20.0 or peak_card >= 2.5)},
            "bone_marrow": {"nadir_ANC": round(min_anc, 2), "nadir_PLT": round(min_plt, 1), "nadir_HGB": round(min_hgb, 2), "flag": bool(min_anc < 1.0 or min_plt < 50.0 or min_hgb < 8.0)},
            "gastrointestinal": {"peak_GI_TOX": round(peak_gi, 2), "flag": bool(peak_gi >= 2.5)},
            "cns": {"peak_CNS_TOX": round(peak_cns, 2), "flag": bool(peak_cns >= 2.2)},
            "thyroid": {"peak_TSH": round(peak_tsh, 2), "nadir_fT4": round(min_ft4, 2), "flag": bool(peak_tsh >= 10.0 or min_ft4 < 10.0)},
            "skin": {"peak_PPE": round(peak_ppe, 2), "flag": bool(peak_ppe >= 2.5)},
            "pancreas": {"peak_LIP": round(peak_lip, 2), "flag": bool(peak_lip >= 3.0)},
            "adrenal": {"nadir_CORT": round(min_cort, 3), "flag": bool(min_cort < 0.55)},
            "skeletal_muscle": {"peak_CK": round(peak_ck, 2), "flag": bool(peak_ck >= 5.0)},
        },
        "flags_flat": {
            "ORR": is_orr,
            "Gr3_ALT": bool(peak_alt >= 200.0),
            "Hys_Law": hys_law,
            "Gr3_HTN": bool(peak_sbp >= 160.0),
            "QTcF_20ms": bool(peak_qtcf >= 20.0),
            "Gr3_PNEU": bool(peak_pneu >= 2.2),
            "Gr3_GI": bool(peak_gi >= 2.5),
            "Gr3_PPE": bool(peak_ppe >= 2.5),
            "Gr3_AKI": bool(peak_kim1 >= 3.0),
            "Gr3_CNS": bool(peak_cns >= 2.2),
            "Thyroid_overt": bool(peak_tsh >= 10.0 or min_ft4 < 10.0),
            "Pancreas_Lip_Gr3": bool(peak_lip >= 3.0),
            "Adrenal_Low": bool(min_cort < 0.55),
            "Muscle_CK_Gr3": bool(peak_ck >= 5.0),
            "Discontinued": discontinued,
            "Any_Hold": bool(n_holds > 0),
        },
    }
    if ts is not None:
        out["timeseries"] = ts
    return out


def build_virtual_human_archetypes() -> List[Dict[str, Any]]:
    """12 clinically distinct synthetic 'Real Person' archetypes for sandbox stress testing."""
    return [
        {"id": "VH01_reference", "name": "Reference Adult (70 kg, EM)", "bio": "55y, 70 kg, eGFR 95, SBP 124, CYP3A4 EM", "dose_a": 80.0, "dose_b": 3.0,
         "cov": _make_cov(bw=70, sbp0=124, cyp3a4=1.0, renal_rel=1.0)},
        {"id": "VH02_elderly_fragile", "name": "Elderly Fragile (78y, 54 kg)", "bio": "78y, 54 kg, eGFR 50, SBP 142, low reserve", "dose_a": 80.0, "dose_b": 3.0,
         "cov": _make_cov(bw=54, sbp0=142, cyp3a4=0.78, renal_rel=0.55, bm_res=0.82, il6=10.5, k2_scale=0.92)},
        {"id": "VH03_ckd_stage4", "name": "Severe CKD Stage 4", "bio": "66y, 72 kg, eGFR 28, auto-dose vs unadjusted", "dose_a": 80.0, "dose_b": 3.0,
         "cov": _make_cov(bw=72, sbp0=138, renal_rel=0.30, r_bp=0.90, il6=9.5)},
        {"id": "VH04_hepatic_cpb", "name": "Child-Pugh B Hepatic", "bio": "62y, 68 kg, CYP3A4 0.45x, R_bp 1.25", "dose_a": 80.0, "dose_b": 3.0,
         "cov": _make_cov(bw=68, cyp3a4=0.45, r_bp=1.25, sbp0=120, il6=14.0)},
        {"id": "VH05_ild_fibrosis", "name": "ILD / Pulmonary Fibrosis", "bio": "69y, 65 kg, low E_ALV, high TGF-beta", "dose_a": 80.0, "dose_b": 3.0,
         "cov": _make_cov(bw=65, is_ild=True, sbp0=128, il6=13.0)},
        {"id": "VH06_ddi_ketoconazole", "name": "Strong CYP3A4 Inhibitor DDI", "bio": "Ketoconazole-class (I_3A4=0.85)", "dose_a": 80.0, "dose_b": 3.0,
         "cov": _make_cov(bw=70, i_3a4=0.85, sbp0=126)},
        {"id": "VH07_ddi_rifampin", "name": "Strong CYP3A4 Inducer DDI", "bio": "Rifampin-class (IND_3A4=4.0)", "dose_a": 80.0, "dose_b": 3.0,
         "cov": _make_cov(bw=70, ind_3a4=4.0, sbp0=126)},
        {"id": "VH08_htn_cyp2d6_pm", "name": "Hypertensive + CYP2D6 PM", "bio": "SBP 148, CYP2D6 AS=0.0, QT sens 1.25x", "dose_a": 80.0, "dose_b": 3.0,
         "cov": _make_cov(bw=88, sbp0=148, cyp2d6=0.0, qt_sens=1.25)},
        {"id": "VH09_high_tmb_irae", "name": "High-TMB Inflamed Responder", "bio": "k2=1.55x, brisk IFN-g surge & irAE risk", "dose_a": 80.0, "dose_b": 3.0,
         "cov": _make_cov(bw=74, sbp0=122, k2_scale=1.55, gi_sens=1.35, il6=8.0)},
        {"id": "VH10_ada_clearer", "name": "ADA-Positive Fast IgG Clearer", "bio": "Immunogenic biologic clearance (+1.8x)", "dose_a": 80.0, "dose_b": 3.0,
         "cov": _make_cov(bw=70, sbp0=126, ada_susc=1.0, ada_cl=1.8)},
        {"id": "VH11_overdose_3x", "name": "Extreme 3x Overdose (240 mg)", "bio": "Safety ceiling stress: ALT/BILI/QT/HTN", "dose_a": 240.0, "dose_b": 3.0,
         "cov": _make_cov(bw=70, sbp0=130)},
        {"id": "VH12_overdose_5x_fragile", "name": "Extreme 5x Overdose + Fragile", "bio": "400 mg on 60 kg impaired liver/kidney", "dose_a": 400.0, "dose_b": 3.0,
         "cov": _make_cov(bw=60, sbp0=136, cyp3a4=0.70, renal_rel=0.65)},
    ]


def build_sandbox_cohort_covs(n: int = 60, seed: int = 20261228) -> List[Dict[str, float]]:
    """NHANES-class adult variability synthetic cohort (zero hardcoded flat SBP)."""
    rng = np.random.default_rng(seed)
    covs: List[Dict[str, float]] = []
    for _ in range(n):
        bw = float(np.clip(rng.normal(74.0, 14.0), 46.0, 125.0))
        cyp3a4 = float(np.clip(rng.lognormal(0.0, 0.28), 0.35, 2.0))
        cyp2d6 = float(rng.choice([0.0, 0.5, 1.0, 1.5, 2.0], p=[0.07, 0.12, 0.45, 0.28, 0.08]))
        sbp0 = float(np.clip(rng.normal(126.0, 13.0), 98.0, 158.0))
        renal = float(np.clip(rng.normal(0.92, 0.18), 0.35, 1.20))
        il6 = float(np.clip(rng.lognormal(math.log(6.5), 0.40), 2.5, 25.0))
        k2 = float(np.clip(rng.lognormal(0.0, 0.28), 0.45, 1.85))
        r_bp = float(np.clip(rng.normal(1.0, 0.12), 0.70, 1.35))
        gi_s = float(np.clip(rng.lognormal(0.0, 0.22), 0.65, 1.70))
        qt_s = float(np.clip(rng.normal(1.0, 0.18), 0.70, 1.55))
        ada_s = 1.0 if rng.random() < 0.20 else 0.0
        covs.append(_make_cov(
            bw=bw, cyp3a4=cyp3a4, cyp2d6=cyp2d6, renal_rel=renal, sbp0=sbp0,
            il6=il6, k2_scale=k2, r_bp=r_bp, gi_sens=gi_s, qt_sens=qt_s,
            ada_susc=ada_s, ada_cl=(1.2 if ada_s > 0.5 else 0.0),
        ))
    return covs


def summarize_sandbox_cohort(results: List[Dict[str, Any]]) -> Dict[str, Any]:
    n = len(results)
    keys = [
        "ORR", "Gr3_ALT", "Hys_Law", "Gr3_HTN", "QTcF_20ms", "Gr3_PNEU",
        "Gr3_GI", "Gr3_PPE", "Gr3_AKI", "Gr3_CNS", "Thyroid_overt",
        "Pancreas_Lip_Gr3", "Adrenal_Low", "Muscle_CK_Gr3", "Discontinued", "Any_Hold",
    ]
    summary: Dict[str, Any] = {
        "n": n,
        "mean_rdi_a_pct": round(float(np.mean([r["rdi_drug_a_pct"] for r in results])), 1),
        "mean_rdi_b_pct": round(float(np.mean([r["rdi_drug_b_pct"] for r in results])), 1),
        "median_dD_pct": round(float(np.median([r["end_d_change_pct"] for r in results])), 2),
        "max_drug_a_drift": max(r["drug_a_drift"] for r in results),
        "max_drug_b_drift": max(r["drug_b_drift"] for r in results),
    }
    for k in keys:
        cnt = sum(1 for r in results if r["flags_flat"][k])
        summary[k] = wilson_ci_95(cnt, n)
    return summary


def evaluate_dual_trial_oos(summary_unmanaged: Dict[str, Any], summary_managed: Dict[str, Any]) -> Dict[str, Any]:
    """Compare both unmanaged and safety-sandbox cohorts against CM9ER & KEYNOTE-426."""
    ep_map = [
        ("ORR_pct", "ORR"),
        ("Gr3_HTN_pct", "Gr3_HTN"),
        ("Gr3_ALT_pct", "Gr3_ALT"),
        ("Gr3_GI_pct", "Gr3_GI"),
        ("Gr3_PPE_pct", "Gr3_PPE"),
        ("Gr3_PNEU_pct", "Gr3_PNEU"),
    ]
    rows = []
    for trial_name, anchors in DUAL_TRIAL_BENCHMARKS.items():
        for anc_key, sim_key in ep_map:
            obs = anchors[anc_key]
            u_w = summary_unmanaged[sim_key]
            m_w = summary_managed[sim_key]
            u_fe = (u_w["rate_pct"] / obs) if (obs > 0 and u_w["rate_pct"] > 0) else None
            m_fe = (m_w["rate_pct"] / obs) if (obs > 0 and m_w["rate_pct"] > 0) else None
            rows.append({
                "trial": trial_name,
                "endpoint": sim_key,
                "observed_pct": obs,
                "unmanaged_pct": u_w["rate_pct"],
                "unmanaged_ci95": [u_w["ci95_low_pct"], u_w["ci95_high_pct"]],
                "managed_pct": m_w["rate_pct"],
                "managed_ci95": [m_w["ci95_low_pct"], m_w["ci95_high_pct"]],
                "ci_covers_obs_managed": bool(m_w["ci95_low_pct"] <= obs <= m_w["ci95_high_pct"]),
                "fold_err_unmanaged": round(max(u_fe, 1.0 / u_fe), 2) if u_fe else None,
                "fold_err_managed": round(max(m_fe, 1.0 / m_fe), 2) if m_fe else None,
            })
    return {
        "rows": rows,
        "honest_note": (
            "KEYNOTE-426 (axi+pembro) is an INDEPENDENT class anchor never used to calibrate OX-X2. "
            "No parameters were retuned; differences expose where antihypertensive/dose-hold protocols "
            "improve realism vs where structural toxicity slopes remain conservative or over-sensitive."
        ),
    }


def run_10k_population_pk_safety_mc(
    drug: v31.DrugCandidateProfile = v33.DRUG_CANDIDATE_ONCOVEX_X2,
    n: int = 10_000,
    seed: int = 20261226,
) -> Dict[str, Any]:
    """
    High-power vectorized 10,000-virtual-human steady-state analytical PK/DDI/safety
    sandbox (Rowland & Tozer well-stirred clearance + R_bp + CYP phenotyping + Hill
    SBP/ALT/QTcF). Finishes in < 0.5 s for interactive quantile exploration.
    """
    rng = np.random.default_rng(seed)
    bw = np.clip(rng.normal(74.0, 15.0, n), 45.0, 130.0)
    cyp3a4 = np.clip(rng.lognormal(0.0, 0.30, n), 0.25, 2.5)
    cyp2d6 = rng.choice([0.0, 0.5, 1.0, 1.5, 2.0], size=n, p=[0.07, 0.12, 0.45, 0.28, 0.08])
    renal = np.clip(rng.normal(0.92, 0.20, n), 0.20, 1.25)
    r_bp = np.clip(rng.normal(1.0, 0.14, n), 0.65, 1.50)
    sbp0 = np.clip(rng.normal(126.0, 13.0, n), 95.0, 165.0)
    qt_sens = np.clip(rng.normal(1.0, 0.18, n), 0.65, 1.65)
    # Mix of real-world CYP3A4 DDI states: 82% none, 10% moderate/strong inh, 8% inducer
    ddi_state = rng.choice([0, 1, 2], size=n, p=[0.82, 0.10, 0.08])
    i_3a4 = np.where(ddi_state == 1, rng.uniform(0.35, 0.85, n), 0.0)
    ind_3a4 = np.where(ddi_state == 2, rng.uniform(1.8, 4.0, n), 1.0)

    # Analytical Rowland & Tozer hepatic extraction + clearance (plasma-referenced)
    q_h = 90.0 * (bw / 70.0) ** 0.75
    bw_cl = (bw / 70.0) ** 0.75
    cl_int_eff = (
        drug.CL_tot_NM_int * drug.fm_3A4 * bw_cl * cyp3a4 * (1.0 - i_3a4) * ind_3a4
        + drug.CL_tot_NM_int * drug.fm_2D6 * bw_cl * cyp2d6
    )
    fu_b = drug.fu_A / r_bp
    e_h = (fu_b * cl_int_eff) / (q_h + fu_b * cl_int_eff)
    f_h = 1.0 - e_h
    e_gut = np.clip(drug.E_gut_base * cyp3a4 * (1.0 - i_3a4) * ind_3a4, 0.0, 0.95)
    cl_ren = drug.CL_tot_NM_int * drug.fm_ren_ugt * bw_cl * (0.65 * renal + 0.35)
    cl_tot_b = q_h * e_h + fu_b * cl_ren
    dose_umol_d = (80.0 * 1000.0) / drug.MW_A
    # Steady-state unbound avg concentration proxy (nM), scaled to nominal reference = ~90 nM
    cu_raw = 1000.0 * (0.86 * (1.0 - e_gut) * f_h * dose_umol_d / 24.0) * fu_b / np.maximum(0.5, cl_tot_b)
    ref_scale = 90.0 / float(np.median(cu_raw))
    cu_u_nM = cu_raw * ref_scale

    # Unmanaged safety outcomes
    sbp_u = np.minimum(230.0, sbp0 + 36.0 * cu_u_nM / (45.0 + cu_u_nM) + 0.055 * np.maximum(0.0, cu_u_nM - 120.0))
    alt_u = 24.0 * np.minimum(120.0, 1.0 + 7.0 * (cu_u_nM ** 2) / (drug.EC50_ALT_nM ** 2 + cu_u_nM ** 2))
    qt_u = np.minimum(85.0, qt_sens * (18.5 * cu_u_nM / (52.0 + cu_u_nM) + 0.075 * np.maximum(0.0, cu_u_nM - 120.0)))

    # Sandbox protocol-managed (auto-CKD/DDI dose reduction + antihypertensive -14 mmHg when SBP >= 145)
    dose_mult = np.where(renal < 0.45, 0.65, 1.0) * np.where(i_3a4 > 0.5, 0.50, 1.0)
    cu_m_nM = cu_u_nM * dose_mult
    sbp_pre = np.minimum(230.0, sbp0 + 36.0 * cu_m_nM / (45.0 + cu_m_nM) + 0.055 * np.maximum(0.0, cu_m_nM - 120.0))
    sbp_m = np.where(sbp_pre >= 145.0, np.maximum(95.0, sbp_pre - 14.0), sbp_pre)
    alt_m = 24.0 * np.minimum(120.0, 1.0 + 7.0 * (cu_m_nM ** 2) / (drug.EC50_ALT_nM ** 2 + cu_m_nM ** 2))
    qt_m = np.minimum(85.0, qt_sens * (18.5 * cu_m_nM / (52.0 + cu_m_nM) + 0.075 * np.maximum(0.0, cu_m_nM - 120.0)))

    # Histogram bins for Tab 16 visualization (20 bins)
    def make_hist(arr: np.ndarray, lo: float, hi: float, bins: int = 18) -> Dict[str, Any]:
        counts, edges = np.histogram(np.clip(arr, lo, hi), bins=bins, range=(lo, hi))
        centers = [round(float(0.5 * (edges[i] + edges[i + 1])), 1) for i in range(bins)]
        return {"centers": centers, "counts": [int(c) for c in counts]}

    def qstats(arr: np.ndarray) -> Dict[str, float]:
        qs = np.percentile(arr, [5, 25, 50, 75, 95, 99])
        return {k: round(float(v), 2) for k, v in zip(("p5", "p25", "p50", "p75", "p95", "p99"), qs)}

    return {
        "n_virtual_humans": n,
        "drug": drug.name,
        "seed": seed,
        "exposure_cu_nM": {
            "unmanaged_quantiles": qstats(cu_u_nM),
            "managed_quantiles": qstats(cu_m_nM),
            "hist_unmanaged": make_hist(cu_u_nM, 0.0, 320.0, 16),
            "hist_managed": make_hist(cu_m_nM, 0.0, 320.0, 16),
        },
        "sbp_mmHg": {
            "unmanaged_quantiles": qstats(sbp_u),
            "managed_quantiles": qstats(sbp_m),
            "hist_unmanaged": make_hist(sbp_u, 110.0, 200.0, 18),
            "hist_managed": make_hist(sbp_m, 110.0, 200.0, 18),
        },
        "rates_unmanaged": {
            "Gr3_HTN_160": wilson_ci_95(int(np.sum(sbp_u >= 160.0)), n),
            "Gr3_ALT_200": wilson_ci_95(int(np.sum(alt_u >= 200.0)), n),
            "QTcF_20ms": wilson_ci_95(int(np.sum(qt_u >= 20.0)), n),
            "Extreme_Cu_gt_2x": wilson_ci_95(int(np.sum(cu_u_nM >= 180.0)), n),
        },
        "rates_managed": {
            "Gr3_HTN_160": wilson_ci_95(int(np.sum(sbp_m >= 160.0)), n),
            "Gr3_ALT_200": wilson_ci_95(int(np.sum(alt_m >= 200.0)), n),
            "QTcF_20ms": wilson_ci_95(int(np.sum(qt_m >= 20.0)), n),
            "Extreme_Cu_gt_2x": wilson_ci_95(int(np.sum(cu_m_nM >= 180.0)), n),
        },
        "analytical_constants": {
            "MW_A": float(drug.MW_A),
            "fu_A": float(drug.fu_A),
            "fm_3A4": float(drug.fm_3A4),
            "fm_2D6": float(drug.fm_2D6),
            "fm_ren_ugt": float(drug.fm_ren_ugt),
            "CL_tot_NM_int": float(drug.CL_tot_NM_int),
            "E_gut_base": float(drug.E_gut_base),
            "EC50_ALT_nM": float(drug.EC50_ALT_nM),
            "ref_scale_cu": round(ref_scale, 4),
        },
        "note": (
            "Analytical steady-state population screen (N=10,000) complements the full "
            "66-state 12-organ ODE simulations; assumes well-stirred clearance and Hill Emax "
            "surrogates. Research sandbox only — NOT clinical dosing guidance."
        ),
    }
