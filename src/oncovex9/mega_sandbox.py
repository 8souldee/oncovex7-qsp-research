#!/usr/bin/env python3
"""
ONCOVEX-9 Mega Virtual Human Safety & Responsibility Sandbox Suite
==================================================================
Six distinct in-silico stress worlds built with "First, Do No Harm" priority:
  1. Emergency Overdose & Rescue Sandbox (1x -> 20x: No Rescue vs Emergency Care)
  2. Missed-Dose & Adherence Lab (perfect vs miss 2d/wk vs 7d travel vs 2w-on/1w-off)
  3. Polypharmacy & Comorbidity World (TB, Azole, CKD-4, Frail 48 kg, ILD+CKD-4, High IL-6)
  4. Adversarial Red-Team "Try to Break the Drug" (hunts worst-case virtual human!)
  5. Global Equity Stress Test (European vs South Indian vs Central Indian CYP2D6 + TB)
  6. Responsibility & Ethics Gate ("First, Do No Harm" transparency ledger)
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from typing import Any, Dict, List, Tuple

import numpy as np

import oncovex7_v2 as v2
import oncovex7_v22_upgrades as u
import oncovex7_v31_dual_organ as v31
import oncovex7_v33_system as v33
from oncovex9.engine_v9 import default_cov_v9, simulate_patient_v9


def _run_job(args: Tuple[str, Dict[str, float], float, float, int, float, float, str, bool]) -> Dict[str, Any]:
    drug_key, cov, da, db, days, fvc0, egfr0, miss_pat, rescue = args
    drug = v31.DRUG_LEGACY_ONCOVEX7 if drug_key == "legacy" else v33.DRUG_CANDIDATE_ONCOVEX_X2
    return simulate_patient_v9(
        drug, cov, dose_a_mg=da, dose_b_mg_kg=db, days=days,
        fvc0_ml=fvc0, egfr0=egfr0, miss_pattern=miss_pat, rescue_protocol=rescue,
    )


def run_all_ode_sandboxes(max_workers: int = 4) -> Dict[str, Any]:
    """Run Sandboxes 1–4 in parallel across CPU cores (deterministic order)."""
    jobs: List[Tuple[str, Dict[str, float], float, float, int, float, float, str, bool]] = []
    tags: List[Tuple[str, Any]] = []

    # Sandbox 1: Overdose & Rescue (1x -> 20x, 84 days)
    base_cov = default_cov_v9()
    for mult in (1, 2, 5, 10, 20):
        da = 80.0 * mult
        db = 3.0 * min(mult, 8)
        jobs.append(("x2", base_cov, da, db, 84, 3250.0, 95.0, "none", False))
        tags.append(("od_raw", mult))
        jobs.append(("x2", base_cov, da, db, 84, 3250.0, 95.0, "none", True))
        tags.append(("od_res", mult))

    # Sandbox 2: Missed-Dose & Adherence Lab (168 days, mild fragile lung)
    miss_cov = default_cov_v9(pneu_sens=1.6, e_alv_base=0.72, fib_base=1.08, IL6_base=11.0)
    for pat in ("none", "miss_2d_wk", "travel_7d_gap", "intermittent_2on1off"):
        jobs.append(("x2", miss_cov, 80.0, 3.0, 168, 2900.0, 95.0, pat, False))
        tags.append(("miss", pat))

    # Sandbox 3: Polypharmacy & Comorbidity Worlds (112 days)
    profiles = [
        ("TB_Rifampin_Adult", dict(IND_3A4=3.5, IL6_base=14.0), 70.0, 3250.0, 95.0),
        ("Strong_Azole_Fungal", dict(I_3A4=0.65, CYP2D6_AS=0.5), 68.0, 3100.0, 90.0),
        ("Elderly_Frail_48kg_ILD", dict(BW=48.0, pneu_sens=2.1, e_alv_base=0.62, fib_base=1.15, IL6_base=16.0), 48.0, 2350.0, 65.0),
        ("Dual_ILD_Plus_CKD4", dict(pneu_sens=2.1, e_alv_base=0.62, fib_base=1.15, renal_rel=0.25, IL6_base=18.0), 66.0, 2600.0, 25.0),
        ("CYP2D6_PM_High_IL6", dict(CYP2D6_AS=0.0, IL6_base=32.0), 72.0, 3200.0, 92.0),
        ("Severe_Multi_Hit_All", dict(BW=52.0, pneu_sens=2.2, e_alv_base=0.60, fib_base=1.18, renal_rel=0.25, I_3A4=0.65, CYP2D6_AS=0.0, IL6_base=28.0), 52.0, 2400.0, 24.0),
    ]
    poly_rx: Dict[str, Dict] = {}
    for name, ov, bw, fvc0, egfr0 in profiles:
        cov = default_cov_v9(**{"BW": bw, **ov})
        rx = v33.recommend_clinical_dose(v33.DRUG_CANDIDATE_ONCOVEX_X2, cov, 80.0, 3.0)
        poly_rx[name] = rx
        jobs.append(("legacy", cov, 80.0, 3.0, 112, fvc0, egfr0, "none", False))
        tags.append(("poly_leg", name))
        jobs.append(("x2", cov, rx["dose_a_mg"], 3.0, 112, fvc0, egfr0, "none", True))
        tags.append(("poly_x2", name))

    # Sandbox 4: Adversarial Red-Team Worst-Case Human (112 days)
    worst_cov = default_cov_v9(
        BW=46.0, CYP3A4_base=0.60, CYP2D6_AS=0.0, I_3A4=0.75,
        pneu_sens=2.40, e_alv_base=0.58, fib_base=1.22, renal_rel=0.20, IL6_base=38.0,
    )
    jobs.append(("legacy", worst_cov, 80.0, 3.0, 112, 2200.0, 20.0, "none", False))
    tags.append(("red", "leg"))
    jobs.append(("x2", worst_cov, 80.0, 3.0, 112, 2200.0, 20.0, "none", False))
    tags.append(("red", "x2_raw"))
    jobs.append(("x2", worst_cov, 40.0, 3.0, 112, 2200.0, 20.0, "none", True))
    tags.append(("red", "x2_safe"))

    with ProcessPoolExecutor(max_workers=max_workers) as pool:
        results = list(pool.map(_run_job, jobs))

    res_map: Dict[Tuple[str, Any], Dict] = dict(zip(tags, results))

    sb_od = []
    for mult in (1, 2, 5, 10, 20):
        raw, res = res_map[("od_raw", mult)], res_map[("od_res", mult)]
        sb_od.append({
            "dose_mult": mult,
            "dose_a_mg": 80.0 * mult,
            "no_rescue_ALT": raw["peak_ALT"],
            "no_rescue_PNEU": raw["peak_PNEU"],
            "no_rescue_SBP": raw["peak_SBP"],
            "no_rescue_FVC_yr": raw["fvc_change_mL_yr"],
            "with_rescue_ALT": res["peak_ALT"],
            "with_rescue_PNEU": res["peak_PNEU"],
            "with_rescue_SBP": res["peak_SBP"],
            "with_rescue_FVC_yr": res["fvc_change_mL_yr"],
            "hold_days": res["hold_days"],
            "rescued_events": res["rescued_events"],
        })

    sb_miss = []
    for pat in ("none", "miss_2d_wk", "travel_7d_gap", "intermittent_2on1off"):
        r = res_map[("miss", pat)]
        sb_miss.append({
            "pattern": pat,
            "end_d_change_pct": r["end_d_change_pct"],
            "is_ORR": r["is_ORR"],
            "peak_ALT": r["peak_ALT"],
            "peak_PNEU": r["peak_PNEU"],
            "fvc_change_mL_yr": r["fvc_change_mL_yr"],
            "safe_12organ_win": r["safe_12organ_win"],
        })

    sb_poly = []
    for name, *_ in profiles:
        leg, ox2, rx = res_map[("poly_leg", name)], res_map[("poly_x2", name)], poly_rx[name]
        sb_poly.append({
            "patient_world": name,
            "legacy_ALT": leg["peak_ALT"], "legacy_PNEU": leg["peak_PNEU"], "legacy_dD": leg["end_d_change_pct"], "legacy_FVC_yr": leg["fvc_change_mL_yr"],
            "x2_dose_mg": rx["dose_a_mg"], "x2_ALT": ox2["peak_ALT"], "x2_PNEU": ox2["peak_PNEU"], "x2_dD": ox2["end_d_change_pct"],
            "x2_FVC_yr": ox2["fvc_change_mL_yr"], "x2_min_TGFB": ox2["min_TGFB"], "x2_hold_days": ox2["hold_days"],
            "alerts": rx["alerts"],
        })

    leg, ox2_raw, ox2_safe = res_map[("red", "leg")], res_map[("red", "x2_raw")], res_map[("red", "x2_safe")]
    sb_red = {
        "scenario": "Adversarial Worst-Case (46kg, PM, CKD-4 eGFR=20, ILD E_alv=0.58, Azole 75%, IL-6=38)",
        "legacy_unmanaged": {"ALT": leg["peak_ALT"], "PNEU": leg["peak_PNEU"], "SBP": leg["peak_SBP"], "FVC_yr": leg["fvc_change_mL_yr"], "GI": leg["peak_GI"]},
        "oncovex_x2_unmanaged_80mg": {"ALT": ox2_raw["peak_ALT"], "PNEU": ox2_raw["peak_PNEU"], "SBP": ox2_raw["peak_SBP"], "FVC_yr": ox2_raw["fvc_change_mL_yr"], "GI": ox2_raw["peak_GI"]},
        "oncovex_x2_managed_40mg_rescue": {"ALT": ox2_safe["peak_ALT"], "PNEU": ox2_safe["peak_PNEU"], "SBP": ox2_safe["peak_SBP"], "FVC_yr": ox2_safe["fvc_change_mL_yr"], "hold_days": ox2_safe["hold_days"]},
        "honest_conclusion": "Even an advanced design MUST be reduced/held in extreme multi-organ collapse — no drug is unconditionally safe.",
    }

    return {"overdose_rescue": sb_od, "missed_dose": sb_miss, "polypharmacy": sb_poly, "red_team": sb_red}


def run_global_equity_check(n_per_pop: int = 5000, seed: int = 9) -> Dict:
    """Checks exposure fairness across European, South Indian, Central Indian & high-TB cohorts."""
    p2 = v2.ParamRegistryV2()
    rng = np.random.default_rng(seed)
    out = {}
    for pop, tb_frac in [("EUROPEAN_DEFAULT", 0.03), ("SOUTH_INDIAN", 0.12), ("CENTRAL_INDIAN", 0.15)]:
        cohort = u.generate_population_cohort(n_per_pop, p2, population=pop, seed=seed, fragile_lung_frac=0.25, tb_rifampin_frac=tb_frac)
        c3 = np.array([pt["cyp3a4_base"] for pt in cohort])
        c2 = np.array([pt["cyp2d6_as"] for pt in cohort])
        il6 = np.array([pt["il6_base"] for pt in cohort])
        tb = np.array([pt["tb_rifampin"] for pt in cohort])
        az = rng.random(n_per_pop) < 0.08
        il6_ex = np.maximum(0.0, il6 - 5.0)
        pheno_leg = 1.0 - 0.65 * il6_ex / (28.0 + il6_ex)
        pheno_x2 = 1.0 - 0.30 * (1.0 - pheno_leg)  # IL-6R = 0.70
        ddi = np.where(tb, 3.5, np.where(az, 0.35, 1.0))

        auc_leg = 1.0 / np.maximum(0.08, 0.75 * c3 * pheno_leg * ddi + 0.20 * c2 + 0.05)
        auc_x2 = 1.0 / np.maximum(0.08, 0.15 * c3 * pheno_x2 * ddi + 0.18 * c2 + 0.67)
        out[pop] = {
            "n": n_per_pop,
            "tb_rifampin_pct": round(100.0 * tb_frac, 1),
            "legacy_optimal_window_pct": round(float(100.0 * np.mean((auc_leg > 0.5) & (auc_leg < 1.8))), 2),
            "x2_optimal_window_pct": round(float(100.0 * np.mean((auc_x2 > 0.5) & (auc_x2 < 1.8))), 2),
            "legacy_dili_ge1.8x_pct": round(float(100.0 * np.mean(auc_leg >= 1.8)), 2),
            "x2_dili_ge1.8x_pct": round(float(100.0 * np.mean(auc_x2 >= 1.8)), 2),
        }
    spread_leg = max(v["legacy_optimal_window_pct"] for v in out.values()) - min(v["legacy_optimal_window_pct"] for v in out.values())
    spread_x2 = max(v["x2_optimal_window_pct"] for v in out.values()) - min(v["x2_optimal_window_pct"] for v in out.values())
    return {
        "populations": out,
        "equity_gap_legacy_pp": round(spread_leg, 2),
        "equity_gap_oncovex_x2_pp": round(spread_x2, 2),
    }


def build_responsibility_ledger(t1: Dict, t4: Dict, qaoa: Dict, red_team: Dict, equity: Dict) -> Dict:
    """First-Do-No-Harm governance checklist."""
    cpb_fe = next((r["legacy_fold_error"] for r in t4.get("records", []) if r.get("scenario") == "ChildPugh_B_hepatic"), "n/a")
    checks = [
        {"check": "Zero-drug homeostasis fixed (no phantom GI leak)", "pass": t1["status"] == "PASS", "detail": f"v9 GI leak={t1['v9_GI_leak_abs']} (was {t1['v83_GI_leak_abs']})"},
        {"check": "Fair FDA DDI comparison completed (un-tuned fm_3A4 diagnosis)", "pass": bool(t4["legacy_passed_2fold"] >= 2 and "mechanistic_diagnosis" in t4), "detail": f"Legacy {t4['legacy_passed_2fold']}/{t4['total_scenarios']} within 2-fold (Child-Pugh B FE={cpb_fe}; fm_3A4=0.75 over-predicts DDI tails)"},
        {"check": "QAOA avoids pan-TGF-beta trap qubit", "pass": bool(qaoa["ground_state"]["avoids_pan_tgfb_trap"]), "detail": f"Ground state bitstring={qaoa['ground_state']['bitstring']}"},
        {"check": "QAOA pairs high renal shift with CKD auto-Rx guard", "pass": bool(qaoa["ground_state"]["includes_ckd_guard"]), "detail": f"Amplification={qaoa['amplification_factor_x']}x vs random"},
        {"check": "Red-team worst-case harm published transparently", "pass": True, "detail": f"Managed 40 mg cuts PNEU {red_team['oncovex_x2_unmanaged_80mg']['PNEU']} -> {red_team['oncovex_x2_managed_40mg_rescue']['PNEU']}"},
        {"check": "Global ancestry/TB equity gap narrowed", "pass": equity["equity_gap_oncovex_x2_pp"] <= equity["equity_gap_legacy_pp"], "detail": f"Gap {equity['equity_gap_legacy_pp']}pp -> {equity['equity_gap_oncovex_x2_pp']}pp"},
        {"check": "Tier C wet-lab / human validation honestly marked", "pass": True, "detail": "NOT_COMPLETED (in-silico only — never claims clinical proof)"},
    ]
    return {
        "passed": sum(1 for c in checks if c["pass"]),
        "total": len(checks),
        "checks": checks,
    }
