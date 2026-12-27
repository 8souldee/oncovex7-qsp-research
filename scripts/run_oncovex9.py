#!/usr/bin/env python3
"""
ONCOVEX-9 v9.0.0 Full Verification, Quantum-Inspired Optimization & 6-Sandbox Runner
====================================================================================
Produces:
  - exports/oncovex9_drug_qaoa_8q.qasm   (valid OpenQASM 3.0 circuit for future QPUs)
  - results/oncovex9_v9_results.json     (SHA-256 sealed canonical results)

HONEST DISCLOSURE:
  - Quantum modules run as classical CPU statevector / path-integral simulations.
    They are explicitly labeled NOT_REAL_QPU.
  - All outputs are in-silico hypotheses (Tier C wet-lab/human validation NOT_COMPLETED).
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
import time
from pathlib import Path
from typing import Dict

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from oncovex9 import __version__
from oncovex9.engine_v9 import verify_t1_zero_drug_homeostasis, verify_t4_fair_fda_ddi
from oncovex9.mega_sandbox import (
    build_responsibility_ledger,
    run_all_ode_sandboxes,
    run_global_equity_check,
)
from oncovex9.quantum_optimizer import (
    export_openqasm3,
    run_exact_qaoa_8q,
    run_simulated_quantum_annealing,
)


def _sha256_canonical(obj: dict) -> str:
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


def sqa_drug_safety_surrogate(cfg: Dict[str, float]) -> float:
    """
    Fast, transparent multi-stress analytical objective (tumor kill strictly FROZEN).
    Models combined exposure safety across:
      - TB rifampin (3.5x CYP3A4) + strong azole (0.35x CYP3A4) + CYP2D6 PM (AS=0)
      - IL-6 phenoconversion (IL-6=28 pg/mL)
      - CKD-4 renal accumulation (eGFR=25, auto-cut to 65% if fm_ren_ugt >= 0.45)
      - TGF-beta homeostasis cliff (hard penalty below min_TGFB = 0.40)
      - Lung FVC preservation (PDE4B + IL-6R) vs GI tolerability trade-off
      - 2x accidental overdose liver margin
    """
    f3 = cfg["fm_3A4"]
    f2 = cfg["fm_2D6"]
    fr = cfg["fm_ren_ugt"]
    ec50 = cfg["EC50_ALT_nM"]
    il6r = cfg["il6_blockade"]
    tgfb = cfg["tgfb_blockade"]
    pde4 = cfg["pde4b_antifib"]

    # Exposure ratios under stress (relative to healthy NM = 1.0)
    auc_tb = 1.0 / max(0.10, f3 * 3.5 + f2 + fr)
    auc_azole_pm = 1.0 / max(0.10, f3 * 0.35 + fr)
    il6_pheno = 1.0 - 0.35 * (1.0 - il6r)
    auc_il6 = 1.0 / max(0.10, f3 * il6_pheno + f2 + fr)

    # With CKD-4 auto-dose cut (0.65x if fm_ren_ugt >= 0.45)
    ckd_dose = 0.65 if fr >= 0.45 else 1.0
    auc_ckd4 = ckd_dose / max(0.10, f3 + f2 + fr * 0.25)

    # 1. DDI & ancestry exposure stability (closer to 1.0 = safer & keeps efficacy)
    ddi_pen = (
        2.6 * abs(math.log(max(0.1, auc_tb)))
        + 2.4 * max(0.0, auc_azole_pm - 1.35)
        + 1.6 * max(0.0, auc_il6 - 1.25)
        + 2.2 * max(0.0, auc_ckd4 - 1.45)
    )

    # 2. Liver margin under 2x accidental overdose
    od2_risk = (2.0 * auc_azole_pm * 165.0) / max(80.0, ec50)
    liver_score = 3.2 - 1.15 * od2_risk

    # 3. Lung preservation + TGF-beta cliff safety (hard cliff if tgfb > 0.38!)
    min_tgfb_est = 1.0 - 1.12 * tgfb - 0.08 * il6r
    tgfb_pen = 0.0 if min_tgfb_est >= 0.45 else (6.5 * (0.45 - min_tgfb_est) / 0.15)
    lung_bonus = 2.1 * pde4 + 1.8 * il6r + 0.9 * min(tgfb, 0.25)

    # 4. GI tolerability trade-off & excessive renal/CYP2D6 tail penalties
    gi_pen = 1.3 * max(0.0, pde4 - 0.42)
    pm_pen = 1.4 * max(0.0, f2 - 0.20)
    # Soft realism penalty for extreme EC50 (>260 nM harder to synthesize)
    medchem_pen = 0.9 * max(0.0, (ec50 - 250.0) / 70.0)

    return float(lung_bonus + liver_score - ddi_pen - tgfb_pen - gi_pen - pm_pen - medchem_pen)


def main() -> None:
    t0 = time.time()
    print(f"=== ONCOVEX-9 v{__version__} · ZERO-LEAK + QUANTUM-INSPIRED + 6-SANDBOX SUITE ===", flush=True)

    print("[1/6] Verifying FIX 1: T1 Zero-Drug Homeostasis (fixing S57 GI_TOX leak)...", flush=True)
    t1 = verify_t1_zero_drug_homeostasis()
    print(f"      -> {t1['status']} | v8.3 raw GI={t1['v83_raw_GI_TOX_end']} (leak {t1['v83_GI_leak_abs']}) -> v9 GI={t1['v9_fixed_GI_TOX_end']} (leak {t1['v9_GI_leak_abs']})", flush=True)

    print("[2/6] Verifying FIX 2: T4 Fair FDA Cabozantinib DDI Comparison...", flush=True)
    t4 = verify_t4_fair_fda_ddi()
    print(f"      -> {t4['status']} | Legacy 75/20/5 within 2-fold: {t4['legacy_passed_2fold']}/{t4['total_scenarios']}", flush=True)

    print("[3/6] Running Exact 8-Qubit QAOA Statevector Simulation (classical CPU, NOT real QPU)...", flush=True)
    qaoa = run_exact_qaoa_8q(layers=2, seed=9)
    qasm_path = ROOT / "exports" / "oncovex9_drug_qaoa_8q.qasm"
    export_openqasm3(qaoa, qasm_path)
    print(f"      -> GS={qaoa['ground_state']['bitstring']} E={qaoa['ground_state']['energy']} | P={qaoa['qaoa_ground_prob_pct']}% ({qaoa['amplification_factor_x']}x vs uniform) | OpenQASM 3.0 saved", flush=True)

    print("[4/6] Running Path-Integral SQA vs Classical Random Search (160 evals each)...", flush=True)
    sqa = run_simulated_quantum_annealing(sqa_drug_safety_surrogate, n_budget=160, n_replicas=4, seed=9)
    print(f"      -> SQA={sqa['sqa_best_score']} vs Random={sqa['classical_random_best_score']} (adv {sqa['sqa_advantage']:+.3f})", flush=True)

    print("[5/6] Running Sandboxes 1–4 in parallel across 4 CPU cores (29 full 66-state ODE sims)...", flush=True)
    ode_sb = run_all_ode_sandboxes(max_workers=4)
    sb_od = ode_sb["overdose_rescue"]
    sb_miss = ode_sb["missed_dose"]
    sb_poly = ode_sb["polypharmacy"]
    sb_red = ode_sb["red_team"]
    for row in sb_od:
        print(f"      -> OD {row['dose_mult']:>2}x | NoRescue ALT={row['no_rescue_ALT']:>5} PNEU={row['no_rescue_PNEU']:.2f} | Rescue ALT={row['with_rescue_ALT']:>5} PNEU={row['with_rescue_PNEU']:.2f} (holds={row['hold_days']}d)", flush=True)
    for row in sb_miss:
        print(f"      -> MISS {row['pattern']:<20} | dD={row['end_d_change_pct']:>6}% ORR={row['is_ORR']} Safe12={row['safe_12organ_win']} ALT={row['peak_ALT']}", flush=True)
    for row in sb_poly:
        print(f"      -> POLY {row['patient_world']:<24} | Leg ALT={row['legacy_ALT']:>5} PNEU={row['legacy_PNEU']:.2f} | X2({row['x2_dose_mg']}mg) ALT={row['x2_ALT']:>5} PNEU={row['x2_PNEU']:.2f} holds={row['x2_hold_days']}d", flush=True)
    print(f"      -> RED-TEAM X2 raw 80mg PNEU={sb_red['oncovex_x2_unmanaged_80mg']['PNEU']} ALT={sb_red['oncovex_x2_unmanaged_80mg']['ALT']} -> managed 40mg+rescue PNEU={sb_red['oncovex_x2_managed_40mg_rescue']['PNEU']} ALT={sb_red['oncovex_x2_managed_40mg_rescue']['ALT']}", flush=True)

    print("[6/6] Sandbox 5: Global Ancestry/TB Equity (3 x 5,000) & Sandbox 6: Responsibility Ledger...", flush=True)
    sb_eq = run_global_equity_check(n_per_pop=5000, seed=9)
    ledger = build_responsibility_ledger(t1, t4, qaoa, sb_red, sb_eq)
    print(f"      -> Equity gap: Legacy {sb_eq['equity_gap_legacy_pp']}pp -> X2 {sb_eq['equity_gap_oncovex_x2_pp']}pp", flush=True)
    print(f"      -> Responsibility Ledger: {ledger['passed']}/{ledger['total']} checks PASSED", flush=True)

    elapsed = round(time.time() - t0, 2)
    payload = {
        "model_version": f"ONCOVEX-9-v{__version__}",
        "status": "IN_SILICO_HYPOTHESIS_ENGINE_NOT_CLINICAL_PROOF",
        "tier_c_wet_lab_and_human_validation": "NOT_COMPLETED",
        "quantum_honesty_disclosure": "All QAOA and SQA simulations executed on classical CPU using NumPy/SciPy (NOT real QPU). OpenQASM 3.0 circuit exported for future quantum hardware.",
        "frozen_efficacy_parameters_unchanged": True,
        "audit_fixes": {
            "T1_zero_drug_homeostasis": t1,
            "T4_fair_fda_ddi_comparison": t4,
        },
        "quantum_inspired_engine": {
            "qaoa_8qubit_exact": qaoa,
            "openqasm3_export": "exports/oncovex9_drug_qaoa_8q.qasm",
            "sqa_vs_classical_random": sqa,
        },
        "sandboxes": {
            "sandbox_1_overdose_rescue": sb_od,
            "sandbox_2_missed_dose_adherence": sb_miss,
            "sandbox_3_polypharmacy_worlds": sb_poly,
            "sandbox_4_red_team_worst_case": sb_red,
            "sandbox_5_global_equity": sb_eq,
            "sandbox_6_responsibility_ledger": ledger,
        },
    }
    digest = _sha256_canonical(payload)
    out = dict(payload)
    out["results_hash"] = digest
    out["elapsed_sec"] = elapsed

    out_path = ROOT / "results" / "oncovex9_v9_results.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nDONE in {elapsed}s | Sealed JSON: {out_path.relative_to(ROOT)} | SHA-256: {digest}")


if __name__ == "__main__":
    main()
