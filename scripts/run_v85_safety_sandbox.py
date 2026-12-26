"""Run ONCOVEX-8 v8.5 Virtual Human Safety Sandbox & seal results/oncovex8_v85_safety_sandbox.json."""

from __future__ import annotations

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v33_system as v33
from oncovex8.reproducibility import canonical_sha256
from oncovex8.v85_safety_sandbox import (
    build_sandbox_cohort_covs,
    build_virtual_human_archetypes,
    evaluate_dual_trial_oos,
    run_10k_population_pk_safety_mc,
    simulate_virtual_human_sandbox,
    summarize_sandbox_cohort,
)

OUT_PATH = ROOT / "results" / "oncovex8_v85_safety_sandbox.json"


def _worker(job):
    kind, idx, label, cov, dose_a, dose_b, managed, auto_ckd, cap_ts = job
    drug = v33.DRUG_CANDIDATE_ONCOVEX_X2
    res = simulate_virtual_human_sandbox(
        drug=drug,
        cov=cov,
        dose_a_mg=dose_a,
        dose_b_mg_kg=dose_b,
        days=168,
        protocol_managed=managed,
        auto_ckd_dose=auto_ckd,
        capture_timeseries=cap_ts,
        label=label,
    )
    return kind, idx, managed, res


def main() -> None:
    t0 = time.perf_counter()
    drug = v33.DRUG_CANDIDATE_ONCOVEX_X2
    archetypes = build_virtual_human_archetypes()
    cohort_covs = build_sandbox_cohort_covs(n=50, seed=20261228)

    jobs = []
    for i, a in enumerate(archetypes):
        jobs.append(("arch", i, a["id"], a["cov"], a["dose_a"], a["dose_b"], False, False, True))
        jobs.append(("arch", i, a["id"], a["cov"], a["dose_a"], a["dose_b"], True, True, True))
    for i, cov in enumerate(cohort_covs):
        jobs.append(("coh", i, f"SBX_{i:03d}", cov, 80.0, 3.0, False, False, False))
        jobs.append(("coh", i, f"SBX_{i:03d}", cov, 80.0, 3.0, True, True, False))

    print(f"Dispatching {len(jobs)} full 168-day 66-state 12-organ sandbox runs across 4 cores...")
    arch_un = [None] * len(archetypes)
    arch_mg = [None] * len(archetypes)
    coh_un = [None] * len(cohort_covs)
    coh_mg = [None] * len(cohort_covs)

    with ProcessPoolExecutor(max_workers=4) as ex:
        for kind, idx, managed, res in ex.map(_worker, jobs):
            if kind == "arch":
                if managed:
                    arch_mg[idx] = res
                else:
                    arch_un[idx] = res
            else:
                if managed:
                    coh_mg[idx] = res
                else:
                    coh_un[idx] = res

    elapsed_ode = time.perf_counter() - t0
    print(f"Completed {len(jobs)} ODE runs in {elapsed_ode:.1f}s.")

    arch_payload = []
    for i, a in enumerate(archetypes):
        arch_payload.append({
            "id": a["id"],
            "name": a["name"],
            "bio": a["bio"],
            "dose_a_mg": a["dose_a"],
            "dose_b_mg_kg": a["dose_b"],
            "unmanaged": arch_un[i],
            "managed": arch_mg[i],
        })

    sum_un = summarize_sandbox_cohort(coh_un)
    sum_mg = summarize_sandbox_cohort(coh_mg)
    dual_trial = evaluate_dual_trial_oos(sum_un, sum_mg)

    print("Running vectorized 10,000-virtual-human analytical PK/DDI/safety MC...")
    mc_10k = run_10k_population_pk_safety_mc(drug=drug, n=10_000, seed=20261226)

    payload = {
        "version": "8.5.0",
        "drug_candidate": drug.name,
        "engine": "ONCOVEX-8 v8.5 Zero-Leak 66-State 12-Organ CTCAE v5.0 Safety Sandbox",
        "total_virtual_humans_evaluated": len(cohort_covs) * 2 + len(archetypes) * 2 + mc_10k["n_virtual_humans"],
        "n_full_ode_runs": len(jobs),
        "n_workers": 4,
        "elapsed_sec": round(time.perf_counter() - t0, 2),
        "disclaimer": (
            "IN-SILICO SAFETY SANDBOX ONLY: All virtual human archetypes, CTCAE v5.0 protocol rules, "
            "supportive-care offsets (corticosteroids, antihypertensives), and 10,000-patient MC "
            "distributions are synthetic research simulations for hypothesis generation — NOT clinical "
            "treatment guidance. Independent experimental/clinical validation (Tier C) remains NOT_COMPLETED."
        ),
        "archetypes_12": arch_payload,
        "cohort_paired_n50": {
            "unmanaged": sum_un,
            "protocol_managed": sum_mg,
        },
        "dual_trial_benchmark": dual_trial,
        "population_mc_10k": mc_10k,
    }
    digest = canonical_sha256({k: v for k, v in payload.items() if k not in ("results_hash", "elapsed_sec")})
    payload["results_hash"] = digest
    OUT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    print(f"Saved: {OUT_PATH}")
    print(f"SHA-256: {digest}")
    print(f"Cohort N=50 Unmanaged: ORR={sum_un['ORR']['rate_pct']}% | HTN={sum_un['Gr3_HTN']['rate_pct']}% | ALT={sum_un['Gr3_ALT']['rate_pct']}% | maxDriftB={sum_un['max_drug_b_drift']:.3e}")
    print(f"Cohort N=50 Managed:   ORR={sum_mg['ORR']['rate_pct']}% | HTN={sum_mg['Gr3_HTN']['rate_pct']}% | RDI_A={sum_mg['mean_rdi_a_pct']}% | Holds={sum_mg['Any_Hold']['rate_pct']}% | DLT_Stop={sum_mg['Discontinued']['rate_pct']}% | maxDriftB={sum_mg['max_drug_b_drift']:.3e}")
    print(f"10k MC HTN: {mc_10k['rates_unmanaged']['Gr3_HTN_160']['rate_pct']}% -> {mc_10k['rates_managed']['Gr3_HTN_160']['rate_pct']}%")


if __name__ == "__main__":
    main()
