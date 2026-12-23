# ONCOVEX-8 Independent Validation Report

This report separates **Computational Verification**, **Biological Validation**, and **Experimental Validation** explicitly, in accordance with ASME V&V 40 principles.

- **Latest Sealed Snapshot:** [`results/oncovex8_snapshot.json`](results/oncovex8_snapshot.json)
- **Experiment ID:** `OX8-8595e0be646a` (Seed: `20261223`)
- **Snapshot SHA-256:** `9b342307a3c16bca3055e7a5c96771578a13cf7960670867e843a7280ad64a64`
- **Overall Maturity:** `COMPUTATIONAL_PROTOTYPE_AND_HYPOTHESIS_ENGINE (NOT CLINICALLY VALIDATED)`

---

## A. Computational Verification — `COMPLETED_PASS` (`6 / 6`)

| Check | Result | Measured Value |
| :--- | :---: | :--- |
| Arterial/venous flow closure (`70 kg`) | **PASS** | `0.000e+00 L/h` |
| Closed-system Drug A 72-h molar conservation | **PASS** | `1.177e-13` (threshold `< 1e-11`) |
| Active ODE state count (7-organ system) | **PASS** | `56 / 56` active (`0` dead placeholders) |
| Allometric flow closure (`45-130 kg`) | **PASS** | `< 1e-12 L/h` across all weights |
| Deterministic seed reproducibility | **PASS** | Identical cohorts for identical seeds |
| Solver tolerance convergence (28 d) | **PASS** | `|ΔD(rtol=1e-4) - ΔD(rtol=1e-7)| < 0.25%` |

In addition, **all `66` automated `pytest` tests** pass (`46` preserved ONCOVEX-7 tests + `20` new ONCOVEX-8 tests), and all **`11/11` preserved ONCOVEX-7 sealed JSON SHA-256 digests** match verbatim via [`scripts/verify_all_hashes.py`](scripts/verify_all_hashes.py).

---

## B. Biological Validation — `PARTIAL_DIRECTIONAL_PASS` (`6 / 6` Directional Checks)

| Check | Result | Note |
| :--- | :---: | :--- |
| Rifampin reduces CYP3A4-cleared TKI exposure | **PASS** | Matches FDA NDA 203756 direction (`-77%` AUC) |
| Strong azole increases Legacy hepatotoxicity | **PASS** | Matches CYP3A4 inhibition direction |
| CKD Stage 4 impairs renal-shifted X2 > hepatic Legacy | **PASS** | Exposes real renal clearance trade-off |
| `10×` overdose breaks IL-6R shield across liver/lung/BP | **PASS** | Acute necrosis & DIILD/ARDS breakthrough |
| Pan-TGF-β blockade (`0.55`) triggers trough safety flag | **PASS** | `ONCOVEX-X` `min_TGFB < 0.40` vs `X2 >= 0.60` |
| Placebo tumour progresses | **PASS** | Positive 56-day growth, `ORR = False` |

**Known Quantitative Discrepancy (Flagged by SFE):**
- **Grade 3+ Hypertension (`HYP-005`):** ONCOVEX-7 `v3.3` / ONCOVEX-8 normal-NSCLC run produced **`2.5%`** vs **`13.0%`** observed in CheckMate 9ER (`FE = 0.19`, flagged outside 2-fold window).
- **Combo ORR:** Modeled ORR exceeds CheckMate 9ER (`55.7%`) in small synthetic cohorts because kill rates are `[ASSUMED]` placeholders.

---

## C. Experimental Validation — `NOT_COMPLETED` (`0 / 5`)

**NO** independent wet-lab, animal, organoid, or external patient-level clinical validation has been performed for ONCOVEX-8 or any hypothetical ONCOVEX compound.

| ID | Required Study | Status |
| :--- | :--- | :---: |
| `EXP-01` | HLM/hepatocyte CYP phenotyping & intrinsic clearance assay | `NOT_STARTED` |
| `EXP-02` | Biochemical `IC50`/`Kd` & plasma protein binding (`fu`) measurement | `NOT_STARTED` |
| `EXP-03` | In-vitro multi-organ cytotoxicity (hepatocyte, alveolar, renal, hERG) | `NOT_STARTED` |
| `EXP-04` | Independent public omics dataset (TCGA/CPTAC/DepMap) external fit | `NOT_STARTED` |
| `EXP-05` | Patient-level clinical trial IPD validation & prospective study | `NOT_STARTED` |

---

## D. Uncertainty & Falsification Snapshot Summary (`N = 16` Sobol QMC, `n = 10/pop`)

- **Synthetic Central Indian (`n=10`) 7-Organ Safe Win:** `90.0%` (`95% CI: 70.0%–100.0%`)
- **Synthetic European Default (`n=10`) 7-Organ Safe Win:** `90.0%` (`95% CI: 70.0%–100.0%`)
- **Sobol QMC `N=16` ORR:** `62.5%` (`95% CI: 37.5%–81.25%`)
- **Sobol QMC `N=16` `ΔD`:** median `-41.99%` (`95% CI: -67.83% to -16.63%`, `SD = 17.49%`)
- **SFE Adversarial Contradiction Probes:** **`4 / 6` BROKEN** (low sensitivity `k2=0.5`, extreme CKD+IL-6 QTcF `+24.65 ms`, cardiac-hypersensitive QTcF `+22.52 ms`, unintended `3×` overdose triggering ALT `234.0 U/L` + HTN `167.0 mmHg` + QTcF `+33.5 ms` + AKI `KIM1=3.158`).
- **Evidence Registry:** `48` parameters (`23` externally anchored/literature [`47.9%`], `25` estimated/assumed/computationally generated, **`0` locally wet-lab measured**).
