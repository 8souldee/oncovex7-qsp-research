# ONCOVEX-8 Scientific & Technical Limitations

ONCOVEX-8 is an **in-silico research and hypothesis-generation platform**. Users must account for every limitation below when interpreting results.

---

## 1. Non-Clinical Scope
- ONCOVEX-8 is **not** a clinical decision support system, diagnostic tool, or treatment recommendation engine.
- Hypothetical compounds (`ONCOVEX-7`, `OX-TKI`, `ONCOVEX-X`, `ONCOVEX-X2`) are **not** synthesized molecules, approved medicines, or clinically validated therapies.

## 2. Absence of Experimental & External Clinical Validation
- **0 parameters** in this repository are directly wet-lab measured by this project.
- No animal, organoid, cell-line, HLM/hepatocyte CYP phenotyping, hERG, plasma protein binding (`fu`), tissue partition (`Kp`), or BBB penetration (`Kp,uu`) assays have been performed.
- No external patient-level longitudinal clinical trial dataset (IPD) has been used for independent validation.

## 3. Known Model Discrepancies (Tracked by SFE)
- **Hypertension under-prediction (`HYP-005`):** ONCOVEX-7 `v3.3` / ONCOVEX-8 normal-NSCLC Grade 3+ HTN (`2.5%`) under-predicts the CheckMate 9ER benchmark (`13.0%`).
- **Efficacy over-optimism:** Modeled Combo ORR (`~81%`) exceeds CheckMate 9ER (`55.7%`) because kill constants are `[ASSUMED]` and heterogeneity/resistance in real tumours is deeper than 3-4 well-mixed clones.
- **TGF-beta safety floor:** `min_t(TGF-beta) >= 0.40` captures the qualitative risk of pan-TGF-beta blockade (`ONCOVEX-X` scored `0.0%` STRICT Win), but the exact `0.40` cutoff is an assumed threshold.
- **CKD Stage 4 trade-off:** Shifting clearance to renal+UGT (`ONCOVEX-X2`: `67%`) solves CYP3A4 rifampin/azole traps at the cost of increased exposure sensitivity during severe kidney disease, requiring explicit dose adjustment.

## 4. Simplifying Structural Assumptions
- Well-stirred perfusion-limited organs (no active transporters `OATP1B1`, `OCT2`, `P-gp`, `BCRP`).
- No 3D spatial tumour geometry, necrosis core PDE, or multi-organ metastasis burden beyond the primary tumour and lung fibrosis loop.
- New organ toxicity modules (`KIM-1`, `eGFR`, `QTcF`, `CARD`, `PLT`, `HGB`, `GI_TOX`, `CNS_TOX`) are mechanistic-empirical proxies lacking prospective clinical calibration.
- Default multi-omics profiles are synthetic (`is_synthetic=True`). Biomarker-to-parameter rules are hypothesis-only.

## 5. Uncertainty & Statistical Interpretation
- Sobol/LHS uncertainty intervals reflect propagation of **assumed** parameter priors, not calibrated clinical prediction intervals.
- Small synthetic cohort comparisons (`n = 12`) carry wide bootstrap confidence intervals; p-values from synthetic populations do not imply clinical significance.
- The grounded AI Research Assistant operates strictly over local repository facts without live web retrieval or external literature search; it cannot guarantee coverage of publications outside [`results/clinical_benchmarks.json`](results/clinical_benchmarks.json).

## 6. Software & Numerical Notes
- High-precision verification uses `SciPy BDF` (`rtol=1e-10, atol=1e-14`); interactive browser sweeps use lighter approximations and should not replace Python `BDF` checks.
- Super-therapeutic overdose trajectories (`10x-50x`) are qualitative stress tests, not quantitatively calibrated toxicology curves.
