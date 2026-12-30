# Changelog

All notable milestones of **ONCOVEX-7**, **ONCOVEX-8**, and **ONCOVEX-9** are recorded here chronologically. Historical sealed JSON outputs are intentionally preserved untouched as an honest audit trail.

## v9.5.0 — C5-E16 66-State Crucible, Phase 3.0 Powered Trial (N=664) & T4 FDA Calibration (2026-12-30)
- **Move 1 — Direct 66-State Crucible of Cloud #1 `C5-E16` ([`src/oncovex9/phase30_upgrade.py`](src/oncovex9/phase30_upgrade.py), `27` ODE runs, `drift A = 6.694e-10`):** Independently confirms `v9.4.0`'s lung-safety catch — `C5-E16` clears `6/6` aggregate gates (`ALT 82.4`, `OD2× ALT 118.2`) **but exposes weaker fragile-ILD protection** (`PNEU 2.049`, `FVC -299.1 mL/yr` vs `U11 -141.5` / `X2 -148.5`) and lower `TGF-β` margin (`0.478` vs `0.557` / `0.712`) — **kept on watch-list, NOT promoted**.
- **Move 2 — Phase 3.0 Powered Multi-Fidelity Trial (`N=166/arm × 4 = 664` humans, `90%`-power sizing):** `U11 80 mg` **`85.5%`** (CI `[79.4, 90.1]`, `0.0%` TGF-β viol, `mPFS 52.8w`) and `X2 80 mg` **`84.3%`** (`0.0%` viol, `mPFS 53.6w`) both decisively beat `X2 40 mg` **`67.5%`** (`z = 3.88, p = 0.00010` / `z = 3.59, p = 0.00033`); `U11` vs `X2 80 mg` is a statistical tie (`p = 0.759`), while `C5-E16 80 mg` shows a **`0.6%` `TGF-β < 0.40` violation** (`min 0.388`).
- **Move 3 — `T4` FDA Cabozantinib Calibration (`fm_3A4=0.35` + `0.50` biliary/alt escape):** Preserves historical `Legacy 75/20/5` (`4/4`, `GMFE 1.359` at `support_active=0.0`) and fits a dedicated reference comparator hitting **`4/4` within 2-fold, `GMFE = 1.167`, `LOSO = 3/3`** (`Keto FE=1.04`, `Rif FE=0.87`, `Child-Pugh B FE=0.75`).
- **Visuals, Sealing & Tests:** [`docs/oncovex9_phase30_architecture.svg`](docs/oncovex9_phase30_architecture.svg) (`FIG. 09`), Tab `11 · Phase 3.0 & C5-E16` in [`docs/oncovex9_sandbox.html`](docs/oncovex9_sandbox.html), [`results/oncovex9_phase30_results.json`](results/oncovex9_phase30_results.json) (`SHA-256: a06f739502951d5839751610e2b4754631d874c19c3ea8574b0a448f85e90296`), `--phase30` CLI flag, and [`tests/test_phase30.py`](tests/test_phase30.py) (`114` total tests: `46 OX7 + 45 OX8 + 23 OX9`).

## v9.4.0 — Real FDA Multi-Molecule DDI Benchmark (`LODO-CV`), Bayesian `fm_3A4` & Cloud-Champion `C5-E16` 66-State Promotion (2026-12-30)
- **Leave-One-Drug-Out CV on 6 Official FDA Human DDI Studies ([`src/oncovex9/external_benchmark_v94.py`](src/oncovex9/external_benchmark_v94.py)):** Benchmarks verbatim FDA/TGA label AUCRs across **Cabozantinib** (NDA 203756/208692: Keto `1.38×`, Rif `0.23×`), **Axitinib** (NDA 202324: Keto `2.06×`, Rif `0.20×`), and **Lenvatinib** (NDA 206947/TGA AusPAR: Keto `1.15×`, Rif `0.82×`). Mechanistic per-drug CYP3A4 prior achieves **`6/6 (100.0%)`** within 2-fold (**`AAFE 1.206`**, `log-RMSE 0.216`) vs global 1-param `fm_3A4` (`4/6`, `AAFE 1.796`, `log-RMSE 0.664`) and null (`3/6`, `AAFE 2.104`, `log-RMSE 0.952`).
- **Real-Data Bayesian SIR `fm_3A4` Inference (`N=10,000`, zero synthetic noise):** Infers posterior human `fm_3A4` medians directly from FDA DDI labels — **Cabozantinib `0.588` (`[0.384, 0.851]`, ESS `1,487.8`)**, **Axitinib `0.769` (`[0.550, 0.944]`, ESS `1,660.9`)**, **Lenvatinib `0.095` (`[0.025, 0.266]`, ESS `1,875.4`)**.
- **Automated Cloud-Discovery Champion (`C5-E16`, `156` candidates screened) 66-State Promotion & Honest Falsification Catch:** Passes `v8.8` exposure-gated zero-leak `T1_homeostasis` (`0.1648 → 0.00963 PASS`, `S57 GI=0.500`), 72-h conservation (`A=9.2e-14`, `B=1.462e-15`), and DDI resilience (**Keto `1.134×`**, **Rif `0.605×`**). Head-to-head `168 d` ODE vs `OX-X2`: slightly lower ALT (`82.9 vs 88.5` normal; `85.7 vs 90.2` ILD) at equivalent `ΔD` (`-36.44% vs -36.47%` normal; `-36.59% vs -35.09%` ILD), **but worse lung safety once exposure-gated** (normal `PNEU 1.308 vs 1.149`, `FVC -27.4 vs -17.8 mL/yr`; **ILD `PNEU 2.079 vs 1.577`, `FVC -432.8 vs -283.0 mL/yr`**) — proving why lower-fidelity 46-state cloud winners must pass 66-state exposure-gated stress tests before advancement.
- **Sealing, CLI & Tests:** [`results/oncovex9_v94_external.json`](results/oncovex9_v94_external.json) (`SHA-256: 9264d39b9d59194925197695b09f4e80a70b76e3591f9b9916bdd5a52361a4fd`), `--v94` flag in [`run_oncovex9.py`](run_oncovex9.py), Tab `10 · v9.4 External` in [`docs/oncovex9_sandbox.html`](docs/oncovex9_sandbox.html), `25/25` sealed SHA-256 digests in CI, and [`tests/test_external_v94.py`](tests/test_external_v94.py) (`110` total tests: `46 OX7 + 45 OX8 + 19 OX9`). Tier C physical wet-lab/human validation remains **`NOT_COMPLETED`**.

## v9.3.0 — Phase 2.1 Randomized 3-Arm Project Optimus Dose-Optimization Trial (2026-12-27)
- **Matched 3-Arm Trial ([`src/oncovex9/phase21_trial.py`](src/oncovex9/phase21_trial.py), `36 × 168 d` 66-state zero-leak ODEs, `max drift A = 6.772e-10`):** Compares `ONCOVEX-X2 40 mg` (`0.25×` MTD), `ONCOVEX-X2 80 mg` (`0.50×` MTD), and `ONCOVEX-U11 80 mg` (SQA candidate) across `12` diverse matched virtual humans per arm (full `3.0 mg/kg` IgG1, frozen tumor kill).
- **Honest Week 24 Primary Outcome:** `X2 80 mg` **won `83.3%` (`10/12`, CI `[55.2, 95.3]`)** vs `U11 80 mg` **`75.0%` (`9/12`, CI `[46.8, 91.1]`)** vs `X2 40 mg` **`66.7%` (`8/12`, CI `[39.1, 86.2]`)**. Fisher `U11` vs `X2 80` = `p = 1.000` (NS); the sole discordant case (`P07_ADA_Susceptible`) missed `-30%` RECIST by **`0.36%`** (`-29.64%` vs `-30.62%`), while `U11` lowered organ stress in **every** subgroup (`Fragile ILD` `ALT -17.7`, `High IL-6` `-17.3`, `CYP2D6 PM/IM` `-18.9`; narrower `TGF-β` `0.551` vs `0.704`).
- **Statistical & Phase 3 Gates:** `O'Brien-Fleming` 50% interim `z = 0.667 < 2.963` (`CONTINUE_TO_FINAL`), all 3 arms pass Simon Stage 1 (`≥ 4/12`), and dropout-adjusted (`15%`) Phase 3 power sizing estimates **`125/arm`** (`80%` power) / **`166/arm`** (`90%` power).
- **Visuals, Sealing & Tests:** [`docs/oncovex9_phase21_architecture.svg`](docs/oncovex9_phase21_architecture.svg) (`FIG. 08`), Tab `09 · Phase 2.1` in [`docs/oncovex9_sandbox.html`](docs/oncovex9_sandbox.html), [`results/oncovex9_phase21_results.json`](results/oncovex9_phase21_results.json) (`SHA-256: 0bb15ef7ab6b79f0d67df75512917f6ee20e2e54af44e3815f758d2cdcc3122d`), `--phase21` CLI flag, and [`tests/test_phase21.py`](tests/test_phase21.py) (`107` total tests).

## v9.2.0 — Ultra 1.1: Multi-Fidelity SQA Verification, Adaptive BOIN Phase 1.1, Zero-Leak ADA & Exact Pauli-Z QASM (2026-12-27)
- **Critical Unit Bug Caught & Fixed (`engine_v9.py` & `ultra11_engine.py`):** Mass-balance checking inside the ADA probe flagged `driftB = 6.88e-01`, exposing an erroneous `/ drug.V_c_B` when dosing `S_B_A_CEN` (which stores amount in **`nmol`**, not concentration `nM`). Fixed to `+= dose_b_nmol`, restoring exact Drug B zero-leak conservation (**`4.58e-12`** across `168` days!).
- **Direct 66-State ODE Showdown (`Legacy` vs `X2` vs SQA-Winner `U11`, `18` sims, frozen kill):** **`U11_CONFIRMED_PARETO_IMPROVEMENT`** — `ONCOVEX-U11 (8.9/16.8/74.3, EC50_ALT=286.3)` achieves **`Safe 6/6`**, `ALT 76.6` (vs `X2 92.6`, `Legacy 213.6`), `PNEU 1.098` (vs `1.222`, `2.256`), `GI 1.45` (vs `1.51`), `FVC -56.7 mL/yr` (vs `-58.2`, `-190.3`), with an honestly narrower `TGF-β` margin (`0.569` vs `X2 0.728`, still above `0.40`).
- **Adaptive Phase 1.1 `BOIN` Escalation (`N=18`, `6` cohorts of `3`, `λ_e=0.197`, `λ_d=0.298`):** Escalated `40 → 80 → 120 → 160 → 240 mg` (`3/3` DLTs → auto de-escalated) → **`MTD = 160.0 mg`** (`1/6 = 16.7%` DLT; Project Optimus `RP2D 80 mg = 0.5× MTD`).
- **Dynamic `ADA` Immunogenicity (`168 d`):** Even at `2.2×` IgG1 clearance boost, trough `PD-1` RO stays **`99.33%`**, `ΔD -36.20%`, `ORR = True`, **`driftB = 4.58e-12`**.
- **Exact Pauli-Z `OpenQASM 3.0` Compiler ([`exports/oncovex9_ultra11_qaoa_8q.qasm`](exports/oncovex9_ultra11_qaoa_8q.qasm)):** Verified across all `256` states (**`max_err = 7.105e-15`**, `8` 1-local + `8` 2-local terms; classical CPU verified, `NOT_REAL_QPU`).
- **Visuals, Sealing & Tests:** [`docs/oncovex9_ultra11_architecture.svg`](docs/oncovex9_ultra11_architecture.svg) (`FIG. 07`), Tab `08 · Ultra 1.1` in [`docs/oncovex9_sandbox.html`](docs/oncovex9_sandbox.html), [`results/oncovex9_ultra11_results.json`](results/oncovex9_ultra11_results.json) (`SHA-256: a10e697f8d21c4149c8d677b07507eadcd531b14ffb8da1d557919d2977036fd`), `--ultra11` CLI flag, and [`tests/test_ultra11.py`](tests/test_ultra11.py) (`102` total tests).

## v9.1.0 — Phase 0.5 Exploratory Microdose (ICH M3(R2)) & Pre-IND Translation Bridge (2026-12-27)
- **Bug Fixed by Phase 0.5 ([`src/oncovex9/engine_v9.py`](src/oncovex9/engine_v9.py)):** Phase 0 microdose testing caught an unphysical binary `1e-6 nM` jump in `rhs_ode_v9` that applied `100%` `PDE4B`/`TGF-β` blockade at `0.1 mg` (`GI 0.579`, `TGF-β 0.863`). Replaced with smooth Hill exposure scaling (`cu_ent_nM / (15.0 + cu_ent_nM)`) when `support_active < 0.5`, restoring exact zero-injury microdosing (`GI 0.500`, `TGF-β 0.976`).
- **Phase 0 Microdose & Phase 0.5 Ramp ([`src/oncovex9/phase05_bridge.py`](src/oncovex9/phase05_bridge.py)):** `0.1 mg` (`100 µg`) ICH M3(R2) single-dose across `6` sentinel virtual humans (`6/6` zero injury, Azole `AUCR 1.149×` vs Legacy `1.988×`) + `0.1 → 80 mg` dose-linearity ramp (`1.000×`, max molar drift `5.584e-8`, `min_TGFB 0.847`).
- **`v8.7` Assay-Noise Bridge:** Propagated synthetic `LAB-01` (`fu_A 0.0816`) & `LAB-02` (`fm_3A4 0.095`) noise into microdose PK (`Ctrl 1.01×`, `Azole 0.976×` — robust within `1.50×`).
- **Automated Gate & Sealing:** `GO_TO_VIRTUAL_PHASE_1 (6/6)` in `1.55 s` (real human clearance strictly `BLOCKED_UNTIL_TIER_C_WET_LAB_AND_IRB_APPROVAL`), sealed in [`results/oncovex9_phase05_results.json`](results/oncovex9_phase05_results.json) (`SHA-256: b8d9a8dcb7883bc18fea3a293539e4e9e0e9b68899e851b168780c28814cb5bf`), Tab `07 · Phase 0.5 Bridge` added to [`docs/oncovex9_sandbox.html`](docs/oncovex9_sandbox.html), and [`tests/test_phase05.py`](tests/test_phase05.py) (`99` total tests).

## v9.0.0 — Zero-Leak Engine, Quantum-Inspired QAOA/SQA & 6-Sandbox Responsibility Crucible (2026-12-27)
- **FIX 1 (`T1` Zero-Drug Homeostasis, [`src/oncovex9/engine_v9.py`](src/oncovex9/engine_v9.py)):** Wraps `whole_body_v83.rhs_ode_v83` without mutating historical `v8` files, disabling constant `pde4b_antifib` co-drug terms at zero exposure. Eliminates phantom `S57 GI_TOX` drift (`0.6648 → 0.5000`, leak `0.1648 → 0.0000`, **`PASS`**).
- **FIX 2 (`T4` Fair FDA DDI Check):** Replaces `v8.6`'s apples-to-oranges comparison with Legacy `75/20/5` vs **CABOMETYX FDA label** (`Child-Pugh B = 1.693× vs 1.63×`, `FE = 1.04`), transparently reporting **`PARTIAL 2/4`** with an un-tuned `fm_3A4 = 0.75` diagnosis while showing `ONCOVEX-X2` resists both Ketoconazole (`1.204×`) and Rifampin (`0.603×`).
- **Quantum-Inspired Optimizer (classical CPU, `NOT_REAL_QPU`, [`src/oncovex9/quantum_optimizer.py`](src/oncovex9/quantum_optimizer.py)):** Exact 8-qubit `2`-layer QAOA statevector (verified identically in Python NumPy & pure JS, catching and fixing a lower-triangle `J[6,4] → J[4,6]` coupling typo!) finds ground state `11011111` (avoids `pan_TGFB_TRAP_0.55`, pairs `CKD_auto_rx`) at `58.61%` probability (**`150.05×`** vs uniform `0.391%`), exports portable [`exports/oncovex9_drug_qaoa_8q.qasm`](exports/oncovex9_drug_qaoa_8q.qasm), and beats Classical Random Search via Path-Integral SQA (`3.168 vs 2.466`, **`+0.702`** under equal `160`-eval budgets).
- **6 Parallel Safety Sandboxes ([`src/oncovex9/mega_sandbox.py`](src/oncovex9/mega_sandbox.py)):** `29` full 66-state ODE runs (4 CPU cores) + `3 × 5,000` global ancestry/TB equity simulations (`8.98 pp → 0.12 pp` gap), sealed in [`results/oncovex9_v9_results.json`](results/oncovex9_v9_results.json) (`SHA-256: 0bf515a04c35a511ec66ca32ec679bd95b60299494863e9ed6512ed72630679a`), Responsibility Ledger **`7/7 PASSED`**.
- **Monochrome B&W Visuals & Interactive Lab:** [`docs/oncovex9_quantum_sandbox.svg`](docs/oncovex9_quantum_sandbox.svg) (`FIG. 06`), zero-CDN [`docs/oncovex9_sandbox.html`](docs/oncovex9_sandbox.html) with live pure-JS 8-qubit QAOA evolution, [`ONCOVEX9_MANIFESTO.md`](ONCOVEX9_MANIFESTO.md), [`run_oncovex9.py`](run_oncovex9.py), and [`tests/test_oncovex9.py`](tests/test_oncovex9.py) (`96` total tests).

## v8.8.0 — Exposure-Gated Homeostasis, Closed-Loop Bayesian SIR, Schedule Pareto & Tier C Pre-Registration (2026-12-27)
- **Fixed `T1_homeostasis` zero-dose leak (`src/oncovex8/v88_homeostatic_lab.py`):** gated `pde4b_antifib`, `tgfb_blockade`, and `il6_blockade` by local unbound target engagement `cu / (EC50 + cu)` so zero dose gives exact baseline homeostasis across all 19 organ markers (`0.1648 → < 0.02`, `PASS`) while preserving machine-precision Drug A & Drug B conservation (`< 1e-11`). Prior sealed `v8.0`–`v8.7` artifacts remain untouched.
- **Closed-Loop Bayesian SIR Data Assimilation (`N=12,000` particles):** assimilates `v8.7` synthetic bench assays (`LAB-01..LAB-05`) into broad priors, reporting exact Effective Sample Size (`ESS`), Shannon KL divergence (`D_KL` bits), and 95% credible-interval width shrinkage across `fu_A`, `fm_3A4`, `IC50_MET`, `TI`, and `CL_hep_plasma`.
- **6-Schedule Iso-Dose Pareto Optimization (168d × 66 states):** compares `QD 80`, `5-on/2-off 112 mg`, `4-on/3-off 140 mg`, `14-on/7-off 120 mg`, `MTD QD 120`, and metronomic `QD 40` to identify the non-dominated efficacy-vs-toxicity Pareto frontier (plus resistant clone burden `T_R`).
- **Bench-Ready Tier C Pre-Registration Bundle:** exports `exports/oncovex8_v88_wetlab_preregistration.json` with exact assays, QC gates, and stop/go rules for future physical lab collaboration; **Tab 19 (`19. v8.8 Bayes & Schedules`)** live on dashboard; `20/20` sealed SHA-256 digests in CI; `tests/test_oncovex8_v88.py` (`91` total tests).

## v8.7.0 — Virtual Preclinical Laboratory & Virtual Clinical Trials (2026-12-26)
- **Virtual Preclinical Laboratory (`src/oncovex8/v87_virtual_trials.py`):** 5 synthetic *in-vitro* assay emulators (`LAB-01` equilibrium dialysis `fu_A`/`R_bp` with NSB recovery QC, `LAB-02` hepatocyte `CL_int ± ketoconazole` `fm_3A4` depletion fit, `LAB-03` 3D spheroid 4PL `IC50_MET` with `Z′-factor`, `LAB-04` primary human hepatocyte DILI `EC50_ALT` & TI ratio, `LAB-05` hERG patch-clamp `ICH S7B` cardiac margin). Explicitly stamped `SYNTHETIC_ASSAY_EMULATION_NOT_WET_LAB_DATA`.
- **Virtual Clinical Trial Suite (70 zero-leak 66-state ODE runs across 4 cores):**
  - `TRIAL-01`: Authentic **Phase I `3+3` dose-escalation** (`40 → 80 → 120 → 160 → 240 mg`, Cycle-1 28-day DLT rules, automated MTD/RP2D hypothesis declaration).
  - `TRIAL-02`: **Randomized Phase II Trial** (`N=20/arm`, `OX-X2 Combo` vs `TKI Monotherapy`, stratified paired randomization, CTCAE v5 supportive care, exact Fisher ORR p-value, Kaplan-Meier PFS proxy curves + Mantel-Haenszel log-rank test, waterfall `%ΔD` plot, 12-organ Wilson 95% CIs).
  - `TRIAL-03`: **Phase III Power & Sample-Size Calculator** (two-proportion z-test adjusted for protocol dropout).
- **Tab 18 (`18. v8.7 Virtual Lab & Trials`):** synthetic lab QC & 4PL dose-response curves, Phase I `3+3` escalation ladder, Phase II KM survival & waterfall SVGs, and interactive live Phase III sample-size calculator; `19/19` sealed SHA-256 digests in CI; `tests/test_oncovex8_v87.py` (`89` total tests).

## v8.6.0 — Mathematical Reasoning, Causal Physics & Tri-Trial Real-World Validation (2026-12-26)
- **5 First-Principles Theorems inside the 66-state ODE (`src/oncovex8/v86_math_reasoning.py`):** zero-drug homeostatic equilibrium, West-Brown-Enquist allometric scaling (`BW^0.75 / BW^1.0`), Rowland & Tozer hepatic extraction (`E_H` ODE vs closed-form theory), **direct 66-state ODE DDI & Child-Pugh B `AUCR` validation** vs published **CABOMETYX FDA USPI / EMA EPAR** (`Ketoconazole 1.38×`, `Rifampin 0.23×`, `Child-Pugh B 1.63×`) plus Hill-saturation elasticity diagnosis, and **Goldie-Coldman / Iwasa-Michor-Nowak** branching-process pre-existing resistance `P(R ≥ 1)`.
- **Pearl's Causal `do()` Interventional Engine:** 7 counterfactual 168-day 66-state interventions decomposing direct `TKI` mono vs `ICI` mono vs `VEGF→TME` synergy vs **Bliss Independence**, `IL-6→CYP3A4` phenoconversion feedback, and `R_bp` blood-to-plasma partitioning shift.
- **Tri-Trial Out-of-Sample Proper-Scoring Showdown (`M0` vs `M1` vs `M2`, `N=5,000`):** compares homogeneous PD (`M0`), zero-fit literature-prior log-normal PD IIV + imperfect BP rescue (`M1`), and `CheckMate 9ER`-calibrated dispersion (`M2`) across **CheckMate 9ER** (`PMC9169675`), **KEYNOTE-426** (`PMC7164329`/`PMC10114990`), and **CLEAR** (`NCT02811861`) using **Expected Brier Score**, **Cross-Entropy Log-Loss**, and **MAE**.
- **Fisher D-Optimal Expected Information Gain (EIG):** ranks 5 concrete real-world wet-lab/clinical assays by uncertainty reduction to guide human researchers resolving `v8.4`'s structural non-identifiability (`fu_A`, `k_kill_tki`, `EC50_ALT`).
- **Tab 17 (`17. v8.6 Math & Causal Lab`):** interactive theorem scorecard, Pearl `do()` waterfall, tri-trial scoring table, Fisher EIG ranking bars, and live client-side Goldie-Coldman resistance calculator; `18/18` sealed SHA-256 digests in CI; `tests/test_oncovex8_v86.py` (`86` total tests).

## v8.5.0 — Virtual Human Safety Sandbox, 12 Real-Person Archetypes, Dual-Trial OOS & 10,000-Human MC (2026-12-26)
- **Fast Zero-Allocation 66-State RHS (`src/oncovex8/v85_safety_sandbox.py`):** pre-unpacked scalar ODE closure verified identical to `whole_body_v83.rhs_ode_v83` (`max |Δdy| = 2.27e-13`, `1.39×` faster) with exact closed-loop molar mass balance (`Drug B < 1e-11`).
- **Closed-Loop CTCAE v5.0 Safety Controller:** daily 12-organ surveillance with dose holds, stepwise RDI dose reductions (`100% -> 75% -> 50%`), antihypertensive rescue (`SBP >= 145 mmHg`), corticosteroid rescue (`irAE/PNEU/ALT/GI/CNS`) with honest `CD8`/`SBP`/`HPA` trade-offs, permanent discontinuation (`Hy's Law`, `Gr 4`, persistent `Gr 3+ > 14d`), and timestamped Safety Event Audit Log.
- **12 Named Real-Person Virtual Human Archetypes + Paired `N=50` Cohort (`124` full 168-day 66-state ODE runs across 4 cores):** compares Unmanaged vs Protocol-Managed across all 12 organs and evaluates both against **CheckMate 9ER** AND independent out-of-sample **KEYNOTE-426** (exact Wilson 95% CIs, zero retuning).
- **Vectorized 10,000-Virtual-Human Population PK/DDI/Safety Screen (`0.008 s`):** Rowland & Tozer hepatic clearance + `R_bp` + CYP3A4/2D6 + DDI + Hill `SBP/ALT/QTcF` quantiles and histograms (`10,124` total virtual humans evaluated).
- **Tab 16 (`16. v8.5 Safety Sandbox`):** live client-side interactive "Real Person" sandbox sliders, 12-archetype trajectory & event-log explorer, 10k population histograms, and dual-trial OOS benchmark; `17/17` sealed SHA-256 digests in CI; `tests/test_oncovex8_v85.py` (`83` total tests).

## v8.4.0 — Powered 12-Organ Cohorts, Coupled Spatial Tumour, Profile Likelihood & HYP-005 Audit (2026-12-26)
- **Powered 66-state zero-leak BDF cohorts (`src/oncovex8/v84_clinical_engine.py`, `scripts/run_v84_upgrade.py`):** `N=40` Normal NSCLC + `N=16` Real-World Comorbid (`ILD/CKD/TB`) cohorts with exact **Wilson 95% binomial CIs** across all 12 organ endpoints.
- **PK/RO-Coupled 3-Shell Spatial Tumour:** feeds real daily systemic unbound PK, VEGF normalization, and PD-1 RO from the 66-state `v8.3` ODE engine directly into the 3-shell radial diffusion-reaction model (Rim / Hypoxic Mantle / Necrotic Core + MDSC/CAF exclusion).
- **1D Profile Likelihood Identifiability:** computes exact `Δχ²` ratio curves against CheckMate 9ER & FDA NDA 203756 anchors (threshold `3.841`), proving `fu_A` is structurally flat (`max Δχ² = 0`).
- **HYP-005 HTN Audit:** re-evaluates Gr 3+ HTN across realistic NHANES-class adult baseline SBP spread (`126 ± 13 mmHg`) plus transparent vascular gain sweep.
- **Full 66-state 12-organ SBML L3V2 XML (`exports/oncovex8_v83_12organ.xml`)** validated alongside `exports/oncovex8_conserved.xml`; **Tab 15** live on dashboard; `16/16` sealed SHA-256 digests in CI; `tests/test_oncovex8_v84.py` (`79` total tests).

## v8.3.0 — Zero-Leak Full Coupled Engine & 12-Organ Whole-Body Expansion (2026-12-25)
- **Fixed Gate 3 (`G03`) directly inside the full coupled ODE engine (`src/oncovex8/whole_body_v83.py`):** replaced concentration-based Drug B states with strict molar-amount conservation (`nmol`, `S19-S27`) + 3 explicit sinks (`LIN`, `INT_PD1`, `INT_CTLA4`) + two-pore lymphatic return — eliminating the `-1.763e-04` leak down to machine epsilon (`< 1e-14`), **`10/10` gates PASS** (`66/66` active states).
- **Expanded physiology from 7 -> 12 organ systems** (adding explicit `[ASSUMED]`/`[ESTIMATED]` proxies): Liver **Total Bilirubin / Hy's Law DILI screen**, **Thyroid (`TSH`/`fT4`)**, **Skin (`PPE`/rash)**, **Pancreas (`Lipase`)**, **Adrenal (`Cortisol`)**, and **Skeletal Muscle (`CK` myositis)**, plus explicit **`R_bp`** blood-to-plasma ratio inside the full ODE engine.
- **Tab 14 (`14. v8.3 12-Organ & Zero-Leak`)** added to `docs/index.html` & `docs/dashboard.html`; sealed `results/oncovex8_v83_whole_body.json` guarded in `scripts/verify_all_hashes.py` (`15/15` digests); added `tests/test_oncovex8_v83.py`.

## v8.2.0 — Conserved Drug B, SBML/PEtab, LOSO-CV, Variance Sobol & Packaging (2026-12-23)
- **Conserved Amount-Based Drug B (`src/oncovex8/pbpk_conserved.py`):** fixed `v3.3`'s `-1.763e-04` (`-0.0176%`) biologic mass leak down to **`6.323e-16`** (machine epsilon, `~2.79e11×` tighter) using nmol amount conservation, explicit internalization/linear/ADA sinks, and two-pore lymphatic return.
- **Explicit Blood-to-Plasma Ratio (`R_bp`):** eliminates silent `R_bp = 1.0` hepatic extraction assumption (Cabozantinib `MW=501.51`, `fu=0.01` benchmark).
- **Dose-Reduction RDI Trial Simulator:** anchored to CheckMate 9ER (median `98 d` first reduction; `75%` Gr 3+ TEAE), showing mean RDI drops to **`74.0%`** vs static `100%` dosing assumptions.
- **Interoperability (`src/oncovex8/sbml_export.py`):** exported valid **SBML Level 3 Version 2 XML** (`exports/oncovex8_conserved.xml`) and **PEtab TSVs** (`exports/petab/{parameters,observables,conditions}.tsv`).
- **Real-Molecule LOSO-CV, Wilson 95% CIs & Saltelli/Jansen Sobol (`src/oncovex8/real_benchmark.py`):** evaluated 3 real FDA DDI anchors (`k0=0.597`, `k1=0.696`, `k2=0.065` with gut first-pass), exact Wilson binomial CIs, and `4,096`-evaluation Sobol `S1`/`ST` indices (`CYP3A4_rel`: `S1=0.2466`, `ST=0.2966`).
- **Researcher Packaging & Claim Governance:** added `pyproject.toml`, `scripts/claim_lint.py` (wired into CI), "Break This Model" section in `CONTRIBUTING.md`, **Tab 13** on the live dashboard, `results/oncovex8_v82_upgrades.json` (`14/14` SHA-256 digests), and `tests/test_oncovex8_v82.py`.

## v8.0.0 — ONCOVEX-8 Adaptive Multi-Omics Cancer Digital Twin Platform (2026-12-23)
- **Preserved 100% of ONCOVEX-7 (`v2.0 -> v3.5`):** all `src/oncovex7_*.py`, `results/*.json`, `tests/test_oncovex7_*.py` (46/46 passing), `v1_baseline/*`, and `run_system.py` remain untouched.
- **New modular `src/oncovex8/` architecture:**
  - `evidence_registry.py`: 48-parameter structured Evidence Registry strictly typed across 6 evidence categories (`experimentally_measured`, `clinically_observed`, `published_literature_derived`, `estimated`, `assumed`, `computationally_generated`) with JSON/CSV export.
  - `virtual_patient.py`: 7-sub-profile synthetic `VirtualPatient` digital twin (`SYNTHETIC_VIRTUAL_PATIENT`), reproducible `PopulationGenerator`, and bootstrap/Mann-Whitney cohort comparison.
  - `multi_omics.py`: 5-layer multi-omics schema (Genomics, Transcriptomics, Proteomics, Epigenomics, Metabolomics), external public CSV schema validator, and exploratory Spearman + Benjamini-Hochberg FDR analysis.
  - `cancer_evolution.py`: Standalone 4-clone (`S`, `P`, `R_acq`, `R_pre`) tumour evolution engine with Logistic/Gompertz/Simeoni growth, TME hypoxia coupling, Shannon/Simpson heterogeneity metrics, and adaptive vs continuous therapy comparison.
  - `multi_organ_pbpk.py`: Expanded **56/56 active ODE** multi-organ QSP-PBPK system covering **Liver, Kidneys (`eGFR`/`KIM-1`), Lungs, Heart (`SBP`/`QTcF`/`CARD`), Bone Marrow (`ANC`/`PLT`/`HGB`), Gastrointestinal (`GI_MUC`/`GI_TOX`), and CNS (`BBB`/`CNS_TOX`)**, preserving exact `0.0 L/h` flow closure and `< 1e-11` molar conservation drift.
  - `drug_framework.py`: Preserved ONCOVEX-7 compounds (`legacy`, `ox_tki`, `oncovex_x`, `oncovex_x2`), dosing regimens, DDI AUCR estimator, and Bliss independence helper.
  - `uncertainty.py`: Mandatory UQ engine with Sobol/LHS/MC sampling, PRCC/Spearman global sensitivity, bootstrap 95% CIs, scenario analysis, robustness sweeps, and AIC/BIC-proxy model comparison.
  - `falsification.py`: **Scientific Falsification Engine (SFE)** with assumption-driver ranking, adversarial contradiction probes, benchmark discrepancy checks, evidence-gap report, and append-only failed hypothesis ledger (`HYP-001`–`HYP-006`).
  - `validation.py`: 3-tier Independent Validation Framework strictly separating Computational Verification, Biological Validation, and Experimental Validation (`NOT_COMPLETED`).
  - `ai_assistant.py`: Grounded, offline, zero-hallucination AI research assistant strictly citing local repository artifacts.
  - `reproducibility.py`, `engine.py`, and `run_oncovex8.py`: deterministic `ExperimentConfig` IDs, git provenance, SHA-256 report sealing, and unified CLI.
- **Documentation suite:** added `ARCHITECTURE.md`, `MATHEMATICAL_FRAMEWORK.md`, `BIOLOGICAL_ASSUMPTIONS.md`, `DATA_SOURCES.md`, `VALIDATION_REPORT.md`, `LIMITATIONS.md`, and upgraded `README.md`.
- **Dashboard:** upgraded `docs/index.html` and byte-identical `docs/dashboard.html` into an 11-view computational oncology research laboratory dashboard powered by `results/oncovex8_snapshot.json` and interactive client-side simulation.
- **Testing:** added 20 new tests in `tests/test_oncovex8_*.py` (`66/66` total tests across ONCOVEX-7 + ONCOVEX-8) and updated `.github/workflows/ci.yml`.

## v3.5 — Integrity Verification & Future-Handoff Release (2026-12-23)
- Added `CITATION.cff`, `CHANGELOG.md`, `CONTRIBUTING.md`, and `scripts/verify_all_hashes.py` (`run_system.py --integrity`).
- Wired `verify_all_hashes.py` directly into `.github/workflows/ci.yml` so every future commit verifies all sealed SHA-256 digests, all 5 SVG XML parses, internal links, and `docs/index.html` ↔ `docs/dashboard.html` sync.
- Fixed remaining stale test-count labels (`docs/index.html:411` `35/35 → 46/46`; `README.md:257` `40/40 → 46/46`).

## v3.4 — Physics/Math Spec, Virtual Chemistry & Monochrome Animations (`ed43ae8`, `f686c15`)
- Added complete 46-state ODE specification (`docs/PHYSICS_AND_MATH_SPEC.md`).
- Added conceptual medicinal chemistry & FDA-standard `100.0% w/w` inactive excipient formulation module (`src/oncovex7_v34_chem_formulation.py`, `docs/VIRTUAL_CHEM_AND_INGREDIENTS.md`, `results/oncovex7_v34_chemistry.json`, `SHA-256: 58598d0e93fcb4dd...`).
- Added animated virtual mixing lab (`docs/virtual_drug_mixing_animation.svg`) and restyled all 5 SVGs in high-contrast monochrome black & white (`f686c15`).
- Added 6 new verification tests (`tests/test_oncovex7_v34.py`) → **`46/46` pytest green in GitHub Actions**.

## v3.3 — Unified System, Cloud-Evolved `ONCOVEX-X2` & CLI (`55e7cee`)
- Promoted `ONCOVEX-X2` from GitHub Actions cloud discovery winner `C1-R08` (`15/18/67`, `IL-6R=0.70`, gentle `TGF-β=0.15`, `PDE4B=0.60`): **`81.2%` `STRICT_AUDITED_WIN`** (`87.5%` fragile ILD, `+336.4 mL/yr` FVC saved, `min_TGFB = 0.713`).
- Added automatic CKD Stage 3/4, TB-rifampin, azole, and `ALT`-hold clinical dosing rules (`src/oncovex7_v33_system.py`), unified CLI (`run_system.py`), and `docs/system_v33_overview.svg` (`SHA-256: 3f63b9d4982622a0...`, **`40/40` tests green**).
- Recalibrated `N=40` normal NSCLC ODE check: `ALT 5.0%` (ref `5.0%`), `PNEU 2.5%` (ref `1.6%`), `HTN 2.5%` (ref `13.0%` — noted honestly).

## Cloud Discovery Loop & GitHub Pages (`7d5ce85`, `fd841db`, `f386c48`)
- Deployed live GitHub Pages app at `https://8souldee.github.io/oncovex7-qsp-research/` running 1,280 real-time `v3.2` RK2 ODE simulations per cycle with continuous auto-evolution (`localStorage` Hall of Fame, fresh seed every run).
- Configured daily scheduled GitHub Actions cloud worker (`0 2 * * *` / `07:30 AM IST`). First run `51260481516` succeeded and committed `C1-R08` (`f386c48`).

## v3.2 — Honest Self-Audit, Errata & Uncapped Overdose (`53c6348`)
- Caught and fixed **6 real mistakes** in `v2.0–v3.1`:
  1. Replaced circular coin-flip Check #13 in `v3.1` with a real `N=40` normal-NSCLC ODE simulation (`2.5%` vs `1.6%` `PASS_2FOLD`).
  2. Removed impossible `156 mmHg` `SBP` cap (`gr3_HTN >= 160` can now trigger).
  3. Added uncapped `1×–50×` overdose cytotoxicity (`DIILD/ARDS` lung injury unshieldable by `IL-6R`, acute liver failure `>1,500 U/L`).
  4. Fixed stuck `peak_TGFB = 1.000` bug → tracked `min_TGFB`, revealing `ONCOVEX-X` dropped to `0.378` (`0%` strict win!).
  5. Added `renal_rel` CKD Stage 3/4 check (showing `+30.1%` ALT rise for renal-cleared `ONCOVEX-X` vs `+2.6%` Legacy).
  6. Removed dead `ild_flag * 0.0` code and explicitly flagged shield trade-offs (`SHA-256: d6a188134bdc378d...`, **`35/35` tests green**).

## v3.1 — 46-State Dual Cancer-Lung Engine & `ONCOVEX-X` (`855ffaf`)
- Expanded ODE engine `42 → 46/46` active states adding `M_FIB`, `C_ECM`, `FVC`, and shared `TGF-β` bridge (`SHA-256: ba6c52d3781f3861...`, **`30/30` tests green**).

## v3.0 — FDA/PBPK 2-Fold Gate & `N=15,000` Ancestry Risk (`dabf7ec`)
- Added `12/13` (`92.3%`) 2-fold validation table, 24-month OS/PFS curves (`docs/survival_curve.svg`), `N=15,000` multi-ancestry DDI stratification, and `docs/NATURE_INSPIRED_TARGETS.md` (`SHA-256: a7560b3029f9fddc...`).

## v2.2 — Survivability, Whole-Body Safety, Indian `CYP2D6` & TB (`db3c132`)
- Added CheckMate 9ER whole-body AE panel, Weibull PFS/OS, South/Central Indian `CYP2D6` cohorts, TB rifampin study, and GitHub Actions CI (`SHA-256: f45dc564c806db82...`).

## v2.1 — IL-6R Lung & Liver Shield (`5286f4e`)
- Paired `n=16` experiment with frozen tumor biology: fragile ILD Safe Win rose `25.0% → 75.0%` (`SHA-256: 4f79921b2d03cece...`).

## v2.0 — Clean 42-State Core Engine (`6a251ae`, `68bb888`, `bd6fe73`)
- Rebuilt `v1.3.2` (`36/68` active) into `42/42` active ODEs with exact flow closure (`0.0 L/h`), wired `F_abs_gut`, dynamic `IL-6 → CYP3A4`, ADA clearance, real BDF cohort integration, 2025–2026 benchmarks, AI disclosure, and renamed conference brief cleanly (`SHA-256: b76bb4cbb6a21420...`).

## v1_baseline — Preserved Original Archive
- Untouched `ONCOVEX-7 v1.3.2` (`oncovex7_study_v3.py`, `oncovex7_results_v3.json`) and `FIBROVEX v1.0` (`pulmonary_qsp_study_v1.py`, `fibrovex_results_v1.json`).
