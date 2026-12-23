# ONCOVEX-8 v8.1 — First-Principles Scientific Audit & Rectification

This document directly answers four blunt peer-review criticisms raised against the repository — **with zero defensive spin, raw mathematical test outputs, concrete bug fixes, and explicit admissions of what remains unsolved.**

- **Sealed Audit Artifact:** [`results/oncovex8_v81_audit.json`](results/oncovex8_v81_audit.json)
- **SHA-256 Digest:** `61cc0c782d5537c495c7abae93c32491e91d7ede01739338f01264f82a3d56c0`
- **Reproduce:** `python3 scripts/run_scientific_audit_v81.py`

---

## Critique 1: *"Your mathematical assumptions are incorrect."*

**Verdict: Partially true — we found and fixed 3 real bugs, and exposed 1 real unfixed structural leak.**

| Finding | Status | Exact Evidence |
| :--- | :---: | :--- |
| **`uncertainty.py` fake prior sampling:** `sample_parameter_matrix` declared `"normal"` and `"lognormal"` priors but silently sampled Uniform / Log-Uniform. | **FIXED** | Replaced with true inverse-CDF `scipy.stats.norm.ppf` / `lognorm.ppf`. Gate `G07` KS test (`N=512` Sobol): `norm p=1.000`, `lognorm p=1.000`, `uniform p=1.000`. |
| **`cancer_evolution.py` ad-hoc Gompertz offset & atto-fox flaw:** used `ln(K/V0) + 1.5` instead of canonical Gompertz; continuous ODE allowed `<1` cell to regrow; hypoxia jumped discontinuously at drug toggle. | **FIXED** | Replaced with canonical normalized Gompertz `ln(K/V)/ln(K/V0)`, removed hypoxia discontinuity, and enforced 1-cell extinction floor (`1 cm³ ≈ 10⁹ cells → 1 cell = 1e-9 cm³`). |
| **Drug B mass-balance leak (`G03`):** zero-clearance 72-h conservation test reveals a real leak in the preserved ONCOVEX-7 core. | **EXPOSED (NOT HIDDEN)** | **`rel_drift = -1.763e-04 (-0.0176%)`** — 9 orders of magnitude larger than Drug A (`1.173e-13`). Caused by un-sunk PD-1/CTLA-4 internalization (`k_int=0.035/0.055 h⁻¹`) and missing `-(C_tum/V)*dV/dt` dilution term for time-varying `v_tum_if`. |
| **Blood-to-plasma ratio (`R_bp = 1.0`, `G06`):** assumes blood equals plasma concentration across every organ. | **EXPOSED** | Documented explicitly as `[ASSUMED]`; shifts hepatic/renal clearance proportionally if true `R_bp != 1`. |

### Complete 10-Gate Mathematical Audit (`src/oncovex8/math_audit.py`)
- `G01` Allometric blood-flow closure (`45–130 kg`): **`PASS`** (`max_err = 0.000e+00 L/h`)
- `G02` Drug A molar conservation (unclamped, 72 h): **`PASS`** (`rel_drift = 1.173e-13`)
- `G03` Drug B mass balance (zero CL, 72 h): **`KNOWN_LEAK_DOCUMENTED`** (`-0.0176%`)
- `G04` Receptor occupancy bounds (`0 ≤ RO ≤ 1`): **`PASS`** (`max_RO = 0.99797`)
- `G05` Raw ODE positivity (no post-step clamp, 28 d): **`PASS`** (`min_state = 0.000e+00`)
- `G06` Dimensional consistency (8 core relations): **`PASS_WITH_RBP_ASSUMPTION`**
- `G07` True inverse-CDF sampling (KS test, `N=512`): **`PASS`** (`p = 1.000 / 1.000 / 1.000`)
- `G08` Solver tolerance convergence (28 d): **`PASS`** (`|1e-4 vs 1e-6| = 0.0000%`, `|1e-6 vs 1e-8| = 0.0000%`)
- `G09` 56×56 Jacobian stiffness spectrum: **`PASS_STIFF_BDF_REQUIRED`** (`stiffness = 8.44e+06`, `max_Re(eig) = +2.514e-04`)
- `G10` Zero-dose placebo homeostasis (56 d): **`PASS`** (`ALT=24.0`, `PNEU=0.5`, `SBP=122.0`, `QTcF=0.0`, `dD=+12.38%`)

---

## Critique 2: *"Your parameters aren't sufficiently validated."*

**Verdict: Completely true — proved mathematically below.**

1. **Structural & Practical Non-Identifiability (`src/oncovex8/identifiability.py`):**
   - Testing 8 core PK/PD/tox parameters (`fu_A`, `CL_int`, `fm_3A4`, `IC50_MET`, `k_kill_tki`, `k_kill_imm`, `syn_tki_imm`, `EC50_ALT`) against 5 aggregate trial observables (`ORR`, `Gr3 ALT`, `Gr3 HTN`, `AUCR_keto`, `AUCR_rif`):
     - Singular values: **`[2.88893, 1.15332, 1.06892, 0.54149, 0.0]`**
     - Effective rank: **`4 / 8`** (`nullspace_dimension = 4`, **`is_fully_identifiable = False`**)
     - Exact structural degeneracy: **`fu_A` has sensitivity norm `0.0`** (algebraically cancels in oral steady-state unbound exposure when clearance is parameterized as unbound `CL_int`).
2. **Real-Human Out-of-Sample Benchmark Audit (`0 / 11` independently validated):**
   - `fu_A = 0.08` vs real FDA Cabozantinib `0.01` → **`8.0×` mismatch** (`OUTSIDE_2FOLD_ASSUMED_MISMATCH`)
   - Ketoconazole `AUCR` = `1.95×` vs real `1.38×` → over-predicted `+41%`
   - Nivolumab `CL = 0.0085 L/h` & `Vss = 7.92 L` → **`CIRCULAR_INPUT_ANCHOR`** (copied inputs, NOT validation!)
   - CheckMate 9ER `ORR` = `81.2%` vs real `55.7%` → **`OVERPREDICTED_BY_25_PTS`** (plus histology mismatch: aRCC vs NSCLC!)
   - CheckMate 9ER `Gr3+ HTN` = `2.5%` vs real `13.0%` → **`OUTSIDE_2FOLD_UNDERPREDICTED`** (`HYP-005`)
   - CheckMate 9ER `Gr3+ ALT` = `5.0%` vs `5.0%` → **`CALIBRATED_FIT_NOT_OUT_OF_SAMPLE`**
   - NSCLC Pneumonitis `N=40` (`1/40 = 2.5%`) → 95% Wilson CI **`[0.4%, 12.9%]`** (`LOW_POWER`)
   - HARMONi-2 `mPFS` (`11.14 mo` NSCLC vs `16.5 mo` aRCC anchor) → **`INDICATION_MISMATCH_CAVEAT`**

---

## Critique 3: *"Your biological model oversimplifies tumour behaviour."*

**Verdict: Completely true — we built a new multiscale module (`src/oncovex8/spatial_tumour.py`) to quantify what the well-mixed ODE misses:**

1. **3-Shell Radial Diffusion-Reaction Tumour (Normoxic Rim / Hypoxic Mantle / Necrotic Core):**
   - Fickian attenuation (Thiele modulus) + MDSC + CAF/TGF-β stromal exclusion + antigen-loss immune escape (`R_esc`).
   - 180-day result (`35.0 → 6.315 cm³`, `dD = -43.49%`): **viable rim `1.319 cm³`, hypoxic mantle `3.228 cm³` (dominates residual viable disease!), necrotic core `1.768 cm³`**, `MDSC 1.557×`, `CAF 1.436×`, `resistant+escape = 21.3%` (`immune escape 3.5%`).
2. **4-Lesion Heterogeneous Virtual Human Patient:**
   - Primary Lung `-44.3%` (`PR`), Liver Met `-34.8%` (`PR`), Contralat Lung Met `-45.8%` (`PR`), Bone/LN Met **`-29.4%` (`SD`)** — showing how a single well-mixed sphere hides organ-specific drug/immune exclusion.
3. **Discrete-Cell Stochastic Birth-Death (`N=200` trajectories, 100k `S` + 10 `R` cells, 180 d):**
   - `true_extinction_cure = 0.0%`, `evolutionary_rescue (>100 R cells) = 0.0%`, **`median final R = 11.0 cells` (`p90 = 23.0`)** — demonstrating persistent smoldering rare-cell risk impossible to count in continuous ODEs.

---

## Critique 4: *"Your conclusions exceed what your simulations demonstrate."*

**Verdict: Fair criticism — accepted without qualification.**

What this repository **actually demonstrates**:
- Reproducible numerical software engineering (`0.0 L/h` flow closure, `1.17e-13` Drug A drift, `66+` automated tests, SHA-256 provenance).
- Transparent exploration of *conditional mathematical hypotheses* under explicitly stated priors (e.g., CYP3A4 vs renal+UGT DDI trade-offs, pan-TGF-β trough risk, adaptive dosing under fitness costs).

What this repository **does NOT demonstrate**:
- It does **NOT** prove that `ONCOVEX-X` or `ONCOVEX-X2` is safe, effective, optimal, or clinically viable.
- It does **NOT** validate any drug-response percentage (`"81.2% ORR"` or `"90% 7-organ win"` are artifacts of small synthetic cohorts with assumed parameters, **not** clinical probabilities).
- It does **NOT** replace wet-lab pharmacology, animal toxicology, patient-level clinical IPD calibration, or physician judgment.
