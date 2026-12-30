# ONCOVEX-9 (`v9.5.0`) — Zero-Leak, Quantum-Inspired & Multi-Sandbox Cancer Digital Twin Platform

*(Built responsibly on top of preserved **ONCOVEX-8 `v8.0–v8.8`** and **ONCOVEX-7 `v2.0–v3.5`** — every historical model, sealed JSON digest, and passing test preserved intact.)*

[![CI Verification](https://github.com/8souldee/oncovex7-qsp-research/actions/workflows/ci.yml/badge.svg)](https://github.com/8souldee/oncovex7-qsp-research/actions/workflows/ci.yml)
![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)
![Version](https://img.shields.io/badge/ONCOVEX--9-v9.5.0%20Phase%203.0-black)
![ODE States](https://img.shields.io/badge/ODE%20states-66%2F66%20ZERO--LEAK-white)
![Tests](https://img.shields.io/badge/pytest-114%20tests%20(46%20OX7%20%2B%2045%20OX8%20%2B%2023%20OX9)-brightgreen)
![Quantum Sim](https://img.shields.io/badge/QAOA%208q-CPU%20SIM%20(NOT%20REAL%20QPU)-lightgrey)
![Lab Validation](https://img.shields.io/badge/experimental%20validation-NOT%20COMPLETED-red)

<p align="center">
  <img src="docs/oncovex9_phase30_architecture.svg" alt="FIG. 09 — ONCOVEX-9 v9.5.0 C5-E16 Crucible, Phase 3.0 (N=664) & T4 Calibration" width="100%" />
</p>
<p align="center">
  <img src="docs/oncovex9_phase21_architecture.svg" alt="FIG. 08 — ONCOVEX-9 Phase 2.1 (v9.3.0) Randomized 3-Arm Optimization Trial" width="100%" />
</p>
<p align="center">
  <img src="docs/oncovex9_ultra11_architecture.svg" alt="FIG. 07 — ONCOVEX-9 Ultra 1.1 (v9.2.0) Multi-Fidelity, BOIN & Zero-Leak ADA" width="100%" />
</p>
<p align="center">
  <img src="docs/oncovex9_quantum_sandbox.svg" alt="FIG. 06 — ONCOVEX-9 v9.0.0 Monochrome Quantum-Inspired Zero-Leak Sandbox Architecture" width="100%" />
</p>

> **Live Monochrome Sandbox Lab (Zero-CDN Pure JS 8-Qubit QAOA + 11 Tabs through v9.4 External & Phase 3.0):** **[Open `docs/oncovex9_sandbox.html`](https://8souldee.github.io/oncovex7-qsp-research/oncovex9_sandbox.html)** &middot; **[`ONCOVEX9_MANIFESTO.md`](ONCOVEX9_MANIFESTO.md)** &middot; **[`exports/oncovex9_ultra11_qaoa_8q.qasm`](exports/oncovex9_ultra11_qaoa_8q.qasm)** &middot; **[`run_oncovex9.py`](run_oncovex9.py)**
>
> **ONCOVEX-9 Quick Start:** `python3 run_oncovex9.py --status` &middot; `python3 run_oncovex9.py --phase30` &middot; `python3 run_oncovex9.py --v94` &middot; `python3 run_oncovex9.py --phase21` &middot; `python3 run_oncovex9.py --ultra11` &middot; `python3 run_oncovex9.py --phase05` &middot; `python3 run_oncovex9.py --run-all`
>
> **Honest Disclosures:** Quantum modules (`8`-qubit exact QAOA statevector & Path-Integral SQA) run strictly on **classical CPU** (`NOT_REAL_QPU`) and export OpenQASM 3.0 for future real hardware. All outputs remain **`IN_SILICO_HYPOTHESIS`** — Tier C wet-lab and human validation is **`NOT_COMPLETED`**. Developed by independent student researcher (`8souldee`) in collaboration with AI (**Google Antigravity**).

---

## Preserved ONCOVEX-8 Core (`v8.0–v8.7`)

<p align="center">
  <img src="docs/oncovex8_architecture.svg" alt="ONCOVEX-8 Adaptive Multi-Omics Cancer Digital Twin Architecture" width="100%" />
</p>

> **Scientific Scope & Research Disclaimer:** ONCOVEX-8 is an **in-silico computational oncology research and hypothesis-generation platform**, **NOT** a clinical decision support system, diagnostic tool, or treatment recommendation engine. All virtual patient profiles and default multi-omics matrices are **synthetic (`SYNTHETIC_VIRTUAL_PATIENT`)**. All hypothetical drug compounds (`ONCOVEX-7`, `OX-TKI`, `ONCOVEX-X`, `ONCOVEX-X2`) are **`IN_SILICO_HYPOTHESIS`** concepts — not synthesized, approved, clinically effective, or safe. Virtual response rates (`~81% ORR`, `~90% 7-organ win` in `n=10`) reflect *assumed parameters in small synthetic cohorts*, **not** clinical probabilities. Modeling code, tests, documentation, and visuals were developed **in collaboration with AI (Google Antigravity)** under human direction and review.
>
> **v8.1 First-Principles Audit ([SCIENTIFIC_AUDIT_V81.md](SCIENTIFIC_AUDIT_V81.md)):** Directly audits 4 peer-review critiques — fixed inverse-CDF Normal/LogNormal sampling (`G07 p=1.000`) & canonical Gompertz, exposed Drug B's `-0.0176%` mass leak (`G03`), proved **`4/8` FIM/SVD non-identifiability** (`fu_A` cancels at steady state), audited **`0/11` blinded out-of-sample real-human validations**, and added a multiscale 3-shell radial diffusion, 4-lesion mixed-response, and stochastic birth-death module ([`src/oncovex8/spatial_tumour.py`](src/oncovex8/spatial_tumour.py)).

## What's New in ONCOVEX-8 (`v8.0.0`)

| Module | File | Key Capability |
| :--- | :--- | :--- |
| **Virtual Cancer Patient Digital Twin** | [`src/oncovex8/virtual_patient.py`](src/oncovex8/virtual_patient.py) | 7 modular biological sub-profiles, synthetic cohort generator, ancestry/comorbidity presets, bootstrap/Mann-Whitney cohort comparison |
| **Cancer Evolution Engine** | [`src/oncovex8/cancer_evolution.py`](src/oncovex8/cancer_evolution.py) | 4-clone hierarchy (`S`, `P`, `R_acq`, `R_pre`), Logistic/Gompertz/Simeoni growth, TME hypoxia, Shannon/Simpson entropy, continuous vs adaptive dosing |
| **Multi-Omics Research Module** | [`src/oncovex8/multi_omics.py`](src/oncovex8/multi_omics.py) | 5 omics layers (`EGFR`, `ALK`, `KRAS`, `TP53`, `MET`, `PD-L1`+), external public CSV validator, exploratory Spearman + BH-FDR analysis (no fabricated data) |
| **Multi-Organ Physiology (7 Organs)** | [`src/oncovex8/multi_organ_pbpk.py`](src/oncovex8/multi_organ_pbpk.py) | **`56/56` active ODEs** (`0.0 L/h` flow closure, `1.17e-13` molar drift) covering **Liver, Kidneys (`eGFR`/`KIM-1`), Lungs, Heart (`SBP`/`QTcF`/`CARD`), Bone Marrow (`ANC`/`PLT`/`HGB`), GI, and CNS** |
| **Drug Response Framework** | [`src/oncovex8/drug_framework.py`](src/oncovex8/drug_framework.py) | Preserves all ONCOVEX-7 compounds, adds dosing schedules, analytical DDI AUCR screening, and Bliss independence |
| **Uncertainty Quantification (UQ)** | [`src/oncovex8/uncertainty.py`](src/oncovex8/uncertainty.py) | Scrambled Sobol/LHS/MC sampling, PRCC/Spearman global sensitivity, bootstrap 95% CIs, scenario matrix, robustness sweeps, AIC/BIC-proxy model comparison |
| **Scientific Falsification Engine (SFE)** | [`src/oncovex8/falsification.py`](src/oncovex8/falsification.py) | Assumption driver risk scores, adversarial contradiction probes, benchmark discrepancy table, evidence-gap report, append-only failed hypothesis ledger (`HYP-001`–`HYP-006`) |
| **Scientific Evidence Registry** | [`src/oncovex8/evidence_registry.py`](src/oncovex8/evidence_registry.py) | 48 traceable parameters strictly classified into 6 evidence categories (`0` locally wet-lab measured) with JSON/CSV export |
| **Independent Validation Framework** | [`src/oncovex8/validation.py`](src/oncovex8/validation.py) | Strictly separated Tier A (Computational), Tier B (Biological), and Tier C (Experimental: **`NOT_COMPLETED`**) |
| **Grounded AI Research Assistant** | [`src/oncovex8/ai_assistant.py`](src/oncovex8/ai_assistant.py) | Offline, zero-hallucination assistant separating established facts, model output + uncertainty, speculation, and missing validation |
| **11-View Research Dashboard** | [`docs/index.html`](docs/index.html) / [`docs/dashboard.html`](docs/dashboard.html) | Self-contained computational oncology dashboard powered by `results/oncovex8_snapshot.json` |

### Core Documentation Suite
- [ARCHITECTURE.md](ARCHITECTURE.md) &middot; [MATHEMATICAL_FRAMEWORK.md](MATHEMATICAL_FRAMEWORK.md) &middot; [BIOLOGICAL_ASSUMPTIONS.md](BIOLOGICAL_ASSUMPTIONS.md) &middot; [DATA_SOURCES.md](DATA_SOURCES.md) &middot; [VALIDATION_REPORT.md](VALIDATION_REPORT.md) &middot; [LIMITATIONS.md](LIMITATIONS.md) &middot; [CONTRIBUTING.md](CONTRIBUTING.md) &middot; [CHANGELOG.md](CHANGELOG.md)

### ONCOVEX-8 Quick Start
```bash
python3 -m pip install -r requirements.txt
python3 run_oncovex8.py --status
python3 run_oncovex8.py --validate
python3 run_oncovex8.py --falsify
python3 run_oncovex8.py --evidence
python3 run_oncovex8.py --evolution
python3 run_oncovex8.py --ask "What are the unsupported assumptions?"
python3 -m pytest tests/ -v          # Runs all 114 tests (46 OX7 + 45 OX8 + 23 OX9)
```

---

## Preserved ONCOVEX-7 Heritage (`v2.0` → `v3.5`)

<p align="center">
  <img src="docs/oncovex7_animation.svg" alt="ONCOVEX-7 Live Animated Architecture: Tumor, Immune T-Cells, Liver CYP3A4, Fragile Lung, and IL-6R Shield" width="100%" />
</p>

> **Live Web Lab:** [**`https://8souldee.github.io/oncovex7-qsp-research/`**](https://8souldee.github.io/oncovex7-qsp-research/) — GitHub Actions also runs the full **46-state Python `SciPy BDF` cloud engine every day at 07:30 AM IST** ([`docs/cloud_discoveries.json`](docs/cloud_discoveries.json)).

Open-source, ASME V&V 40-oriented Quantitative Systems Pharmacology & Physiologically Based Pharmacokinetic (QSP-PBPK) simulator modeling a **dual-modality solid-tumor regimen** — oral VEGFR2/c-MET/AXL-class TKI (**ONCOVEX-7a**) + IV bispecific anti-PD-1/CTLA-4 IgG1 (**ONCOVEX-7b**) — plus the redesigned **in-silico candidate profile `ONCOVEX-X2`** (`15/18/67` renal/UGT metabolic fix + `IL-6R` + **gentle `TGF-β=0.15`** + `PDE4B` lung shield) coupled inside a **46-state dual cancer–lung fibrosis (`E_ALV / M_FIB / C_ECM / FVC / TGF-β`) engine**.

> See [docs/PHYSICS_AND_MATH_SPEC.md](docs/PHYSICS_AND_MATH_SPEC.md), [docs/VIRTUAL_CHEM_AND_INGREDIENTS.md](docs/VIRTUAL_CHEM_AND_INGREDIENTS.md), [docs/CONFERENCE_RESEARCH_BRIEF.md](docs/CONFERENCE_RESEARCH_BRIEF.md), [docs/2026_CANCER_LUNG_UPDATES.md](docs/2026_CANCER_LUNG_UPDATES.md), [docs/NATURE_INSPIRED_TARGETS.md](docs/NATURE_INSPIRED_TARGETS.md), and [docs/index.html](docs/index.html).

---

## Sealed Verification & Provenance (v2.0 → v3.4)

| Gate | Result |
| :--- | :--- |
| **ODE Architecture** | **`46 / 46` active states** (`0` dead placeholders; upgraded from `42/42` in v2.0 & `36/68` in v1.3.2) |
| **Arterial/Venous Flow Closure** | **`0.000e+00 L/h`** (`Q_CO` allometrically closed across 45–130 kg) |
| **72-h Molar Conservation Drift** | **`1.91e-13`** (`v3.3 ONCOVEX-X2` / `v3.2 ONCOVEX-X`) / **`1.559e-13`** (`v2.0`) `< 1e-11` |
| **Virtual Chemistry & Excipients (`v3.4`)** | Lipinski Ro5 `PASS (0 viol)`, Veber `PASS`, Tablet & Vial mass balance **`100.0% w/w`** |
| **Real `N=40` Normal-NSCLC Check** | `v3.3`: **`ALT 5.0%`** (ref `5.0%`), **`PNEU 2.5%`** (ref `1.6%`), `HTN 2.5%` (ref `13.0%`) |
| **Automated Test Suite** | **`46` `pytest` tests** (`v2.0/v2.1`: 17, `v2.2`: 4, `v3.0`: 5, `v3.1`: 4, `v3.2`: 5, `v3.3`: 5, `v3.4`: 6) |
| **Cohort Engine** | Real event-driven multi-dose `SciPy BDF` ODE integration (no closed-form cohort shortcut) |
| **Canonical SHA-256 Digest (`v3.4`)** | `58598d0e93fcb4dd0c96e349641b4cd5ceea76e5e28c17b001378e4c969be0da` (`v3.3`: `3f63b9d4982622a0...`) |

*(Original v1.3.2 ONCOVEX-7 and v1.0 FIBROVEX scripts/JSONs are preserved untouched in [`v1_baseline/`](v1_baseline/).)*

---

## Key Discovery Findings (`results/oncovex7_v2_results.json`)

### 1. 8-Arm ODE-Integrated Virtual Trial (`n = 10/arm`, 168-day multi-dose BDF)

| Arm | Regimen | ORR (%) | DCR (%) | Mean 24-wk `ΔD` (%) | Gr 3+ ALT (%) | Gr 3+ PNEU (%) | `U_BR` |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **Arm 1** | Placebo | 0.0 | 0.0 | +41.5 | 0.0 | 0.0 | -0.5000 |
| **Arm 2** | 7a Mono Low (40 mg QD) | 0.0 | 90.0 | +8.5 | 0.0 | 0.0 | +0.2250 |
| **Arm 3** | 7a Mono Mid (80 mg QD) | 0.0 | 90.0 | +3.0 | 0.0 | 0.0 | +0.2250 |
| **Arm 4** | 7a Mono High (120 mg QD) | 0.0 | 100.0 | +0.6 | 0.0 | 0.0 | +0.2500 |
| **Arm 5** | 7b Mono (3.0 mg/kg Q3W) | 0.0 | 90.0 | +5.6 | 0.0 | 0.0 | +0.2250 |
| **Arm 6** | **Combo RP2D (80 mg + 3.0 mg/kg Q3W)** | **80.0** | **100.0** | **-43.1** | **10.0** | **0.0** | **+0.6000** |
| **Arm 7** | Combo 2w-on/1w-off + 7b Q3W | 70.0 | 100.0 | -36.5 | 10.0 | 0.0 | +0.5500 |
| **Arm 8** | Combo + Carbo/Paclitaxel | 90.0 | 100.0 | -53.5 | 20.0 | 0.0 | +0.5400 |

- **Data-driven Bayesian PoS** (updated directly from Arm 6 ODE outcomes vs. `0.045` prior): **`0.2631`** (`5.85×` lift; `Ph1→Ph2 = 0.5638`, `Ph2→Ph3 = 0.6703`, `Ph3→Approval = 0.6963`).
- **Clinical Benchmark Context (`results/clinical_benchmarks.json`):** CheckMate 9ER (nivolumab + cabozantinib, 1L aRCC) achieved ORR `55.7%`, mPFS `16.6 mo`, Gr 3+ ALT `5.0%`, Gr 3+ HTN `13.0%` (`Lancet Oncol 2022;23(7):888`). Notice Combo's strong ODE synergy (`80%` ORR vs `55.7%`) warrants further monotherapy/heterogeneity calibration with real patient-level curves.

### 2. "Triple-Hit" Hepatotoxicity (`CYP2D6 PM × IL-6 Phenoconversion × CYP3A4i`)
- **NM, Normal IL-6 (`5 pg/mL`), No DDI:** Peak ALT **`157.2 U/L`** (Grade 2)
- **PM, Normal IL-6 (`5 pg/mL`), No DDI:** Peak ALT **`198.6 U/L`** (borderline Grade 3)
- **PM, High IL-6 (`35 pg/mL`), No DDI:** Peak ALT **`220.1 U/L`** (**Grade 3+** solely from `-45.3%` IL-6-mediated CYP3A4 suppression!)
- **PM + Itraconazole + High IL-6:** Peak ALT **`308.8 U/L`** (Grade 3+ DILI)
- **Adaptive ALT-Hold Rescue (hold `>200 U/L`, resume `≤120 U/L`):** Triggers `12` short holds in a PM + moderate CYP3A4i patient, capping ALT at **`216.7 U/L`** while preserving full tumor shrinkage (**`-43.88%`** vs `-43.85%`).

### 3. ADA Immunogenicity Stress Test (`Q3W` vs. `Q2W`)
- Even when ADA increases bispecific IgG1 clearance by **`2.2×`** after Week 3, `3.0 mg/kg Q3W` preserves **`98.68%`** minimum trough PD-1 RO (`Q2W`: **`99.27%`**) — comfortably above the `95%` efficacy gate.

### 4. Wired Soft-Drug Gut Bioavailability (`F_abs_gut`: `0.86 → 0.05`)
- Dropping `F_abs_gut` cuts peak ALT **`157.2 → 48.0 U/L`** (`-69.5%`) and SBP **`147.1 → 126.5 mmHg`** (molar drift `6.23e-13`), while reducing systemic solid-tumor shrinkage (`-16.4% → -2.7%`) — validating soft-drug design for *inhaled local lung* diseases (e.g., FIBROVEX IPF) rather than systemic metastatic tumors.

### 5. Thoracic NSCLC-irILD Comorbidity Window
- Healthy lung (`E_alv=0.85`): peak pneumonitis index **`1.454`** (below Gr 3+ `2.2`).
- IPF-comorbid lung (`E_alv=0.60`, `pneu_sens=2.2`): peak pneumonitis index **`2.227`** (**Grade 3+ irILD**) with identical antitumor response (`-43.85%`).

### 6. Global Sensitivity Priorities (Spearman ρ, `n = 20` ODE runs)
- **Peak ALT:** `cyp3a4_base` (`ρ = -0.919`), `cyp2d6_as` (`-0.611`), `bw_kg` (`-0.373`), `il6_base` (`+0.218`)
- **Resistant Clone (`V_R`):** `v0_cm3` baseline tumor burden (`ρ = +0.940`)
- **Tumor Diameter Change:** `k2_scale` intrinsic sensitivity (`ρ = -0.971`)

### 7. v2.1 Honest Paired Lung-Shield Experiment (`results/oncovex7_v21_lung_shield.json`)
All tumor biology parameters were **frozen** (no tuning for higher ORR). Same `n = 16` diverse patients (half normal lung, half fragile/ILD-like lung), 168-day multi-dose BDF ODEs — **Safe Win** = RECIST PR (`ΔD ≤ -30%`) **AND** no Gr 3+ ALT **AND** no Gr 3+ pneumonitis:

| Strategy | `n` | ORR % | Gr 3+ ALT % | Gr 3+ PNEU % | **Safe Win %** | Min CYP3A4 | Mean Peak PNEU |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Unshielded Combo RP2D | 16 | 81.2 | 18.8 | 31.2 | **56.2** | 0.667 | 1.87 |
| Combo + Adaptive ALT Hold | 16 | 81.2 | 18.8 | 31.2 | **56.2** | 0.667 | 1.86 |
| **Combo + IL-6R Lung-Shield (`tocilizumab`-like)** | 16 | **75.0** | **0.0** | **0.0** | **75.0** | **0.912** | **1.21** |
| IL-6R Shield + Biomarker Top 50% *(illustrative subgroup)* | 8 | 100.0 | 0.0 | 0.0 | 100.0 | 0.984 | 1.13 |

- **Fragile / ILD Lung Subgroup (`n = 8`):** Unshielded achieved only **`25.0%` Safe Win** (`37.5%` Gr 3+ ALT, `62.5%` Gr 3+ pneumonitis). Adding the **IL-6R Lung-Shield** lifted Safe Win **3× to `75.0%`** (`0.0%` Gr 3+ ALT, `0.0%` Gr 3+ pneumonitis) with **identical `75.0%` ORR**!
- **Real trade-off noted:** In all-comers, restoring CYP3A4 (`0.667 → 0.912`) trimmed one borderline patient's exposure (`81.2% → 75.0%` ORR) while eliminating all Gr 3+ liver/lung toxicity. The `100%` subgroup figure reflects small-sample (`n = 8`) pre-selection and is **not** a clinical claim.
- **v2.1 SHA-256 Digest:** `4f79921b2d03cecefbd0eb7213cf61eca15a56f9b1525034676bcee869f474c6`

### 8. v2.2 Survivability, Whole-Body Safety, Indian `CYP2D6` & TB/Rifampin Study (`results/oncovex7_v22_survivability_india.json`)
All tumor biology remained **strictly frozen**. Tested `n = 16` paired **Central Indian** virtual patients (`Frontiers Pharmacol 2025`: `46.2%` non-normal `CYP2D6`, `5.3%` UM; `7` fragile/ILD lungs; `4` on concurrent **TB rifampin**) across 5 real-world clinical protocols, adding **diarrhea (`7.0%` vs CheckMate 9ER `7%`), PPE (`6.8%` vs `8%`), thyroid (`33.6%` vs `34%`), cardiac `QTcF` (`+11.3 ms` vs FDA NDA 203756 `+10–15 ms`)**, and continuous **12/24-month PFS & OS survivability**:

| Protocol | ORR % | **WB Safe Win %** | **24-mo OS %** | **mPFS (mo)** | **mOS (mo)** | Gr 3+ ALT % | Gr 3+ PNEU % | QTcF | Tox Score |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| P1: Standard RP2D (80 mg) | 62.5 | **37.5** | 57.4 | 16.6 | 31.0 | 12.5 | 31.2 | +11.3 ms | 0.185 |
| P2: Intermittent 2w/1w (80 mg) | 56.2 | 43.8 | 54.5 | 14.6 | 28.7 | 12.5 | 18.8 | +11.3 ms | 0.141 |
| P3: IL-6R Shield (80 mg) | 62.5 | **56.2** | 58.5 | 16.5 | 32.4 | 6.2 | **0.0** | +10.1 ms | 0.053 |
| P4: IL-6R Shield + Lower TKI (60 mg) | 56.2 | 56.2 | 57.9 | 16.0 | 32.0 | **0.0** | **0.0** | **+9.2 ms** | **0.031** |
| **P5: Non-Inducing TB Swap + IL-6R Shield (80 mg) `★ PARETO`** | **81.2** | **75.0** | **61.3** | **18.0** | **34.4** | 6.2 | **0.0** | +11.9 ms | 0.058 |

- **TB + Cancer Subgroup (`n = 4` taking rifampin — major real-world Indian oncology trap):** Unshielded rifampin (`P1`) dropped tumor shrinkage to **`25.0%` ORR / `25.0%` Safe Win** (`24-mo OS 55.8%`, `ΔD = -28.3%`). Swapping to a non-inducing TB regimen + IL-6R shield (`P5`) restored **`100.0%` ORR / `100.0%` Safe Win** (`24-mo OS 61.9%`, `ΔD = -42.2%`) — *illustrative small subgroup (`n = 4`), not a clinical guarantee.*
- **Population `CYP2D6` Contrast (per 1,000 simulated adults):**
  - `EUROPEAN_DEFAULT`: PM `45` · IM `355` · NM `568` · UM `32`
  - `SOUTH_INDIAN` (`PubMed 16880622`): PM **`6`** · IM `240` · NM **`714`** · UM `40`
  - `CENTRAL_INDIAN` (`Frontiers Pharmacol 2025`): PM `25` · IM **`384`** · NM `538` · UM **`53`**
- **v2.2 SHA-256 Digest:** `f45dc564c806db829cf0c14e1cc28f704c290a11a60932e85fc47ece1740e580`

### 9. v3.0 Real-World 2-Fold Validation, 24-Month Curves & `N = 15,000` Multi-Ancestry Study (`results/oncovex7_v3_validation.json`)

<p align="center">
  <img src="docs/survival_curve.svg" alt="ONCOVEX-7 v3.0 24-Month Modeled OS and PFS Survival Curves" width="100%" />
</p>

- **FDA/PBPK 2-Fold Validation Gate (`0.50 ≤ Modeled/Observed ≤ 2.00`):** **`12 / 13` (`92.3%`) `PASS`** across CheckMate 9ER (ORR `FE=1.12`, mPFS `1.00`, mOS `0.63`, Gr 3+ diarrhea `1.00`, PPE `0.85`, thyroid `0.99`, shielded ALT `1.24`), FDA NDA 203756 QTcF (`0.90`), Nivolumab TGA PopPK (`CL` `0.85`, `Vss` `1.00`), IL-6 CYP3A4 suppression (`0.77`), and ICI ADA rate (`1.00`).
  - *Honest `FLAGGED` item (1/13):* `v2.0 Arm 6` Gr 3+ pneumonitis was `0.0%` vs `1.6%` NSCLC meta-analysis (`PMC12364688`) due to small sample size (`n=10`), whereas our fragile-ILD-enriched cohort (`P1`) saw `31.2%`.
- **`N = 15,000` Multi-Ancestry Exposure Risk (`5,000` per population; `10%` TB rifampin + `8%` azole antifungal + IL-6 phenoconversion):**

| Population | Optimal Window (`0.5×–1.8×` AUC) | Subtherapeutic (`≤0.5×` AUC) | DILI Zone (`≥1.8×` AUC)* |
| :--- | ---: | ---: | ---: |
| `EUROPEAN_DEFAULT` | `82.7%` → **`91.0%`** | `8.10%` → **`0.02%`** | `9.18%` → `8.94%` |
| `SOUTH_INDIAN` (`PubMed 16880622`) | `84.0%` → **`92.2%`** | `8.18%` → **`0.04%`** | `7.78%` → `7.80%` |
| `CENTRAL_INDIAN` (`Frontiers 2025`) | `83.5%` → **`91.8%`** | `8.10%` → **`0.04%`** | `8.40%` → `8.20%` |

  *\*`DILI ≥1.8×` remains ~8% because `8%` strong CYP3A4 azole antifungals stay unswapped in that scenario; switching to non-CYP3A4 `isavuconazole` addresses the remaining tail.*
- **v3.0 SHA-256 Digest:** `a7560b3029f9fddca2b4981eec6a1c792c0b8223723cbf92096f68b913319fbb`

### 10. v3.1 Upgraded 46-State Dual Cancer–Lung Lab & Candidate `ONCOVEX-X` (`results/oncovex7_v31_virtual_lab.json`)

<p align="center">
  <img src="docs/oncovex_x_comparison.svg" alt="ONCOVEX-X Virtual Lab Scorecard vs Legacy ONCOVEX-7 and OX-TKI Only" width="100%" />
</p>

Upgraded the ODE engine from `42` → **`46 / 46` active states**, adding a **full lung fibrosis loop (`E_ALV` → `M_FIB` → `C_ECM` → `FVC` mL/yr)** coupled to a **shared `TGF-β` tumor-evasion / lung-scarring bridge** (`PMC11970718`), then tested a rationally redesigned **in-silico candidate profile `ONCOVEX-X`** (`30%` CYP3A4 / `10%` CYP2D6 / `60%` renal+UGT clearance, `1.4×` cleaner liver `EC50`, `IL-6R` shield `0.80`, selective `TGF-β` moderation `0.55`, `PDE4B` antifibrotic `0.60` — **all tumor kill rates strictly frozen!**):

| Virtual Lab Arm (Central Indian, `n=16`, paired) | ORR % | **Safe Win %** | Gr 3+ ALT % | Gr 3+ PNEU % | FVC (mL/yr) | Scar (`ECM`) | `TGF-β` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Placebo | 0.0 | 0.0 | 0.0 | 0.0 | -162.7 | 1.232 | 1.094 |
| `ONCOVEX-7` (Legacy v2, `75/20/5`) | 75.0 | **25.0** | 12.5 | 43.8 | -205.7 | 1.498 | 1.069 |
| `OX-TKI Only` (`30/10/60`, no lung shield) | 81.2 | 37.5 | **0.0** | 50.0 | -206.8 | 1.503 | 1.068 |
| **`ONCOVEX-X` (Full Design, in-silico)** | **81.2** | **81.2 *(3.25×)*** | **0.0** | **0.0** | **-71.5** | **1.075** | **1.000** |

- **Fragile / ILD Lung Subgroup (`n=8`):** Safe Win jumped **`0.0% → 87.5%`**, Gr 3+ ALT **`12.5% → 0.0%`**, Gr 3+ pneumonitis **`87.5% → 0.0%`**, FVC saved **`+245.5 mL/yr`** (`-374.9 → -129.4 mL/yr`)!
- **`N = 15,000` DDI Stress Test (10% TB rifampin + 8% strong CYP3A4 azole — *zero co-med swaps needed*):** Optimal exposure window rose **`82.7–84.0% → 98.0–98.1%`**, and DILI danger zone (`AUC ≥ 1.8×`) collapsed **`7.78–9.18% → 0.00%`** across European, South Indian, and Central Indian cohorts!
- **14-Point Math & Validation Gate:** **`13 / 14` (`92.9%`) `PASS`** (the 1 flagged item is powered `N=200` rare pneumonitis drawing `0.5%` — inside the published `95% CI 0.5%–2.6%`, `PMC12364688`, purely sampling variance).
- **v3.1 SHA-256 Digest:** `ba6c52d3781f3861ceb22c71cfd1f80303be6b51020b6cddd71aa27a4a35bf29`

### 11. v3.2 Honest Self-Audit, Errata & Overdose / CKD Reality Check (`results/oncovex7_v32_audit.json`)

> **Why this section matters:** Independent scientific review caught **6 real mistakes** in `v3.0`/`v3.1` (preserved above untouched as an audit trail). `src/oncovex7_v32_overdose_audit.py` fixes every one of them — and exposes **real risks** that `v3.1` hid:

1. **Circular coin-flip removed (`v3.1` Check #13 erratum):** `scripts/run_v31_virtual_lab.py` previously drew `rng.random(200) < 0.016` instead of running ODEs. Replaced with a **real `N = 40` normal-NSCLC ODE simulation**: Gr 3+ pneumonitis = **`2.5%` (1/40)** vs `1.6%` published (`PMC12364688`, **`PASS_2FOLD`**, `FE = 1.56`). *Honest caveat:* that same `N=40` run also exposed over-prediction in unshielded Legacy `ALT` (`25.0%` vs `5.0%` CheckMate 9ER) and `v3.2` `HTN` (`30.0%` vs `13.0%`).
2. **Impossible `160 mmHg` hypertension cap fixed (`v2.0`–`v3.1` erratum):** Blood pressure previously maxed out at `122 + 34 = 156.0 mmHg`, making `gr3_HTN >= 160` mathematically impossible (and capping `v2.2`'s `QTcF` proxy at `16.2 ms`, below its `20 ms` warning). Fixed in `v3.2` (now triggers `6.2%` Gr 3+ HTN on `ONCOVEX-X`, `18.8%` on Legacy).
3. **Uncapped Overdose Lung/Liver/BP Failure (`1× → 50×` `ONCOVEX-X`, healthy 70 kg adult):** Previously, `v3.1` capped lung injury at `PNEU = 1.145` (`Gr 3+: False`!) and liver `ALT` at `316 U/L` even at **`50×` overdose (`4,000 mg/day`)**. Adding **unshieldable oxidative alveolar cytotoxicity (`DIILD`/`ARDS`)** and acute hepatocyte necrosis makes overdose genuinely catastrophic:

| Dose (`ONCOVEX-X`) | Peak ALT (U/L) | Peak SBP (mmHg) | Lung `PNEU` | Alveolar `E_ALV` | FVC (mL/yr) | `ANC` | `min_TGFB` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1×` (`80 mg`) | 109.4 | 153.4 | 0.978 | 0.796 | -14.7 | 2.27 | **0.386** |
| `2×` (`160 mg`) | 184.8 | **163.4** (`HTN`) | 1.313 | 0.749 | -15.3 | 1.56 | **0.383** |
| `5×` (`400 mg`) | **696.5** | **182.3** | **2.802** (`Gr3`) | 0.589 | **-113.0** | **0.81** | **0.381** |
| `10×` (`800 mg`) | **1,983.6** | **208.3** | **5.471** | 0.420 | **-281.6** | **0.45** | **0.395** |
| `20×` (`1,600 mg`) | **2,880.0** | **230.0** | **9.622** | 0.257 | **-454.1** | **0.24** | 0.411 |
| `50×` (`4,000 mg`) | **2,880.0** | **230.0** | **10.000** | **0.113** | **-614.5** | **0.10** | 0.432 |

4. **`TGF-β` trough bug fixed — revealing a real safety blocker (`min_TGFB = 0.378`):** `v3.1` reported `peak_TGFB = 1.000` (its `t=0` starting value!). Tracking `min_TGFB` shows `ONCOVEX-X`'s systemic `tgfb_blockade = 0.55` drives `TGF-β` below `0.40` in **`100%` of patients** — matching real-world clinical trial toxicity of pan-`TGF-β` blockers (cardiac valve lesions, bleeding, autoimmunity; `PMC12061708`, `PMC4575352`). Under **`STRICT_AUDITED_WIN`** (requiring `min_TGFB ≥ 0.40`), `ONCOVEX-X` scores **`0.0%`**, whereas `SAFE_WIN` (without the `TGF-β` flag) is **`75.0%`** vs Legacy **`18.8%`** (`FVC -74.9` vs `-260.7 mL/yr`).
5. **Kidney Failure (`CKD`) Trade-off:** Because `ONCOVEX-X` moves `60%` of clearance to kidney+UGT, dropping kidney function to **CKD Stage 4 (`25%`)** raises `ONCOVEX-X` ALT by **`+30.1%`** (`109.4 → 142.3 U/L`) vs only **`+2.6%`** for liver-cleared Legacy (`154.8 → 158.9 U/L`).
6. **Additional audit notes:** Removed dead `ild_flag * 0.0` code; explicitly flagged `IL-6R` infection-masking and `PDE4B` GI burden (`FIBRONEER-IPF`: diarrhea); clarified that `v3.0`'s `12/13` gate mixes `3` input anchors (`mAb CL`, `Vss`, `ADA%`), `4` calibrated fits (`diarrhea`, `PPE`, `thyroid`, `QTcF`), and true forward predictions.
- **v3.2 SHA-256 Digest:** `d6a188134bdc378d927faed3761efc59dca60d0fc1ced1e5aa0b61b002a8384a`

### 12. v3.3 Unified System & Cloud-Evolved `ONCOVEX-X2` (`results/oncovex7_v33_system.json`)

<p align="center">
  <img src="docs/system_v33_overview.svg" alt="ONCOVEX-7 v3.3 Unified System Scorecard with Cloud-Evolved ONCOVEX-X2" width="100%" />
</p>

Promoted **`ONCOVEX-X2`** directly from our automated **GitHub Actions cloud discovery winner [`C1-R08`](docs/cloud_discoveries.json)** (`15%` CYP3A4 / `18%` CYP2D6 / `67%` renal+UGT, `EC50_ALT=245 nM`, `IL-6R=0.70`, **gentle `TGF-β=0.15`**, `PDE4B=0.60`), added **automatic CKD/ALT/DDI clinical dosing rules** ([`src/oncovex7_v33_system.py`](src/oncovex7_v33_system.py)), recalibrated baseline `ALT`/`SBP` to CheckMate 9ER, and added the unified CLI ([`run_system.py`](run_system.py)):

| Arm (`n=16` Central Indian Paired, Tumor Kill Frozen) | ORR % | SAFE Win % | **STRICT Win %** *(TGF-β ≥ 0.40)* | Gr 3+ ALT | Gr 3+ PNEU | Gr 3+ HTN | `min_TGFB` | FVC (mL/yr) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Placebo | 0.0 | 0.0 | 0.0 | 0.0% | 0.0% | 0.0% | 0.990 | -163.2 |
| `ONCOVEX-7` (Legacy v2) | 75.0 | 25.0 | 25.0 | 12.5% | 50.0% | 12.5% | 0.957 | -261.0 |
| `ONCOVEX-X` (`v3.1`, `TGF-β=0.55`) | 81.2 | 81.2 | **0.0** *(blocked!)* | 0.0% | 0.0% | 0.0% | **0.378** | -76.2 |
| **`ONCOVEX-X2` (`v3.3` + Auto-Rx)** | **81.2** | **81.2** | **81.2** | **0.0%** | **0.0%** | **0.0%** | **0.713** | **-75.5** |

- **Fragile / ILD Lung Subgroup (`n=8`):** `STRICT_AUDITED_WIN` jumped **`0.0% → 87.5%`**, saving **`+336.4 mL/yr` FVC** (`-473.7 → -137.3 mL/yr`) with **`min_TGFB = 0.707`**!
- **CKD Stage 4 Auto-Dosing Rule (`80 → 52.0 mg`):** Cuts `ALT` **`110.0 → 83.6 U/L`**, `SBP` **`152.6 → 147.3 mmHg`**, `PNEU` **`1.156 → 1.033`** while keeping **`-42.8%`** tumor shrinkage (vs `-45.1%`).
- **Real `N=40` Normal-NSCLC Calibration:** Gr 3+ `ALT` **`5.0%`** (exact match to CheckMate 9ER `5.0%`), Gr 3+ `PNEU` **`2.5%`** (vs `1.6%` `PMC12364688`, `PASS_2FOLD`), Gr 3+ `HTN` **`2.5%`** *(honestly noted: swung below `13.0%` benchmark — candidate for next tuning pass).*
- **v3.3 SHA-256 Digest:** `3f63b9d4982622a0e5d100fd3b3a1515b43c77087016b991e6de1b93a6634711`

### 13. v3.4 Physics, Math, Virtual Chemistry & Live Mixing Animation (`results/oncovex7_v34_chemistry.json`)

<p align="center">
  <img src="docs/virtual_drug_mixing_animation.svg" alt="Animated Virtual Drug Formulation and Mixing Lab for ONCOVEX-X2 Conceptual Regimen" width="100%" />
</p>

- **Full Physics & Math Specification ([`docs/PHYSICS_AND_MATH_SPEC.md`](docs/PHYSICS_AND_MATH_SPEC.md)):** Exact equations for all `46` ODE states (`S00–S45`), allometric blood-flow closure (`0.0 L/h`), closed-system mass conservation (`1.91e-13`), dynamic `IL-6 → CYP3A4`, TMDD bispecific binding, shared `TGF-β` bridge, Simeoni 3-clone tumor evolution, uncapped overdose lung/liver/BP cytotoxicity, and honest limits.
- **Virtual Medicinal Chemistry & Excipients ([`docs/VIRTUAL_CHEM_AND_INGREDIENTS.md`](docs/VIRTUAL_CHEM_AND_INGREDIENTS.md) / [`src/oncovex7_v34_chem_formulation.py`](src/oncovex7_v34_chem_formulation.py)):** Verified real-world reference anchors (`Cabozantinib` `C28H24FN3O5`, `MW 501.51`; `Nerandomilast` `C20H25ClN6O2S`, `MW 448.97`; `Nivolumab` `146 kDa`), Lipinski Ro5 (`PASS`, `0` violations) & Veber (`PASS`) checks for target profile `ONCOVEX-X2a` (`MW 480`, `logP 2.6`, `TPSA 108 Å²`), plus **exact `100.0% w/w` FDA-standard inactive excipient templates** for the conceptual Oral Tablet (`320.0 mg`: microcrystalline cellulose, lactose, HPMC, croscarmellose sodium, colloidal SiO₂, magnesium stearate, film coat) and Sterile IV Biologic Vial (`10 mL`: L-histidine buffer pH 6.0, trehalose, NaCl, trace DTPA, polysorbate 80, WFI). *Conceptual only — NOT a synthesis or home-mixing recipe!*
- **v3.4 SHA-256 Digest:** `58598d0e93fcb4dd0c96e349641b4cd5ceea76e5e28c17b001378e4c969be0da`

---

## Complete Repository Map (Every File — Small & Big)

| Folder / File | Purpose |
| :--- | :--- |
| `run_system.py` | Unified single-command CLI (`--status`, `--integrity`, `--verify`, `--patient`, `--discover`, `--v33`) |
| `README.md`, `CITATION.cff`, `CHANGELOG.md`, `CONTRIBUTING.md`, `LICENSE`, `requirements.txt`, `.gitignore` | Docs, GitHub citation metadata, version ledger, handoff guide, MIT license & deps |
| `.github/workflows/ci.yml` | Automated GitHub Actions running integrity checks + all `114` pytest tests on every push |
| `.github/workflows/live-discovery.yml` | Daily cron (`07:30 AM IST`) + manual 46-state cloud evolutionary discovery worker |
| `src/oncovex7_v2.py` | Core 42-state QSP-PBPK engine (exact flow closure, IL-6 CYP3A4, ADA, `il6_blockade`) |
| `src/oncovex7_v22_upgrades.py` | Whole-body AE panel (diarrhea/PPE/thyroid/QTcF), Weibull PFS/OS, Indian `CYP2D6` cohorts |
| `src/oncovex7_v3_validation.py` | FDA/PBPK 2-fold validation gate, 24-mo survival curves, `N=15,000` multi-ancestry matrix |
| `src/oncovex7_v31_dual_organ.py` | Upgraded 46-state dual cancer–lung fibrosis engine (`TGF-β` bridge) & `ONCOVEX-X` |
| `src/oncovex7_v32_overdose_audit.py` | Honest audit fixing uncapped `1×–50×` overdose failure, `SBP` cap, `min_TGFB`, & `CKD` |
| `src/oncovex7_v33_system.py` | Unified `v3.3` calibrated engine promoting cloud-evolved `ONCOVEX-X2` + auto-Rx rules |
| `src/oncovex7_v34_chem_formulation.py` | Virtual chemistry, Lipinski/Veber checks & `100.0% w/w` FDA-standard excipient templates |
| `scripts/verify_all_hashes.py` | Fast `<1s` CI checker (26 SHA-256 digests, 10 SVG XMLs, 2 SBML XMLs, links, Pages sync & handoff files) |
| `scripts/run_discovery_sweeps.py` | `v2.0` 8-arm trial, DDI, ADA, soft-drug & Spearman sensitivity sweep runner |
| `scripts/run_v21_lung_shield.py` | `v2.1` paired IL-6R lung+liver shield runner |
| `scripts/run_v22_survivability_india.py` | `v2.2` Central Indian + TB rifampin + whole-body safety runner |
| `scripts/run_v31_virtual_lab.py` | `v3.1` `ONCOVEX-X` paired virtual lab & `N=15,000` DDI stress test |
| `scripts/run_v32_audit.py` | `v3.2` `1×–50×` overdose, CKD trap, shield-penalty & real `N=40` NSCLC audit |
| `scripts/run_v33_system.py` | `v3.3` unified `ONCOVEX-X2` + Auto-Rx benchmark & CheckMate 9ER recalibration |
| `scripts/run_cloud_discovery.py` | Continuous evolutionary 46-state cloud discovery engine (`docs/cloud_discoveries.json`) |
| `tests/test_oncovex7_v2.py` (17) · `v22.py` (4) · `v3.py` (5) · `v31.py` (4) · `v32.py` (5) · `v33.py` (5) · `v34.py` (6) | Preserved `46`-test ONCOVEX-7 ASME V&V 40 suite (see `tests/` for all `114` OX7+OX8+OX9 tests) |
| `results/*.json` (26 files) | Sealed SHA-256 outputs across ONCOVEX-7 (`v2–v3.4`), ONCOVEX-8 (`v8.0–v8.8`), and ONCOVEX-9 (`v9.0–v9.5`), plus benchmarks & cloud discovery |
| `docs/index.html` & `docs/dashboard.html` | Live GitHub Pages auto-evolving discovery lab (5 tabs incl. Chemistry & Virtual Mixing!) |
| `docs/PHYSICS_AND_MATH_SPEC.md` | Full 46-state ODE physics & math derivations |
| `docs/VIRTUAL_CHEM_AND_INGREDIENTS.md` | Conceptual chemistry, active class anchors & exact `100%` excipient tables |
| `docs/2026_CANCER_LUNG_UPDATES.md` · `NATURE_INSPIRED_TARGETS.md` · `CONFERENCE_RESEARCH_BRIEF.md` | Clinical benchmarks (2025–2026), nature-inspired biology note & independent research brief |
| `docs/*.svg` (5 visuals) | Animated system explainer, animated virtual mixing lab, 24-mo survival, `ONCOVEX-X`, `v3.3` system |
| `docs/cloud_discoveries.json` | Live daily Cloud Hall of Fame auto-updated by GitHub Actions |
| `v1_baseline/*` (4 files) | Untouched original `ONCOVEX-7 v1.3.2` & `FIBROVEX v1.0` archive (audit trail) |

---

## Published Clinical & Regulatory Anchors

- **CheckMate 9ER (1L aRCC):** Motzer RJ et al., *Lancet Oncol* 2022;23(7):888–898; ASCO GU 2023 (44-mo f/u); PMC9590624
- **Cabozantinib FDA DDI Label:** NDA 203756Orig1s000 ClinPharmR (ketoconazole `+38%` AUC; rifampin `-77%` AUC; QTcF `+10–15 ms`)
- **Nivolumab PopPK:** TGA AusPAR CER (`CL = 0.010 L/h`, `Vss = 7.92 L`, `t½ = 24.8 d`)
- **Cadonilimab (AK104) PD-1/CTLA-4 Bispecific:** COMPASSION-01 (PMC10694581) & NSCLC Ph Ib/II (PubMed 37677918)
- **ICI ADA Meta-Analysis (141 trials):** PMC10806538 (nivolumab `11.2%`, ipilimumab `5.4%`, atezolizumab `29.6%`)
- **IL-6 CYP3A4 Phenoconversion:** PMC8841519 (`20%–70%` suppression)
- **NSCLC CTLA-4 Pneumonitis Meta-Analysis:** PMC12364688 (`1.6%` Gr 3–5, 95% CI `0.5%–2.6%`)
- **Ivonescimab (`AK112`, PD-1×VEGF) — HARMONi-2 (WCLC Sept 2026):** mOS `30.8` vs `22.6 mo` vs pembrolizumab (`HR 0.73`, `P=0.009`), mPFS `11.1` vs `5.8 mo` (`HR 0.51`)
- **Nerandomilast (`JASCAYD`, PDE4B) — FDA Approved IPF (Oct 2025) & PPF (Dec 2025):** FIBRONEER-IPF (`NCT05321069`, `n=1,177`) FVC decline `-106 mL` (18 mg) / `-122 mL` (9 mg) vs `-170 mL` placebo
- **Tocilizumab (anti-IL-6R) for CIP / TKI-ILD:** PMC12272156 (2025), PMC13288791 & PMC13200902 (2026)

---

## Quick Start & Reproducibility

```bash
python3 -m pip install -r requirements.txt

# 1. Unified CLI (status, integrity checker, 46/46 tests, single-patient lab, evolution!)
python3 run_system.py --status
python3 run_system.py --integrity
python3 run_system.py --verify
python3 run_system.py --patient --drug oncovex_x2 --lung ild --renal 0.25 --comed tb --auto-rx
python3 run_system.py --discover --n 20

# 2. Reproduce sealed v2.0 → v3.4 benchmarks individually
python3 scripts/run_discovery_sweeps.py --n-per-arm 10 --n-sens 20 --days 168
python3 scripts/run_v21_lung_shield.py
python3 scripts/run_v22_survivability_india.py
python3 src/oncovex7_v3_validation.py
python3 scripts/run_v31_virtual_lab.py
python3 scripts/run_v32_audit.py
python3 scripts/run_v33_system.py
python3 src/oncovex7_v34_chem_formulation.py
```

## AI-Assisted Research & Attribution

This repository was created through **human-directed independent research in collaboration with AI (Google Antigravity)** — covering model refactoring, verification test authoring, literature benchmark compilation, reproducible SHA-256 packaging, and interactive visualization. All model parameters marked `[ASSUMED]` or `[ESTIMATED]` require experimental validation before any translational or clinical claim.

## License

MIT — free for academic, collaborative, and bio-conference investigation.
