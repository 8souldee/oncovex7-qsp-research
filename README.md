# ONCOVEX-7 v2.0 — Unified Solid-Tumor & NSCLC-irILD QSP-PBPK Platform

<p align="center">
  <img src="docs/oncovex7_animation.svg" alt="ONCOVEX-7 v2.1 Live Animated Architecture: Tumor, Immune T-Cells, Liver CYP3A4, Fragile Lung, and IL-6R Shield" width="100%" />
</p>

Open-source, ASME V&V 40-oriented Quantitative Systems Pharmacology & Physiologically Based Pharmacokinetic (QSP-PBPK) simulator modeling a **dual-modality solid-tumor regimen** — oral VEGFR2/c-MET/AXL-class TKI (**ONCOVEX-7a**) + IV bispecific anti-PD-1/CTLA-4 IgG1 (**ONCOVEX-7b**) — coupled with **dynamic IL-6 CYP3A4 phenoconversion**, **time-varying ADA immunogenicity**, **S/P/R clonal resistance**, and **FIBROVEX-bridged checkpoint pneumonitis (irILD)**.

> **Scientific Scope & AI Collaboration Disclosure:** This is an independent **in-silico translational research & hypothesis-generation simulator** using class-representative `[ASSUMED]` drug parameters anchored to real published clinical benchmarks — it is **not** a clinical drug candidate, diagnostic, or clinical trial dataset. The modeling code, automated verification tests, benchmark synthesis, documentation, and interactive dashboard were developed **in collaboration with AI (Google Antigravity)** under human-directed research goals. See [docs/CONFERENCE_RESEARCH_BRIEF.md](docs/CONFERENCE_RESEARCH_BRIEF.md) for wet-lab validation priorities, [docs/2026_CANCER_LUNG_UPDATES.md](docs/2026_CANCER_LUNG_UPDATES.md) for 2025–2026 lung-sparing oncology breakthroughs, and [docs/dashboard.html](docs/dashboard.html) for the interactive explorer.

---

## Sealed Verification & Provenance (v2.0.0)

| Gate | Result |
| :--- | :--- |
| **ODE Architecture** | **`42 / 42` active states** (`0` dead placeholders; upgraded from `36/68` in v1.3.2) |
| **Arterial/Venous Flow Closure** | **`0.000e+00 L/h`** (`Q_CO` allometrically closed across 45–130 kg) |
| **72-h Molar Conservation Drift** | **`1.559e-13`** (`< 1e-11`, *with active CYP3A4/CYP2D6/gut/renal sinks*) |
| **Automated Test Suite** | **`16 / 16` `pytest` passed** (`tests/test_oncovex7_v2.py`) |
| **Cohort Engine** | Real event-driven multi-dose `SciPy BDF` ODE integration (no closed-form cohort shortcut) |
| **Canonical SHA-256 Digest** | `b76bb4cbb6a214202590a16cdcd081333b3f314dedc5509bfed77a95d7083e33` |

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

# 1. Run 16 ASME V&V 40 verification & pharmacology tests
python3 -m pytest tests/test_oncovex7_v2.py -v

# 2. Reproduce sealed v2.0 discovery JSON + SHA-256 hash
python3 scripts/run_discovery_sweeps.py --n-per-arm 10 --n-sens 20 --days 168

# 3. Scale up for HPC / publication cohorts
python3 scripts/run_discovery_sweeps.py --n-per-arm 50 --n-sens 100 --days 168
```

## AI-Assisted Research & Attribution

This repository was created through **human-directed independent research in collaboration with AI (Google Antigravity)** — covering model refactoring, verification test authoring, literature benchmark compilation, reproducible SHA-256 packaging, and interactive visualization. All model parameters marked `[ASSUMED]` or `[ESTIMATED]` require experimental validation before any translational or clinical claim.

## License

MIT — free for academic, collaborative, and bio-conference investigation.
