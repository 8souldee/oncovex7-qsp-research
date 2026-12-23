# ONCOVEX-8 System Architecture

ONCOVEX-8 evolves ONCOVEX-7 (`v2.0` -> `v3.5`) into a modular **Adaptive Multi-Omics Cancer Digital Twin & Scientific Discovery Platform** while preserving 100% of ONCOVEX-7 simulation modules, sealed SHA-256 outputs, and automated tests.

> **Research Scope:** ONCOVEX-8 is strictly an **in-silico computational research and hypothesis-generation platform**. It is NOT a clinical decision system, medical device, or treatment recommendation tool.

---

## Modular Separation of Concerns

```mermaid
flowchart TD
    VP["virtual_patient.py\n(7-profile synthetic digital twins & cohorts)"] --> OM["multi_omics.py\n(5-layer omics, CSV validator, FDR corr)"]
    VP --> DF["drug_framework.py\n(Regimens, DDI screen, preserved OX-7 drugs)"]
    OM --> DF
    ER["evidence_registry.py\n(48 params, 6 evidence classes)"] --> SFE["falsification.py\n(Assumption audit, probes, failed ledger)"]
    ER --> AI["ai_assistant.py\n(Grounded local research assistant)"]
    MO["multi_organ_pbpk.py\n(56/56 active ODEs, 7 organs)"] --> DF
    OX7["ONCOVEX-7 Core\n(oncovex7_v2 -> v3.4 preserved)"] --> MO
    DF --> UQ["uncertainty.py\n(Sobol/LHS, PRCC, bootstrap CI, scenarios)"]
    EV["cancer_evolution.py\n(4-clone heterogeneity & adaptive dosing)"] --> ENG["engine.py\n(Unified orchestrator)"]
    UQ --> ENG
    SFE --> ENG
    VAL["validation.py\n(Tier A/B/C independent framework)"] --> ENG
    AI --> ENG
    REP["reproducibility.py\n(ExperimentConfig, seed, SHA-256)"] --> ENG
    ENG --> SNAP["results/oncovex8_snapshot.json"]
    SNAP --> UI["docs/index.html & docs/dashboard.html\n(11-view scientific research dashboard)"]
```

## Directory Map

| Path | Responsibility |
| :--- | :--- |
| `src/oncovex7_*.py` | Preserved ONCOVEX-7 engines (`v2.0` -> `v3.4`: 42-state & 46-state QSP-PBPK, overdose audit, chemistry) |
| `src/oncovex8/evidence_registry.py` | Structured 6-class Evidence Registry with JSON/CSV export |
| `src/oncovex8/virtual_patient.py` | Modular `VirtualPatient` twin (7 biological sub-profiles) & `PopulationGenerator` |
| `src/oncovex8/multi_omics.py` | 5-layer multi-omics schema, external CSV validator, exploratory Spearman+FDR |
| `src/oncovex8/cancer_evolution.py` | Standalone 4-clone (`S`, `P`, `R_acq`, `R_pre`) evolution & adaptive therapy engine |
| `src/oncovex8/multi_organ_pbpk.py` | Expanded 56-state (`56/56` active) 7-organ QSP-PBPK engine |
| `src/oncovex8/drug_framework.py` | Preserved drug profiles, dosing regimens, DDI estimator, Bliss synergy |
| `src/oncovex8/uncertainty.py` | Sobol/LHS/MC sampling, PRCC, bootstrap CIs, scenarios, robustness, model comparison |
| `src/oncovex8/falsification.py` | Scientific Falsification Engine (SFE) & append-only failed hypothesis ledger |
| `src/oncovex8/validation.py` | Strictly separated Tier A (Computational), Tier B (Biological), Tier C (Experimental) |
| `src/oncovex8/ai_assistant.py` | Zero-hallucination, locally grounded AI research assistant interface |
| `src/oncovex8/reproducibility.py` | `ExperimentConfig`, git commit capture, deterministic `experiment_id`, SHA-256 report sealing |
| `src/oncovex8/engine.py` | End-to-end snapshot orchestrator |
| `run_system.py` | Preserved ONCOVEX-7 CLI |
| `run_oncovex8.py` | New ONCOVEX-8 CLI (`--status`, `--validate`, `--falsify`, `--evidence`, `--evolution`, `--uq`, `--ask`, `--snapshot`) |
| `results/oncovex8_snapshot.json` | Sealed 56-state scientific snapshot powering the ONCOVEX-8 dashboard |
| `results/oncovex8_evidence_registry.{json,csv}` | Exported Evidence Registry database |
| `docs/index.html` & `docs/dashboard.html` | Byte-identical 11-view scientific research dashboard |
| `tests/test_oncovex7_*.py` | 46 preserved ONCOVEX-7 tests |
| `tests/test_oncovex8_*.py` | New unit, integration, stability, and honesty tests for every ONCOVEX-8 module |
| `v1_baseline/*` | Untouched original ONCOVEX-7 v1.3.2 & FIBROVEX v1.0 archive |

## Reproducibility Controls

- **Seed tracking:** Every stochastic generator (`PopulationGenerator`, `sample_parameter_matrix`, `bootstrap_ci`) accepts explicit integer seeds.
- **Experiment IDs:** `ExperimentConfig` hashes name, seed, dataset version, model version, and parameter overrides to produce deterministic `OX8-<12-hex>` identifiers.
- **Git & Hash Sealing:** Exported reports embed the active git commit and canonical sorted-JSON SHA-256 digest (`results_hash`).
- **Immutability:** Existing ONCOVEX-7 sealed JSON digests (`results/oncovex7_*.json`) are never overwritten.
