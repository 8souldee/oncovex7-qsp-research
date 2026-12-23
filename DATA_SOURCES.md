# ONCOVEX-8 Data Sources & Provenance Policy

ONCOVEX-8 enforces a strict boundary between **published external reference data**, **synthetic virtual patient data**, and **computationally generated outputs**. No biological datasets are fabricated.

---

## 1. Published Clinical, Regulatory & Literature Benchmarks (`results/clinical_benchmarks.json`)

| Anchor ID | Description | Citation | Evidence Class |
| :--- | :--- | :--- | :--- |
| `CheckMate_9ER_aRCC` | Nivolumab + cabozantinib 1L aRCC (`ORR 55.7%`, `mPFS 16.6 mo`, `mOS 49.5 mo`, `Gr3+ ALT 5.0%`, `HTN 13.0%`, `diarrhea 7.0%`, `PPE 8.0%`) | Motzer RJ et al., *Lancet Oncol* 2022;23(7):888-898; ASCO GU 2023; `PMC9590624` | `clinically_observed` |
| `Cabozantinib_FDA_DDI_Label` | Ketoconazole `+38%` AUC, rifampin `-77%` AUC, QTcF `+10-15 ms` | FDA Clinical Pharmacology Review, NDA 203756Orig1s000 (2012) & NDA 208692 | `clinically_observed` |
| `Nivolumab_PopPK_TGA` | Human IgG4 anti-PD-1 PopPK (`CL 0.010 L/h`, `Vss 7.92 L`, `t½ 24.8 d`) | TGA AusPAR Clinical Evaluation Report (nivolumab, 2014) | `clinically_observed` |
| `Cadonilimab_AK104_Bispecific` | PD-1/CTLA-4 bispecific class reference | COMPASSION-01 (`PMC10694581`); NSCLC Ph Ib/II (`PubMed 37677918`) | `published_literature_derived` |
| `ICI_ADA_Meta_Analysis` | Treatment-emergent ADA across 141 ICI trials (`nivolumab 11.2%`, `ipilimumab 5.4%`, `atezolizumab 29.6%`) | `PMC10806538` (2024); *Clin Cancer Res* 2020;26(4):787 | `published_literature_derived` |
| `IL6_CYP3A4_Phenoconversion` | Cytokine-driven CYP3A4 suppression (`20%-70%`) | `PMC8841519`; `PMC10864933` (2023) | `published_literature_derived` |
| `NSCLC_CTLA4_Pneumonitis_Meta` | High-grade (Gr 3-5) pneumonitis (`1.6%`, 95% CI `0.5%-2.6%`) | *Front Med* 2025 (`PMC12364688`) | `clinically_observed` |
| `Ivonescimab_HARMONi2_2026` | PD-1 x VEGF bispecific vs pembrolizumab in PD-L1+ NSCLC | WCLC 2026 (`OA14.01`); *Lancet* / `PubMed 40057343` (2025) | `clinically_observed` |
| `Nerandomilast_FIBRONEER_IPF_2025` | PDE4B antifibrotic FVC decline (`-106/-122 mL` vs `-170 mL` placebo) | FDA NDA 218764 (2025); `NCT05321069` (`PubMed 40387033`, `40388329`) | `clinically_observed` |
| `Tocilizumab_CIP_Rescue` | Anti-IL-6R rescue for CIP / TKI-ILD & CYP3A4 restoration | `PMC12272156` (2025); `PMC13288791`, `PMC13200902` (2026) | `published_literature_derived` |

## 2. Pharmacogenomic Population Anchors
- **South Indian `CYP2D6`:** PM `0.6%`, IM `24.0%`, NM `71.4%`, UM `4.0%` (`PubMed 16880622`).
- **Central Indian `CYP2D6`:** PM `2.5%`, IM `38.4%`, NM `53.8%`, UM `5.3%` (*Frontiers in Pharmacology* 2025).
- **Physiological organ volumes & blood flows:** Brown RP et al., *Toxicol Ind Health* 1997;13:407-484 & ICRP Publication 89.

## 3. External Public Multi-Omics Dataset Compatibility
ONCOVEX-8 supports researcher-supplied tabular CSV datasets via `load_public_omics_csv()` in [`src/oncovex8/multi_omics.py`](src/oncovex8/multi_omics.py) (compatible with appropriately licensed exports from TCGA, CPTAC, cBioPortal, or DepMap).
- No external patient-level omics dataset is bundled in this repository.
- Every synthetic sample is explicitly tagged `is_synthetic: true` and `data_origin: "SYNTHETIC_VIRTUAL_PATIENT"`.
- Missing or out-of-range fields in imported CSVs are strictly logged and rejected rather than silently imputed.

## 4. Machine-Readable Evidence Registry
- JSON export: [`results/oncovex8_evidence_registry.json`](results/oncovex8_evidence_registry.json)
- CSV export: [`results/oncovex8_evidence_registry.csv`](results/oncovex8_evidence_registry.csv)
- Sealed simulation snapshot: [`results/oncovex8_snapshot.json`](results/oncovex8_snapshot.json)
