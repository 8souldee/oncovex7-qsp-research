# Contributing & Future Research Handoff Guide

Thanks for exploring or building on **ONCOVEX-7**! This guide helps future students, scientists, and collaborators extend the simulator **honestly and reproducibly**.

## Golden Rules of Scientific Integrity
1. **Never tune frozen tumor-kill constants to inflate ORR.** Across comparisons (`Legacy` vs `ONCOVEX-X` vs `ONCOVEX-X2`), keep `k_kill_tki_d`, `k_kill_imm_d`, `syn_tki_imm`, `IC50_VEGFR2_nM`, and `IC50_MET_nM` identical.
2. **Never delete historical sealed JSONs.** Leave `v1_baseline/` and prior `results/*.json` intact as an audit trail. Put upgrades in a new versioned module (`src/oncovex7_v3x_*.py`).
3. **Label every parameter honestly:** `[ANCHORED]` (published FDA/paper value), `[ESTIMATED]` (calibrated fit), or `[ASSUMED]` (class placeholder).
4. **Always report misses and safety risks** (e.g., `TGF-β < 0.40`, CKD dose sensitivity, overdose breakthrough, small-subgroup `n=4`/`n=8` caveats).
5. **Keep medical disclaimers explicit:** All drug profiles are `IN_SILICO_HYPOTHESIS_NOT_A_REAL_DRUG`, not lab synthesis recipes or clinical advice.

## Quick Verification Before Opening a PR
```bash
python3 -m pip install -r requirements.txt
python3 run_system.py --integrity    # Verifies ONCOVEX-7 SHA-256 digests, SVG XML, links & Pages sync (<1s)
python3 run_oncovex8.py --status     # Prints ONCOVEX-8 platform & Evidence Registry status
python3 run_oncovex8.py --validate   # Runs 3-tier Computational / Biological / Experimental validation
python3 run_oncovex8.py --falsify    # Runs Scientific Falsification Engine (SFE)
python3 -m pytest tests/ -v          # Runs all ONCOVEX-7 (46) + ONCOVEX-8 (20) tests
```

## Highest-Value Future Upgrades (Roadmap)
1. **Real-molecule calibration:** Plug in exact measured FDA/literature PK/PD parameters for real drug pairs (e.g., cabozantinib + nivolumab, or ivonescimab `AK112` + nerandomilast `JASCAYD`) and measure out-of-sample error.
2. **Re-tune `v3.3` HTN curve:** Adjust `SBP` therapeutic slope in `src/oncovex7_v33_system.py` so the real `N=40` normal-NSCLC run lands closer to CheckMate 9ER's `13.0%` (currently `2.5%`).
3. **Real `SMILES` + RDKit / docking:** Replace conceptual target budgets in `src/oncovex7_v34_chem_formulation.py` with RDKit-computed descriptors and licensed-lab ADMET data.
4. **Larger virtual cohorts (`N=5,000` full BDF ODEs):** Scale `run_v33_system.py` on cloud/HPC compute (rather than closed-form shortcuts) so rare `1.6%` pneumonitis is tightly powered.
5. **Transporter & organ expansion:** Add hepatic `OATP1B1/1B3` and renal `OCT2/MATE` transporter kinetics plus GI/cardiac/thyroid mechanistic ODE states.

## "Break This Model" Peer-Review Challenge
We actively welcome skeptics, pharmacologists, mathematicians, and students to **break ONCOVEX-8**. High-value PRs include:
1. A failing `pytest` test exposing a conservation leak, unit mismatch, positivity failure, or impossible biological behavior.
2. A **blind out-of-sample** clinical or public-dataset (`TCGA`/`CPTAC`/`cBioPortal`/`DepMap`) residual comparison showing where our model fails.
3. Importing `exports/oncovex8_conserved.xml` (SBML L3V2) into COPASI / Tellurium / SimBiology and reporting any discrepancy.
4. Any claim in docs or dashboard HTML that overstates simulation evidence (verified automatically via `python3 scripts/claim_lint.py`).

## If You Make This Repo Private
- On a **free GitHub plan**, making a repository private disables public GitHub Pages hosting — **but** everything still works locally/offline by opening `docs/index.html` in any browser, and all `docs/*.svg` animations render natively inside GitHub's repo viewer.
- Remember to keep the `LICENSE` (MIT) and `CITATION.cff` attribution intact if sharing copies.
