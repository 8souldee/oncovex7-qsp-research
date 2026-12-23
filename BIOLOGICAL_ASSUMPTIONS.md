# ONCOVEX-8 Biological & Modeling Assumptions

Transparency about assumptions is mandatory in computational oncology. Every major assumption is classified in [`src/oncovex8/evidence_registry.py`](src/oncovex8/evidence_registry.py) and audited by the **Scientific Falsification Engine (SFE)**.

---

## 1. Pharmacology & PK Assumptions
1. **Perfusion-limited well-stirred organs:** Drug A distributes instantaneously across vascular and tissue compartments within each organ. Active uptake/efflux transporters (`OATP1B1`, `OCT2`, `P-gp`, `BCRP`) are not explicitly represented.
2. **Class-representative unbound fraction (`fu = 0.08`):** `[ASSUMED]` placeholder. Real FDA reference cabozantinib is ~99% protein bound (`fu ~ 0.01`). Tissue partitioning coefficients (`Kp_liv = 2.6`, `Kp_lun = 2.2`, `Kp_org = 1.8`, `Kp_tum = 2.4`) are also `[ASSUMED]`.
3. **Hypothetical compounds:** `ONCOVEX-X` and `ONCOVEX-X2` metabolic splits (`30/10/60` and `15/18/67` CYP3A4/CYP2D6/renal+UGT) and liver `EC50_ALT` values are **computationally generated target product profiles**, not synthesized or assayed molecules.
4. **Bispecific antibody PopPK:** Drug B uses Nivolumab-anchored linear clearance (`0.0085 L/h`) and distribution volume (`7.92 L`) with `[ASSUMED]` PD-1/CTLA-4 affinities (`Kd = 0.50 / 1.20 nM`).

## 2. Tumour Evolution & Heterogeneity Assumptions
1. **Well-mixed clonal pools:** No explicit 3D spatial voxel/PDE geometry or metastatic organ seeding beyond the primary tumour compartment and lung safety loop.
2. **Fitness cost of resistance:** Resistant clones (`R_acq`, `R_pre`) carry a mild baseline growth penalty relative to sensitive cells (`0.0090-0.0095` vs `0.0110 d^-1`). Without a fitness cost, adaptive therapy loses its competitive-release advantage.
3. **Stress-induced plasticity:** Reversible `S -> P` persister transition accelerates under active drug exposure (`3.0x` assumed multiplier). Exact mutation rates (`mu_SP`, `mu_PR`) are order-of-magnitude assumptions.
4. **Frozen kill constants:** `k_kill_tki_d = 0.0056 d^-1` and `k_kill_imm_d = 0.0033 d^-1` are strictly frozen across `legacy`, `ox_tki`, `oncovex_x`, and `oncovex_x2` comparisons to prevent tuning bias.

## 3. Multi-Omics Assumptions
1. **Synthetic omics profiles:** By default, omics layers in the dashboard (`is_synthetic=True`) are generated from `VirtualPatient` state parameters to exercise software pipelines without fabricating real biological datasets.
2. **Hypothesis-only biomarker modifiers:** Rules mapping `MET`, `EGFR`, `KRAS`, `TP53`, `STK11/KEAP1`, `PD-L1`, `TMB`, `kyn/trp`, and `EMT` to simulation multipliers reflect *qualitative* directionality from oncology literature with `[ASSUMED]` numerical slopes. They are **not** clinically validated biomarkers.

## 4. Multi-Organ Physiology & Safety Assumptions
1. **Kidney feedback:** Dynamic `KIM-1` injury and `eGFR` decline use empirical Hill + overdose terms `[ASSUMED]` without explicit proximal-tubule transporter saturation.
2. **Heart QTcF vs HTN:** `dQTcF` is calibrated toward FDA NDA 203756 (`+10 to +15 ms`). The `v3.3`/`v8` SBP Hill gain (`36.0`) currently under-predicts CheckMate 9ER Grade 3+ HTN (`2.5%` vs `13.0%`) and is flagged by SFE (`HYP-005`).
3. **Pan-TGF-beta safety floor:** Enforces `min_t(TGF-beta) >= 0.40` based on qualitative preclinical/clinical toxicity reports (cardiac valves, bleeding, autoimmunity; `PMC12061708`, `PMC4575352`). The exact numeric threshold `0.40` is an assumed safety boundary (`uncertainty_range: 0.30-0.60`).
4. **BBB permeability (`P_BBB = 0.22`):** Placeholder `[ASSUMED]` value; real unbound brain-to-plasma ratio ($K_{p,uu,\text{brain}}$) varies widely across kinase inhibitors (`0.05-0.60+`).
5. **Uncapped overdose terms:** Super-therapeutic hepatotoxicity, direct oxidative alveolar cytotoxicity (`DIILD`/`ARDS`), renal injury, and hypertensive crisis break organ shields at `3x-50x` dose by design. Exact slopes above clinical exposures are extrapolated.

## 5. Statistical & Validation Assumptions
1. **Empirical UQ intervals:** Sobol/LHS intervals propagate *assumed* prior ranges through the ODE model and are not Bayesian posteriors calibrated to patient-level longitudinal data.
2. **Zero local wet-lab data:** None of the parameters in this repository were measured in a wet lab by this project.
