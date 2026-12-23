# ONCOVEX-7 (`v3.3` / `v3.4`) — Complete Physics & Mathematics Specification

> **Scope & Honesty Tag:** Every equation below corresponds line-for-line to [`src/oncovex7_v33_system.py`](../src/oncovex7_v33_system.py) (46/46 active ODE states, zero dead placeholders). Parameters carry explicit provenance labels:
> - **`[ANCHORED]`** — Taken from published regulatory labels, TGA/FDA reviews, or peer-reviewed clinical studies.
> - **`[ESTIMATED]`** — Scaled or calibrated to match published clinical trial benchmarks (e.g., CheckMate 9ER, `PMC12364688`, `PMC8841519`).
> - **`[ASSUMED]`** — Class-representative placeholder requiring wet-lab measurement before translational claims.

---

## 1. Fundamental Physical Conservation Laws

### 1.1 Allometric Cardiac Output & Exact Blood-Flow Closure
For body weight $BW$ (kg), define dimensionless weight ratio $s_w = BW / 70$ and metabolic scaling factor $s_f = s_w^{0.75}$:

$$Q_{\text{CO}} = 330.0 \cdot s_f \quad [\text{L/h}]$$

Regional flows sum to **exact machine-precision closure** ($|Q_{\text{CO}} - \sum Q_i| = 0.0\text{ L/h}$):
- Liver arterial $Q_{\text{liv,art}} = 0.060\,Q_{\text{CO}}$, Gut $Q_{\text{gut}} = 0.190\,Q_{\text{CO}}$, Total hepatic $Q_{\text{liv,tot}} = Q_{\text{liv,art}} + Q_{\text{gut}} = 0.250\,Q_{\text{CO}}$
- Kidney $0.200\,Q_{\text{CO}}$, Brain $0.120\,Q_{\text{CO}}$, Muscle $0.170\,Q_{\text{CO}}$, Adipose $0.050\,Q_{\text{CO}}$, Skin $0.050\,Q_{\text{CO}}$, Bone $0.050\,Q_{\text{CO}}$
- Dynamic tumor flow: $Q_{\text{tum}} = \min(0.05\,Q_{\text{CO}},\, 0.00035\,V_{\text{tot}}\,Q_{\text{CO}})$ when $V_{\text{tot}} > 10^{-6}\text{ cm}^3$, else $0$
- Carcass balance flow: $Q_{\text{car}} = Q_{\text{CO}} - \sum_{i \neq \text{car}} Q_i$

Organ volumes (L, consistent across all modules):
`GI_ent 0.65`, `PV 0.08`, `VEN 3.40`, `ART 1.60`, `LUN 0.53`, `LIV 1.75`, `KID 0.31`, `BRN 1.40`, `MUS 28.0`, `ADI 14.5`, `SKN 3.30`, `BON 4.20`, `CAR 5.20` (each multiplied by $s_w$).

### 1.2 Closed-System Molar Mass Conservation (Drug A, States `S00–S16`)
Every micromole of oral Drug A enters `S00` (`GI_LUM`), traverses gut/blood/organs, and **100% of eliminated mass** is routed into explicit cumulative sinks (`S15 = M_HEP`, `S16 = M_REN`). Therefore:

$$\sum_{i=0}^{16} A_i(t) = \sum_{\text{doses } t_k \le t} D_{\mu\text{mol}, k} \quad \forall t \ge 0$$

- **Verified 72-h conservation drift** (`BDF`, `rtol=1e-10`, `atol=1e-14`): **`1.91e-13`** (requirement: `< 1e-11`).

---

## 2. Complete 46-State ODE System (`S00–S45`)

### 2.1 Small-Molecule Drug A PBPK (`S00–S16`, units: $\mu\text{mol}$)
With tissue partition coefficients $K_{p,\text{org}} = 1.8$, $K_{p,\text{liv}} = 2.6$, $K_{p,\text{lun}} = 2.2$, $K_{p,\text{tum}} = 2.4$ and unbound fraction $f_u = 0.08$:

- **Gut absorption & CYP3A4 first-pass extraction:**
  $$E_{\text{gut}} = \text{clip}\big(E_{\text{gut,base}} \cdot \text{CYP3A4}_{\text{rel}} \cdot (1 - I_{\text{3A4}}) \cdot \text{IND}_{\text{3A4}},\, 0,\, 0.95\big)$$
  $$\frac{dA_{\text{LUM}}}{dt} = -k_a A_{\text{LUM}}, \qquad \frac{dA_{\text{ENT}}}{dt} = F_{\text{abs}}(1 - E_{\text{gut}}) k_a A_{\text{LUM}} + Q_{\text{gut}}(C_{\text{art}} - C_{\text{ent},v})$$
  $$\text{flux}_{\text{gut,loss}} = \big(1 - F_{\text{abs}}(1 - E_{\text{gut}})\big) k_a A_{\text{LUM}}$$

- **Hepatic (`CYP3A4` + `CYP2D6`) & Renal+UGT Clearance (`CKD`-coupled):**
  $$CL_{\text{3A4}} = CL_{\text{int}}\, f_{m,\text{3A4}}\, s_f\, \text{CYP3A4}_{\text{rel}} (1 - I_{\text{3A4}}) \text{IND}_{\text{3A4}}$$
  $$CL_{\text{2D6}} = CL_{\text{int}}\, f_{m,\text{2D6}}\, s_f\, \text{AS}_{\text{2D6}}$$
  $$CL_{\text{ren+UGT}} = CL_{\text{int}}\, f_{m,\text{ren+UGT}}\, s_f\, (0.65\, r_{\text{renal}} + 0.35)$$
  where $r_{\text{renal}} = 1.0$ (healthy), $0.50$ (CKD Stage 3), or $0.25$ (CKD Stage 4), and $f_{m,\text{3A4}} + f_{m,\text{2D6}} + f_{m,\text{ren+UGT}} = 1.0$.

- **Perfusion-limited tissue transport** (liver, kidney, tumor, brain, muscle, adipose, skin, bone, carcass, venous, lung, arterial):
  $$\frac{dA_j}{dt} = Q_j (C_{\text{art}} - C_j / K_{p,j}) - \text{Elim}_j$$

### 2.2 Dynamic IL-6 → CYP3A4 Phenoconversion (`S17–S18`)
$$\frac{d[\text{IL-6}]}{dt} = 0.14\,\text{IL-6}_{\text{base}} + 0.18\,\frac{V_{\text{tot}}}{100} + 0.65\max(0,\text{IFN-}\gamma - 1)(0.2 + 0.8\,\text{RO}_{\text{PD-1}}) - 0.14[\text{IL-6}]$$
$$\text{IL-6}_{\text{eff}} = \max(0,\,[\text{IL-6}] - 5.0)(1 - b_{\text{IL6R}})$$
$$\frac{d\,\text{CYP3A4}_{\text{rel}}}{dt} = 0.020\left(\text{CYP3A4}_{\text{base}}\left(1 - \frac{0.65\,\text{IL-6}_{\text{eff}}}{28.0 + \text{IL-6}_{\text{eff}}}\right) - \text{CYP3A4}_{\text{rel}}\right)$$
*Anchored to `PMC8841519` (`20%–70%` cytokine-driven CYP3A4 downregulation).*

### 2.3 Bispecific IgG1 Drug B, Tumor/Lung TMDD & ADA (`S19–S25`, units: $\text{nM}$ / unitless)
- Two-compartment PopPK anchored to **Nivolumab TGA AusPAR** (`CL_lin = 0.0085 L/h`, `V_c = 3.20 L`, `V_p = 4.72 L`, `V_ss = 7.92 L`, `Q_dist = 0.022 L/h`).
- **Time-varying ADA immunogenicity (`S25`, onset Week 3 = 504 h):** increases effective linear clearance by $(1 + m_{\text{ADA}} \cdot \text{ADA})$.
- **Bivalent target binding (TMDD):** PD-1 ($K_d = 0.50\text{ nM}$) and CTLA-4 ($K_d = 1.20\text{ nM}$) with `k_on = 0.36 nM⁻¹h⁻¹`, giving receptor occupancies $\text{RO}_{\text{PD-1}}$, $\text{RO}_{\text{CTLA-4}}$, and lung $\text{RO}_{\text{lun,PD-1}}$.

### 2.4 Tumor Microenvironment & Shared `TGF-β` Bridge (`S29–S31`, `S45`)
- Vascular normalization `TME_NORM` driven by $E_{\text{VEGFR2}} = C_{u,\text{tum}} / (14 + C_{u,\text{tum}})$.
- Hypoxia `TME_HYPOX` and interstitial fluid pressure `TME_IFP` fall as tumor vessels normalize.
- **Shared `TGF-β` bridge (`S45`):** couples tumor hypoxia **and** lung myofibroblasts (`M_FIB`):
  $$\frac{d[\text{TGF-}\beta]}{dt} = 0.020\Big(\max\big(0.15,\,(0.8 + 0.45\,H + 0.35\max(0, M_{\text{FIB}}-1))(1 - b_{\text{TGF}\beta})\big) - [\text{TGF-}\beta]\Big)$$
  Safety constraint enforced in `v3.2`/`v3.3`: **$\min_t [\text{TGF-}\beta](t) \ge 0.40$** (prevents systemic pan-`TGF-β` cardiac-valve/bleeding/autoimmunity hazard; `PMC12061708`, `PMC4575352`).

### 2.5 Cancer-Immunity Cycle (`S32–S36`)
Five coupled turnover states: Dendritic cells (`DC`), Tregs (`TREG`), T-cell exhaustion (`EXH`), Cytotoxic T-cells (`CD8`, modulated by `tgfb_supp = 1 / (1 + 0.25 max(0, TGFβ - 0.8))`), and Interferon-$\gamma$ (`IFNG`).

### 2.6 Frozen 3-Clone Simeoni Tumor Evolution (`S26–S28`, units: $\text{cm}^3$)
All kill constants are **strictly frozen** across `Legacy`, `ONCOVEX-X`, and `ONCOVEX-X2`:
- $k_{\text{kill,TKI}} = 0.0056\text{ d}^{-1}$, $k_{\text{kill,IMM}} = 0.0033\text{ d}^{-1}$, $\text{syn} = 0.20$, $\lambda_0 = 0.0068\text{ d}^{-1}$, $\lambda_1 = 0.95\text{ cm}^3/\text{d}$, $\psi = 12$.
- Clones: Drug-sensitive ($S$), Persister ($P$), Resistant ($R$) with transitions $\mu_{SP} = 2\times 10^{-4}$, $\mu_{PS} = 2\times 10^{-5}$, $\mu_{PR} = 3\times 10^{-5}\text{ d}^{-1}$.
- Spherical diameter change (RECIST v1.1 proxy): $\Delta D(t) = 100\big((V_{\text{tot}}(t)/V_0)^{1/3} - 1\big)$; Partial Response (`ORR`) requires nadir $\Delta D \le -30\%$ on/after Day 14.

### 2.7 Multi-Organ Safety + Uncapped Overdose Cytotoxicity (`S37–S39`)
- **Liver `ALT` (U/L, recalibrated to CheckMate 9ER `5.0%` Gr 3+ in `v3.3`):**
  $$\text{drive}_{\text{ALT}} = \min\!\left(120,\; 1 + \frac{7.0\,C_{u,\text{liv}}^2}{EC_{50,\text{ALT}}^2 + C_{u,\text{liv}}^2} + 18.0\left(\frac{\max(0,\,C_{u,\text{liv}} - 1.5\,EC_{50,\text{ALT}})}{EC_{50,\text{ALT}}}\right)^{1.15} + \text{drive}_{\text{ir}}\right)$$
  *(Triggers `> 1,500 U/L` acute liver failure on `10×–50×` overdose!)*
- **Neutrophils `ANC` ($\times 10^9/\text{L}$):** target $4.2 / (1 + 0.008\,C_{u,\text{art}} + 1.8\,\text{chemo})$.
- **Blood Pressure `SBP` (mmHg, fixed `v3.2` impossible `156 mmHg` cap):**
  $$\text{SBP}_{\text{target}} = \min\!\left(230,\; 122 + \frac{36.0\,C_{u,\text{art}}}{45.0 + C_{u,\text{art}}} + 0.055\max(0,\,C_{u,\text{art}} - 120)\right)$$

### 2.8 Dual Lung Structural & Fibrosis Loop (`S40–S44`)
- **Immune pneumonitis drive** (blunted by `IL-6R` shield): $d_{\text{ici}} = 0.18\,\text{RO}_{\text{lun,PD-1}}\max(0,\text{IFN-}\gamma-0.6)\,s_{\text{pneu}}(1 - 0.65\,b_{\text{IL6R}})$.
- **Chemical TKI lung injury + uncapped oxidative overdose (`DIILD`/`ARDS`, *UNSHIELDABLE* by `IL-6R`!):**
  $$d_{\text{TKI}} = \left(\frac{0.40\,C_{u,\text{lun}}}{140 + C_{u,\text{lun}}} + 0.85\left(\frac{\max(0,\,C_{u,\text{lun}}-140)}{140}\right)^{1.15}\right) s_{\text{pneu}}$$
- **Alveolar epithelium (`S40`), Myofibroblasts (`S41`), Collagen ECM (`S42`):** coupled turnover loops calmed by `PDE4B` antifibrotic ($b_{\text{PDE4B}}$).
- **Forced Vital Capacity (`S43`, mL):** healthy loss `0.08 mL/d`, fragile ILD loss `0.589 mL/d` (`-215 mL/yr` `[ANCHORED]`!), accelerated by collagen stiffness $C_{\text{ECM}}^{1.15}$ **plus** acute alveolar edema penalty $2.8\max(0, 0.70 - E_{\text{ALV}})$.
- **Pneumonitis index (`S44`):** Gr 3+ threshold `>= 2.2`, capped at `10.0`.

---

## 3. Numerical Methods & Reproducibility
- **Solver:** `scipy.integrate.solve_ivp(..., method="BDF")` (implicit backward differentiation formula for stiff PK/PD timescales from seconds to 168 days).
- **Tolerances:** Verification gates `rtol=1e-10, atol=1e-14`; virtual cohorts `rtol=1e-4, atol=1e-7, max_step=24 h`.
- **Browser Engine (`docs/index.html`):** Zero-allocation flat-scalar RK2 (`dt = 12 h`) on steady-state PK + full dynamic PD/QSP/organ equations — matches Python `v3.2` within `~2–4%` at `1×` and runs `1,280` sims in `~0.78 s`.
- **Cryptographic Provenance:** Every benchmark emits canonical sorted JSON hashed with **SHA-256** (excluding wall-clock `elapsed_sec`).

---

## 4. Known Modeling Limits (Honest Disclosure)
1. No 3D tumor spatial heterogeneity, metastasis organs beyond lung, or patient-level real clinical trial curves yet.
2. Small-molecule PK uses perfusion-limited well-stirred organs (no active hepatic/renal transporter `OATP`/`OCT2` kinetics yet).
3. `N=40` normal-NSCLC `v3.3` HTN rate (`2.5%`) under-predicts CheckMate 9ER (`13.0%`) after lowering `SBP` hill gain from `44 → 36`.
4. All drug-level constants for hypothetical `ONCOVEX-X` / `ONCOVEX-X2` are class-representative **in-silico hypotheses**, not measured laboratory values.
