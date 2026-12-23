# ONCOVEX-8 Mathematical Framework

This specification documents the exact equations implemented in [`src/oncovex8/`](src/oncovex8/) and the preserved ONCOVEX-7 core ([`docs/PHYSICS_AND_MATH_SPEC.md`](docs/PHYSICS_AND_MATH_SPEC.md)).

---

## 1. Preserved Physical Conservation Laws (States `S00-S16`)

### 1.1 Allometric Cardiac Output & Exact Flow Closure
For body weight `BW` (kg), with $s_w = BW / 70$ and $s_f = s_w^{0.75}$:

$$Q_{\text{CO}} = 330.0 \cdot s_f \quad [\text{L/h}]$$

Regional flows (`Q_liv_art`, `Q_gut`, `Q_kid`, `Q_brn`, `Q_mus`, `Q_adi`, `Q_skn`, `Q_bon`, dynamic `Q_tum`, and balance `Q_car`) satisfy exact closure $|Q_{\text{CO}} - \sum Q_i| = 0.0\text{ L/h}$ across 45-130 kg.

### 1.2 Closed-System Molar Conservation (Drug A)
All eliminated Drug A routes explicitly into cumulative hepatic (`S15`) and renal+UGT (`S16`) sinks:

$$\frac{\left|\sum_{i=0}^{16} A_i(t) - \sum_{t_k \le t} D_{\mu\text{mol},k}\right|}{D_{\text{cum}}} < 10^{-11}$$

---

## 2. Expanded 56-State Multi-Organ QSP-PBPK System (`src/oncovex8/multi_organ_pbpk.py`)

States `S00-S45` are delegated directly to [`src/oncovex7_v33_system.py`](src/oncovex7_v33_system.py) (with `renal_rel` dynamically coupled to `S46 = KID_EGFR`). Ten new organ-physiology & toxicity states (`S46-S55`) cover the remaining organ systems:

*(Across the 5 new organ toxicity proxies below, immune coupling uses normalized excess IFN-$\gamma$: $E_{\text{IFN}\gamma} = \min(2.5,\; \max(0, \text{IFN-}\gamma - 0.8)/4.0)$, matching the scaling convention of `v3.3` liver `ALT`.)*

### 2.1 Kidneys (`S46-S47`)
- **Tubular Injury Index (`KIM-1`, `S47`):**
  $$\text{KIM-1}^* = \min\!\left(10,\; 1 + \frac{1.4\,C_{u,\text{kid}}^{1.5}}{320^{1.5} + C_{u,\text{kid}}^{1.5}} + 1.6\left(\frac{\max(0, C_{u,\text{kid}}-220)}{220}\right)^{1.15} + 0.25\,E_{\text{IFN}\gamma}\,\text{RO}_{\text{CTLA4}}\right)$$
  $$\frac{d\,\text{KIM-1}}{dt} = 0.014\,(\text{KIM-1}^* - \text{KIM-1})$$
- **Dynamic Renal Reserve (`eGFR_rel`, `S46`):**
  $$p_{\text{eGFR}} = 0.45\,\frac{\max(0, \text{KIM-1}-1)}{3 + \max(0, \text{KIM-1}-1)}, \qquad \frac{d\,\text{eGFR}}{dt} = 0.004\,\big(\max(0.10, r_{\text{base}}(1 - p_{\text{eGFR}})) - \text{eGFR}\big)$$

### 2.2 Heart (`S48-S49`, plus `S39 SBP`)
- **QTcF Prolongation (`S48`, ms; anchored to FDA NDA 203756 `+10 to +15 ms`):**
  $$\Delta\text{QTcF}^* = \min\!\left(85,\; s_{\text{QT}}\left(\frac{18.5\,C_{u,\text{art}}}{52 + C_{u,\text{art}}} + 0.075\max(0, C_{u,\text{art}}-120)\right)\right)$$
  $$\frac{d(\Delta\text{QTcF})}{dt} = 0.045\,(\Delta\text{QTcF}^* - \Delta\text{QTcF})$$
- **Cardiac Strain / Myocarditis-like Index (`S49`):** rises with SBP excess, IFN-$\gamma$/CTLA-4 immune activation, QTcF excess above 15 ms, and **pan-TGF-$\beta$ oversuppression** ($1.8\max(0, 0.45 - \text{TGF-}\beta)$).

### 2.3 Bone Marrow (`S50-S51`, plus `S38 ANC`)
- **Platelets (`S50`, $\times 10^9$/L):** target $\max(12,\; 250\,b_{\text{res}} / (1 + 0.0045\,C_{u,\text{art}} + 1.15\,c_{\text{chemo}}))$, turnover `0.012 h^-1`.
- **Hemoglobin (`S51`, g/dL):** target $\max(5.5,\; 13.8\,b_{\text{res}} / (1 + 0.0014\,C_{u,\text{art}} + 0.35\,c_{\text{chemo}}))$, turnover `0.004 h^-1`.

### 2.4 Gastrointestinal System (`S52-S53`, plus `S00-S01`)
- **Mucosal Integrity (`S52`)** driven down by enterocyte unbound TKI exposure (`0.50`), PDE4B GI burden (`0.30 * pde4b_antifib`), immune IFN-$\gamma$/CTLA-4 activity (`0.45`), and chemo (`0.55`).
- **GI Toxicity / Diarrhea Index (`S53`):** $\text{GI}^* = \min(6,\; 0.5 + 2.2(1 - M_{\text{GI}}) + 0.95\max(0, d_{\text{GI}} - 0.95))$.

### 2.5 Central Nervous System (`S54-S55`, plus `S09 A_BRN`)
- **Blood-Brain Barrier Integrity (`S54`):** degrades under excess IL-6 inflammation and high unbound brain exposure.
- **Effective Unbound CNS Exposure:** $P_{\text{BBB}} = 0.22\,(1 + 1.5(1 - \text{BBB}))$ (`[ASSUMED]` placeholder requiring measured $K_{p,uu,\text{brain}}$).
- **Neurotoxicity Index (`S55`):** Hill response to $C_{u,\text{CNS,eff}}$ plus immune/BBB leakage term.

---

## 3. Standalone 4-Clone Cancer Evolution Engine (`src/oncovex8/cancer_evolution.py`)

Clonal vector $\mathbf{y} = [S, P, R_{\text{acq}}, R_{\text{pre}}]$ ($\text{cm}^3$) with carrying-capacity modifier $g(V_{\text{tot}})$ selectable between **Logistic** ($1 - V/K$), **Gompertz**, and **Simeoni** smooth cap:

$$\begin{aligned}
\frac{dS}{dt} &= r_S g(V) S - (k_{\text{TKI}} + k_{\text{IMM}}) S - \mu_{SP}(a) S + \mu_{PS}(a) P \\
\frac{dP}{dt} &= r_P g(V) P + \mu_{SP}(a) S - (\mu_{PS}(a) + \mu_{PR}(a)) P - \phi_P (k_{\text{TKI}} + k_{\text{IMM}}) P \\
\frac{dR_{\text{acq}}}{dt} &= r_{R,\text{acq}} g(V) R_{\text{acq}} + \mu_{PR}(a) P - (\phi_{R,\text{TKI}} k_{\text{TKI}} + \phi_{R,\text{IMM}} k_{\text{IMM}}) R_{\text{acq}} \\
\frac{dR_{\text{pre}}}{dt} &= r_{R,\text{pre}} g(V) R_{\text{pre}} - (\phi_{R,\text{TKI}} k_{\text{TKI}} + \phi_{R,\text{IMM}} k_{\text{IMM}}) R_{\text{pre}}
\end{aligned}$$

where $a \in \{0, 1\}$ denotes treatment activity (continuous, intermittent, or adaptive burden-triggered pause/resume).

**Heterogeneity metrics:**
- Shannon entropy: $H = -\sum_i f_i \ln f_i$
- Simpson diversity: $D = 1 - \sum_i f_i^2$

---

## 4. Uncertainty Quantification & Sensitivity Methods (`src/oncovex8/uncertainty.py`)

- **Sampling:** Scrambled **Sobol** quasi-Monte Carlo (`scipy.stats.qmc.Sobol`), **Latin Hypercube Sampling**, or pseudorandom Monte Carlo over prior bounds.
- **PRCC (Partial Rank Correlation Coefficient):** Linear partial correlation computed on rank-transformed inputs $R(X)$ and outputs $R(Y)$ controlling for all other sampled parameters.
- **Bootstrap CI:** Nonparametric percentile bootstrap ($B = 600\text{-}1000$ resamples, fixed seed) for binary response rates (`ORR`, `Safe Win`, `Strict Win`, `7-Organ Win`) and cohort differences.
- **Model Comparison:** RMSE, geometric mean fold error (GMFE), and parsimony proxies $\text{AIC}_{\text{proxy}} = 2k + n\ln(\text{MSE})$ and $\text{BIC}_{\text{proxy}} = k\ln(n) + n\ln(\text{MSE})$.
- **Scientific Falsification Risk Score:**
  $$\text{Assumption Risk}_i = |\text{sensitivity}_i| \cdot (1 - \text{evidence\_strength}_i)$$
