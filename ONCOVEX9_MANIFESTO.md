# ONCOVEX-9 (`v9.0.0`) — Manifesto of Responsible Future-Era Engineering

> **Core Principle:** *"With greater computational power comes greater responsibility to protect the vulnerable, tell the truth about uncertainty, and never oversell a simulation as a cure."*

ONCOVEX-9 builds respectfully on top of the preserved **ONCOVEX-7 (`v2.0–v3.5`)** and **ONCOVEX-8 (`v8.0–v8.6`)** repositories — leaving every historical model, sealed JSON digest, and passing test untouched. It was developed by an independent student researcher (`8souldee`) in collaboration with AI (**Google Antigravity**).

---

## 1. Honest Quantum-Inspired Disclosure (`NOT_REAL_QPU`)

ONCOVEX-9 borrows mathematical ideas from future-era quantum computing **without pretending to run on physical quantum hardware today**:

- **`run_exact_qaoa_8q`** ([`src/oncovex9/quantum_optimizer.py`](src/oncovex9/quantum_optimizer.py)) performs an **exact classical CPU statevector simulation** (NumPy/SciPy) of an `8`-qubit (`256`-basis-state), `2`-layer QAOA circuit optimizing a drug-safety Ising/QUBO Hamiltonian.
  - Optimal angles: `[1.0820, -0.8076, 1.7129, 2.7151]`
  - Ground state: **`11011111`** (`E = -18.5` vs uniform mean `-4.625`; fixed lower-triangle `J[6,4] → J[4,6]` coupling verified via independent JS cross-check)
  - Safely **avoids** `q5: pan_TGFB_TRAP_0.55` (`0`) and **pairs** `q0: low_CYP3A4` with `q7: CKD_auto_rx` (`1`)
  - Ground-state measurement probability: **`58.61%`** (**`150.05×`** amplification over uniform `0.391%`, expected energy `-17.14`)
- **Future Hardware Portability:** [`exports/oncovex9_drug_qaoa_8q.qasm`](exports/oncovex9_drug_qaoa_8q.qasm) exports a standard **`OPENQASM 3.0`** starter circuit so future researchers with fault-tolerant quantum processors can run the design problem natively.
- **Path-Integral Simulated Quantum Annealing (SQA):** Head-to-head against Classical Random Search under identical `160`-evaluation budgets on our frozen-efficacy multi-stress drug-safety surrogate: **`SQA = 3.168` vs `Random = 2.466` (`+0.702` advantage)**.

---

## 2. Two Real `v8.6` Audit Findings Addressed Honestly

| Audit Finding | Historical `v8.6` Issue | `ONCOVEX-9 v9.0.0` Fix & Verified Result |
| :--- | :--- | :--- |
| **T1 — Zero-Drug Homeostasis** | `whole_body_v83.py:L453` kept `0.30 * pde4b_antifib` active even at zero dose, drifting `S57 GI_TOX` from `0.500 → 0.6648`. | **`PASS`** — [`rhs_ode_v9`](src/oncovex9/engine_v9.py) disables co-drug terms at zero exposure. **`GI_TOX` leak: `0.1648 → 0.0000`**. |
| **T4 — Fair FDA DDI Check** | Compared `ONCOVEX-X2` (`15%` CYP3A4) directly against cabozantinib's (`~75%` CYP3A4) FDA rifampin label. | **`PARTIAL (2/4 within 2-fold)`** — Apples-to-apples Legacy `75/20/5` hits `Child-Pugh B = 1.693× vs 1.63×` (**`FE = 1.04`**). Strong CYP3A4 shifts (`Ketoconazole 3.00× vs 1.38×`, `Rifampin 0.105× vs 0.23×`) are **not** artificially tuned; this honestly shows clinical cabozantinib likely has lower effective in-vivo `fm_3A4` / higher biliary escape than our assumed `0.75`. `ONCOVEX-X2` resists both shifts (`1.204×` / `0.603×`). |

---

## 3. Six-Sandbox "First, Do No Harm" Stress Crucible

All 29 ODE sandbox trajectories (`66` states, `12` organs) ran in parallel across 4 CPU cores with frozen tumor-kill constants ([`results/oncovex9_v9_results.json`](results/oncovex9_v9_results.json), **`SHA-256: 0bf515a04c35a511ec66ca32ec679bd95b60299494863e9ed6512ed72630679a`**):

1. **Emergency Overdose & Rescue (`1× → 20×`, 84 d):** At `10×` overdose, emergency holds + supportive offsets reduce modeled peak ALT `2194.5 → 491.6 U/L` and peak PNEU `6.56 → 1.947` (`68` hold days). At `20×`, toxicity still remains dangerous (`ALT 674.6`, `PNEU 2.683`) — overdose can hurt even with rescue.
2. **Missed-Dose & Adherence Lab (168 d):** Perfect (`ΔD -35.86%`, ORR), miss 2 days/week (`-32.79%`, ORR), and a 7-day travel gap (`-34.90%`, ORR) remain safe & active in simulation; **2 weeks on / 1 week off** drops below the `-30%` ORR cutoff (`-28.14%`), marking a realistic adherence limit.
3. **Polypharmacy & Comorbidity Worlds (6 complex patients, 112 d):** Under strong azole inhibition, Legacy hits `ALT 446.6 / PNEU 2.657` vs `ONCOVEX-X2` `ALT 103.4 / PNEU 1.105`. Under combined `ILD + CKD-4`, auto-Rx cuts `ONCOVEX-X2` to `52 mg`, keeping `ALT 86.3 / PNEU 1.452`. Under the 5-hit severe patient, Legacy reaches `ALT 1890 / PNEU 10.0` vs managed `X2 (52 mg)` `ALT 137.0 / PNEU 2.214` (`29` hold days).
4. **Adversarial Red-Team Worst-Case Human:** (`46 kg`, `CYP2D6 PM`, `CKD-4 eGFR 20`, `ILD E_alv 0.58`, `Azole 75%`, `IL-6 38`). Even `ONCOVEX-X2` at full `80 mg` produces modeled injury (`ALT 412.0`, `PNEU 5.204`). Cutting to `40 mg` + emergency holds brings it down to `ALT 131.3 / PNEU 2.228`. **No hypothetical drug is ever unconditionally safe.**
5. **Global Ancestry & TB Equity (`3 × 5,000 = 15,000` virtual humans):** Across European (`3%` TB), South Indian (`12%` TB), and Central Indian (`15%` TB) cohorts, the optimal exposure window gap narrows from **`8.98 pp` (Legacy)** to **`0.12 pp` (`ONCOVEX-X2`)** in simulation.
6. **Responsibility Ledger:** **`7/7` governance checks passed**, keeping **Tier C wet-lab and human validation honestly marked `NOT_COMPLETED`**.

---

## 4. Scientific Boundaries & Future Roadmap

- **Not clinical proof:** Every compound (`ONCOVEX-X2`, `ONCOVEX-7`, etc.) is an **`IN_SILICO_HYPOTHESIS`**; no patient should change or choose treatment from this repository.
- **Tier C status:** **`NOT_COMPLETED`** — wet-lab cytotoxicity, hepatocyte DILI assays, rodent PK/tox, and clinical trials remain future steps requiring qualified laboratories and ethics review.
- **Next scientific frontier:** Replace surrogate SQA fitness with direct multi-fidelity 66-state ODE evaluation, execute `exports/oncovex9_drug_qaoa_8q.qasm` on real NISQ/fault-tolerant quantum hardware when accessible, and calibrate `fm_3A4` / biliary escape against independent human mass-balance studies.

Explore the interactive monochrome browser lab at **[`docs/oncovex9_sandbox.html`](docs/oncovex9_sandbox.html)** (`https://8souldee.github.io/oncovex7-qsp-research/oncovex9_sandbox.html`).
