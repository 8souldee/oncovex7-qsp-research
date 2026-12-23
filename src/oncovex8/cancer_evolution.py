"""
ONCOVEX-8 Cancer Evolution Engine
=================================
Standalone mathematical tumour-evolution & clonal-heterogeneity module modeling:
  - 4-clone hierarchy: Sensitive (S), Drug-Tolerant Persister (P),
    Acquired-Resistant (R_acq), Pre-existing Resistant (R_pre)
  - Carrying-capacity competition (Simeoni-capped, Logistic, or Gompertz growth)
  - Phenotypic plasticity (S <-> P) and mutation-driven resistance (P -> R_acq)
  - Tumour microenvironment (hypoxia / normoxia, TGF-beta immunosuppression, drug penetration)
  - Treatment-induced evolutionary selection (continuous vs adaptive/intermittent therapy)
  - Heterogeneity metrics: Shannon entropy, Simpson diversity, resistance dominance time

All outcomes are computational hypotheses, NOT experimentally established facts.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Any, Dict, List, Optional

import numpy as np
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class EvolutionParameters:
    growth_model: str = "logistic"       # "logistic" | "gompertz" | "simeoni"
    carrying_capacity_cm3: float = 220.0
    r_s_day: float = 0.0110              # Sensitive intrinsic growth rate (1/d)
    r_p_day: float = 0.0040              # Persister slow-cycling growth rate (1/d)
    r_r_acq_day: float = 0.0095          # Acquired-resistant growth rate (mild fitness cost)
    r_r_pre_day: float = 0.0090          # Pre-existing resistant growth rate (mild fitness cost)
    mu_sp_day: float = 3.0e-4            # S -> P plasticity rate (1/d)
    mu_ps_day: float = 4.0e-5            # P -> S reversion rate (off-drug recovery)
    mu_pr_day: float = 4.5e-5            # P -> R_acq mutation rate (1/d)
    stress_plasticity_mult: float = 3.0  # Drug-induced acceleration of S -> P
    kill_tki_s_day: float = 0.0220       # TKI kill on S (1/d)
    kill_imm_s_day: float = 0.0110       # Immune kill on S (1/d)
    kill_p_rel: float = 0.20             # Relative kill sensitivity of P
    kill_r_tki_rel: float = 0.04         # Relative TKI sensitivity of resistant clones
    kill_r_imm_rel: float = 0.30         # Relative immune sensitivity of resistant clones
    hypoxia_penetration_penalty: float = 0.25  # Reduced kill in hypoxic core
    tgfb_immune_suppression: float = 0.20
    resistance_pressure_mult: float = 1.0      # From multi-omics profile (assumed modifier)

    def __post_init__(self) -> None:
        if self.growth_model not in ("logistic", "gompertz", "simeoni"):
            raise ValueError(f"Unsupported growth_model: {self.growth_model}")
        if self.carrying_capacity_cm3 <= 0:
            raise ValueError("carrying_capacity_cm3 must be > 0")


EVOLUTION_ASSUMPTIONS: List[str] = [
    "Well-mixed ODE clone compartments with scalar hypoxia/penetration penalty (no full 3D PDE geometry).",
    "Resistant clones carry a mild baseline fitness cost relative to sensitive cells (enabling adaptive therapy benefit).",
    "Drug-induced stress amplifies reversible S -> P persister plasticity (assumed multiplier).",
    "Exact mutation rates (mu_SP, mu_PS, mu_PR) are order-of-magnitude assumptions lacking tumour-specific wet-lab measurements.",
    "Carrying capacity K represents nutrient/vascular ceiling and is assumed constant unless altered by TME.",
]


def shannon_entropy(fractions: np.ndarray) -> float:
    f = fractions[fractions > 1e-12]
    return float(-np.sum(f * np.log(f))) if len(f) > 0 else 0.0


def simpson_diversity(fractions: np.ndarray) -> float:
    return float(max(0.0, 1.0 - np.sum(fractions ** 2)))


def _schedule_active(day: float, schedule: str) -> float:
    """Return drug intensity multiplier in [0, 1] for a given schedule."""
    if schedule == "none":
        return 0.0
    if schedule == "continuous":
        return 1.0
    if schedule == "intermittent_2on_1off":
        return 1.0 if (int(day) % 21) < 14 else 0.0
    if schedule == "pulse_1on_1off":
        return 1.0 if (int(day) % 14) < 7 else 0.0
    raise ValueError(f"Unknown evolution schedule '{schedule}'")


def simulate_evolution(
    v0_cm3: float = 35.0,
    init_fracs: tuple[float, float, float, float] = (0.935, 0.050, 0.005, 0.010),
    params: Optional[EvolutionParameters] = None,
    schedule: str = "continuous",
    days: int = 360,
    hypoxia_base: float = 0.35,
    tgfb_base: float = 1.0,
    adaptive_pause_ratio: float = 0.50,
    adaptive_resume_ratio: float = 1.00,
    tki_intensity: float = 1.0,
    imm_intensity: float = 1.0,
) -> Dict[str, Any]:
    """
    Simulate 4-clone tumour evolution over `days` under continuous, intermittent,
    or adaptive (Gatenby-style burden-triggered) treatment.
    """
    if v0_cm3 <= 0:
        raise ValueError("v0_cm3 must be > 0")
    if days <= 0:
        raise ValueError("days must be > 0")
    if abs(sum(init_fracs) - 1.0) > 1e-3:
        raise ValueError(f"init_fracs must sum to 1.0 (got {sum(init_fracs):.4f})")
    p = params or EvolutionParameters()

    def _growth_factor(v_tot: float) -> float:
        if p.growth_model == "logistic":
            return max(0.0, 1.0 - v_tot / p.carrying_capacity_cm3)
        if p.growth_model == "gompertz":
            # Canonical normalized Gompertz: r_0 * ln(K / V) / ln(K / V_0) so rate(V_0) = r_0
            v_safe = max(1e-9, min(v_tot, p.carrying_capacity_cm3))
            denom = max(1e-6, math.log(p.carrying_capacity_cm3 / max(1e-6, v0_cm3)))
            return max(0.0, math.log(p.carrying_capacity_cm3 / v_safe) / denom)
        # simeoni smooth cap
        lam1 = max(0.1, p.carrying_capacity_cm3 * 0.008)
        return 1.0 / ((1.0 + (p.r_s_day * v_tot / lam1) ** 8.0) ** (1.0 / 8.0))

    y = np.array([v0_cm3 * f for f in init_fracs], dtype=float)
    on_drug = True if schedule == "adaptive" else False
    adaptive_switches = 0

    t_days: List[int] = [0]
    s_hist: List[float] = [float(y[0])]
    p_hist: List[float] = [float(y[1])]
    ra_hist: List[float] = [float(y[2])]
    rp_hist: List[float] = [float(y[3])]
    tot_hist: List[float] = [float(np.sum(y))]
    drug_on_hist: List[int] = [1 if (schedule != "none") else 0]
    shannon_hist: List[float] = [shannon_entropy(y / max(1e-12, np.sum(y)))]
    simpson_hist: List[float] = [simpson_diversity(y / max(1e-12, np.sum(y)))]
    res_frac_hist: List[float] = [float((y[2] + y[3]) / max(1e-12, np.sum(y)))]
    hypox_hist: List[float] = [float(hypoxia_base)]

    t_res_50: Optional[int] = None
    on_days = 0

    for d in range(days):
        v_cur = float(np.sum(y))
        if schedule == "adaptive":
            if on_drug and v_cur <= adaptive_pause_ratio * v0_cm3:
                on_drug = False
                adaptive_switches += 1
            elif (not on_drug) and v_cur >= adaptive_resume_ratio * v0_cm3:
                on_drug = True
                adaptive_switches += 1
            active = 1.0 if on_drug else 0.0
        else:
            active = _schedule_active(d, schedule)

        if active > 0.5:
            on_days += 1

        def rhs(_t: float, state: np.ndarray) -> np.ndarray:
            s_c, p_c, ra_c, rp_c = np.maximum(0.0, state)
            vt = s_c + p_c + ra_c + rp_c
            gf = _growth_factor(vt)
            # Continuous burden-dependent hypoxia (no discontinuous drug-toggle jump)
            hypox = float(np.clip(hypoxia_base * (vt / (vt + 18.0)), 0.05, 0.90))
            pen = max(0.35, 1.0 - p.hypoxia_penetration_penalty * hypox)
            imm_sup = 1.0 / (1.0 + p.tgfb_immune_suppression * max(0.0, tgfb_base - 0.5))

            k_tki = active * tki_intensity * p.kill_tki_s_day * pen
            k_imm = active * imm_intensity * p.kill_imm_s_day * imm_sup * (0.85 + 0.15 * pen)

            mu_sp = p.mu_sp_day * p.resistance_pressure_mult * (1.0 + p.stress_plasticity_mult * active)
            mu_ps = p.mu_ps_day * (1.5 if active < 0.5 else 0.5)
            mu_pr = p.mu_pr_day * p.resistance_pressure_mult * (1.0 + 0.8 * active)

            ds = p.r_s_day * gf * s_c - (k_tki + k_imm) * s_c - mu_sp * s_c + mu_ps * p_c
            dp = p.r_p_day * gf * p_c + mu_sp * s_c - (mu_ps + mu_pr) * p_c - p.kill_p_rel * (k_tki + k_imm) * p_c
            dra = p.r_r_acq_day * gf * ra_c + mu_pr * p_c - (p.kill_r_tki_rel * k_tki + p.kill_r_imm_rel * k_imm) * ra_c
            drp = p.r_r_pre_day * gf * rp_c - (p.kill_r_tki_rel * k_tki + p.kill_r_imm_rel * k_imm) * rp_c
            return np.array([ds, dp, dra, drp], dtype=float)

        sol = solve_ivp(rhs, (float(d), float(d + 1)), y, method="Radau", rtol=1e-6, atol=1e-9)
        if not sol.success:
            raise RuntimeError(f"Evolution ODE solver failed on day {d}: {sol.message}")
        # Enforce 1-cell biological extinction floor (1 cm^3 ~= 1e9 cells -> 1 cell = 1e-9 cm^3)
        y = np.where(sol.y[:, -1] < 1.0e-9, 0.0, sol.y[:, -1])
        vt = float(np.sum(y))
        fracs = y / max(1e-12, vt)
        rf = float(fracs[2] + fracs[3])
        if t_res_50 is None and rf >= 0.50:
            t_res_50 = d + 1

        t_days.append(d + 1)
        s_hist.append(round(float(y[0]), 4))
        p_hist.append(round(float(y[1]), 4))
        ra_hist.append(round(float(y[2]), 4))
        rp_hist.append(round(float(y[3]), 4))
        tot_hist.append(round(vt, 4))
        drug_on_hist.append(1 if active > 0.5 else 0)
        shannon_hist.append(round(shannon_entropy(fracs), 4))
        simpson_hist.append(round(simpson_diversity(fracs), 4))
        res_frac_hist.append(round(rf, 4))
        hypox_hist.append(round(float(np.clip(hypoxia_base * (vt / (vt + 18.0)), 0.05, 0.90)), 4))

    end_dd = 100.0 * ((tot_hist[-1] / v0_cm3) ** (1.0 / 3.0) - 1.0)
    nadir_v = min(tot_hist)
    nadir_dd = 100.0 * ((nadir_v / v0_cm3) ** (1.0 / 3.0) - 1.0)
    # Time to progression (> +20% diameter above nadir or baseline)
    prog_thresh = max(nadir_v, 0.01) * (1.20 ** 3)
    ttp_days: Optional[int] = None
    nadir_idx = int(np.argmin(tot_hist))
    for idx in range(nadir_idx + 1, len(tot_hist)):
        if tot_hist[idx] >= prog_thresh:
            ttp_days = t_days[idx]
            break

    return {
        "schedule": schedule,
        "parameters": asdict(p),
        "days": days,
        "drug_on_days": on_days,
        "drug_on_fraction": round(on_days / days, 3),
        "adaptive_switches": adaptive_switches,
        "end_volume_cm3": round(tot_hist[-1], 3),
        "end_diameter_change_pct": round(end_dd, 2),
        "nadir_diameter_change_pct": round(nadir_dd, 2),
        "final_resistant_fraction": round(res_frac_hist[-1], 4),
        "time_to_resistance_50pct_days": t_res_50,
        "time_to_progression_days": ttp_days,
        "final_shannon_entropy": shannon_hist[-1],
        "final_simpson_diversity": simpson_hist[-1],
        "timeseries": {
            "day": t_days,
            "S_cm3": s_hist,
            "P_cm3": p_hist,
            "R_acq_cm3": ra_hist,
            "R_pre_cm3": rp_hist,
            "total_cm3": tot_hist,
            "resistant_fraction": res_frac_hist,
            "shannon_entropy": shannon_hist,
            "simpson_diversity": simpson_hist,
            "hypoxia": hypox_hist,
            "drug_on": drug_on_hist,
        },
        "assumptions": EVOLUTION_ASSUMPTIONS,
        "disclaimer": (
            "Simulated evolutionary dynamics represent mathematical hypotheses derived from "
            "assumed transition and competition parameters, NOT experimentally established biological facts."
        ),
    }


def compare_treatment_strategies(
    v0_cm3: float = 35.0,
    params: Optional[EvolutionParameters] = None,
    days: int = 360,
) -> Dict[str, Any]:
    """Compare none, continuous, intermittent, and adaptive strategies side by side."""
    strategies = ("none", "continuous", "intermittent_2on_1off", "adaptive")
    runs = {s: simulate_evolution(v0_cm3=v0_cm3, params=params, schedule=s, days=days) for s in strategies}
    summary = {
        s: {
            "end_volume_cm3": r["end_volume_cm3"],
            "end_diameter_change_pct": r["end_diameter_change_pct"],
            "nadir_diameter_change_pct": r["nadir_diameter_change_pct"],
            "final_resistant_fraction": r["final_resistant_fraction"],
            "time_to_resistance_50pct_days": r["time_to_resistance_50pct_days"],
            "time_to_progression_days": r["time_to_progression_days"],
            "drug_on_fraction": r["drug_on_fraction"],
            "final_shannon_entropy": r["final_shannon_entropy"],
        }
        for s, r in runs.items()
    }
    return {
        "summary": summary,
        "runs": runs,
        "assumptions": EVOLUTION_ASSUMPTIONS,
    }
