"""
ONCOVEX-8 Uncertainty Quantification (UQ) Engine
================================================
Mandatory UQ component implementing:
  - Monte Carlo / Sobol quasi-Monte Carlo parameter uncertainty propagation
  - Global sensitivity analysis: Spearman rank rho + Partial Rank Correlation Coefficients (PRCC)
  - Empirical prediction / credible intervals (median, IQR, 90% CI, 95% CI) + Bootstrap CIs
  - Model comparison (AIC/BIC-like parsimony & fold-error vs clinical anchors)
  - Scenario analysis (healthy, ILD, CKD-4, TB rifampin, azole, triple-hit, overdose)
  - Robustness analysis (fraction of perturbed runs preserving key conclusions)

Every major simulation result reports uncertainty rather than unsupported precision.
"""

from __future__ import annotations

import math
from typing import Any, Callable, Dict, List, Optional, Tuple

import numpy as np
from scipy.stats import qmc, rankdata, spearmanr

import oncovex7_v31_dual_organ as v31
import oncovex7_v33_system as v33

from oncovex8.multi_organ_pbpk import simulate_patient_v8


def bootstrap_ci(
    values: List[float] | np.ndarray,
    stat_fn: Callable[[np.ndarray], float] = np.mean,
    n_boot: int = 1000,
    ci: float = 0.95,
    seed: int = 20261223,
) -> Dict[str, float]:
    """Nonparametric percentile bootstrap confidence interval."""
    arr = np.asarray(values, dtype=float)
    if len(arr) == 0:
        raise ValueError("Cannot compute bootstrap CI on empty array")
    rng = np.random.default_rng(seed)
    obs = float(stat_fn(arr))
    samples = np.empty(n_boot, dtype=float)
    for i in range(n_boot):
        draw = rng.choice(arr, size=len(arr), replace=True)
        samples[i] = float(stat_fn(draw))
    alpha = (1.0 - ci) / 2.0
    return {
        "estimate": round(obs, 4),
        "ci_level": ci,
        "low": round(float(np.percentile(samples, 100.0 * alpha)), 4),
        "high": round(float(np.percentile(samples, 100.0 * (1.0 - alpha))), 4),
        "n": int(len(arr)),
        "n_boot": n_boot,
    }


def summarize_distribution(values: List[float] | np.ndarray) -> Dict[str, float]:
    """Report mean, SD, median, IQR, 90% and 95% empirical intervals."""
    arr = np.asarray(values, dtype=float)
    if len(arr) == 0:
        raise ValueError("Cannot summarize empty array")
    return {
        "n": int(len(arr)),
        "mean": round(float(np.mean(arr)), 3),
        "sd": round(float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0, 3),
        "median": round(float(np.median(arr)), 3),
        "q025": round(float(np.percentile(arr, 2.5)), 3),
        "q05": round(float(np.percentile(arr, 5.0)), 3),
        "q25": round(float(np.percentile(arr, 25.0)), 3),
        "q75": round(float(np.percentile(arr, 75.0)), 3),
        "q95": round(float(np.percentile(arr, 95.0)), 3),
        "q975": round(float(np.percentile(arr, 97.5)), 3),
        "min": round(float(np.min(arr)), 3),
        "max": round(float(np.max(arr)), 3),
    }


def compute_prcc(
    X: np.ndarray,
    y: np.ndarray,
    param_names: List[str],
) -> List[Dict[str, Any]]:
    """
    Compute Partial Rank Correlation Coefficients (PRCC) and Spearman rho
    for every input parameter against outcome vector y.
    """
    n, k = X.shape
    if n < k + 3:
        # Fallback cleanly to Spearman rho when sample size is too small for partial regression
        out = []
        for j, name in enumerate(param_names):
            rho, p = spearmanr(X[:, j], y)
            out.append({
                "parameter": name,
                "spearman_rho": round(float(0.0 if math.isnan(rho) else rho), 4),
                "prcc": None,
                "p_spearman": round(float(1.0 if math.isnan(p) else p), 5),
            })
        out.sort(key=lambda r: abs(r["spearman_rho"]), reverse=True)
        return out

    rx = np.column_stack([rankdata(X[:, j]) for j in range(k)])
    ry = rankdata(y)

    results = []
    for j, name in enumerate(param_names):
        rho, p_sp = spearmanr(X[:, j], y)
        others = [idx for idx in range(k) if idx != j]
        Z = np.column_stack([np.ones(n), rx[:, others]])
        beta_x, *_ = np.linalg.lstsq(Z, rx[:, j], rcond=None)
        beta_y, *_ = np.linalg.lstsq(Z, ry, rcond=None)
        res_x = rx[:, j] - Z @ beta_x
        res_y = ry - Z @ beta_y
        denom = float(np.linalg.norm(res_x) * np.linalg.norm(res_y))
        prcc_val = float(np.dot(res_x, res_y) / denom) if denom > 1e-12 else 0.0
        results.append({
            "parameter": name,
            "spearman_rho": round(float(0.0 if math.isnan(rho) else rho), 4),
            "prcc": round(float(np.clip(prcc_val, -1.0, 1.0)), 4),
            "p_spearman": round(float(1.0 if math.isnan(p_sp) else p_sp), 5),
        })
    results.sort(key=lambda r: abs(r["prcc"] if r["prcc"] is not None else r["spearman_rho"]), reverse=True)
    return results


DEFAULT_PARAM_PRIORS: Dict[str, Tuple[float, float, str]] = {
    "BW": (52.0, 96.0, "normal"),
    "CYP3A4_base": (0.55, 1.65, "lognormal"),
    "CYP2D6_AS": (0.0, 2.0, "uniform"),
    "k2_scale": (0.55, 1.75, "lognormal"),
    "IL6_base": (3.0, 28.0, "lognormal"),
    "pneu_sens": (0.85, 2.40, "uniform"),
    "renal_rel": (0.25, 1.00, "uniform"),
    "F_abs_gut": (0.65, 0.95, "uniform"),
}


def sample_parameter_matrix(
    n_samples: int,
    priors: Optional[Dict[str, Tuple[float, float, str]]] = None,
    seed: int = 20261223,
    method: str = "sobol",
) -> Tuple[List[str], np.ndarray]:
    """Generate deterministic parameter design matrix using Sobol QMC or pseudorandom Monte Carlo."""
    if n_samples <= 0:
        raise ValueError("n_samples must be > 0")
    priors_map = priors or DEFAULT_PARAM_PRIORS
    names = list(priors_map.keys())
    d = len(names)

    if method == "sobol":
        sampler = qmc.Sobol(d=d, scramble=True, seed=seed)
        U = sampler.random(n_samples)
    elif method == "lhs":
        sampler = qmc.LatinHypercube(d=d, seed=seed)
        U = sampler.random(n_samples)
    elif method == "mc":
        rng = np.random.default_rng(seed)
        U = rng.random((n_samples, d))
    else:
        raise ValueError(f"Unsupported sampling method '{method}'")

    from scipy.stats import lognorm as sp_lognorm, norm as sp_norm

    X = np.empty((n_samples, d), dtype=float)
    eps_u = 1e-6
    for j, name in enumerate(names):
        lo, hi, dist = priors_map[name]
        u = np.clip(U[:, j], eps_u, 1.0 - eps_u)
        if dist == "lognormal":
            # Interpret [lo, hi] as 95% central credible interval (2.5th to 97.5th percentile)
            log_lo, log_hi = math.log(max(1e-9, lo)), math.log(max(1e-8, hi))
            mu = 0.5 * (log_lo + log_hi)
            sigma = max(1e-6, (log_hi - log_lo) / (2.0 * 1.959963984540054))
            X[:, j] = sp_lognorm.ppf(u, s=sigma, scale=math.exp(mu))
        elif dist == "normal":
            # Interpret [lo, hi] as 95% central interval (mean +/- 1.96 SD), clipped strictly to positive support
            mu = 0.5 * (lo + hi)
            sigma = max(1e-6, (hi - lo) / (2.0 * 1.959963984540054))
            raw = sp_norm.ppf(u, loc=mu, scale=sigma)
            X[:, j] = np.clip(raw, max(1e-6, lo * 0.5), hi * 1.5)
        elif dist == "uniform":
            X[:, j] = lo + U[:, j] * (hi - lo)
        else:
            raise ValueError(f"Unsupported prior distribution '{dist}' for parameter '{name}'")
    return names, X


def run_monte_carlo_uq(
    drug_key: str = "oncovex_x2",
    n_samples: int = 24,
    days: int = 168,
    seed: int = 20261223,
    method: str = "sobol",
    auto_ckd_dose: bool = False,
    base_cov: Optional[Dict[str, float]] = None,
) -> Dict[str, Any]:
    """
    Propagate parameter uncertainty through the full 56-state ONCOVEX-8 BDF ODE solver.
    Returns distributions, bootstrap CIs, PRCC/Spearman sensitivity rankings, and robustness metrics.
    """
    drug = v33.DRUG_REGISTRY[drug_key]
    names, X = sample_parameter_matrix(n_samples, seed=seed, method=method)

    outcomes: Dict[str, List[float]] = {
        "end_d_change_pct": [],
        "peak_ALT": [],
        "peak_PNEU": [],
        "peak_SBP": [],
        "peak_dQTcF_ms": [],
        "min_eGFR_rel": [],
        "min_TGFB": [],
        "fvc_change_mL_yr": [],
        "is_ORR": [],
        "safe_win": [],
        "strict_audited_win": [],
        "seven_organ_safe_win": [],
    }

    template = dict(base_cov) if base_cov else {
        "BW": 70.0, "CYP3A4_base": 1.0, "CYP2D6_AS": 1.0, "I_3A4": 0.0, "IND_3A4": 1.0,
        "ADA_susceptible": 0.0, "ADA_cl_mult": 0.0, "k2_scale": 1.0, "pneu_sens": 1.0,
        "IL6_base": 6.0, "F_abs_gut": 0.86, "e_alv_base": 0.85, "chemo_boost": 0.0,
        "fib_base": 1.0, "renal_rel": 1.0, "qtcf_sensitivity": 1.0, "bm_reserve": 1.0,
        "gi_sensitivity": 1.0, "bbb_integrity": 1.0, "sbp_baseline": 122.0,
    }

    for i in range(n_samples):
        cov = dict(template)
        for j, name in enumerate(names):
            cov[name] = float(X[i, j])
        cov["e_alv_base"] = 0.62 if cov["pneu_sens"] > 1.55 else 0.85
        cov["fib_base"] = 1.15 if cov["pneu_sens"] > 1.55 else 1.0
        fvc0 = 2650.0 if cov["pneu_sens"] > 1.55 else 3200.0
        res = simulate_patient_v8(drug, cov, days=days, fvc0_ml=fvc0, auto_ckd_dose=auto_ckd_dose)
        outcomes["end_d_change_pct"].append(res["end_d_change_pct"])
        outcomes["peak_ALT"].append(res["peak_ALT"])
        outcomes["peak_PNEU"].append(res["peak_PNEU"])
        outcomes["peak_SBP"].append(res["peak_SBP"])
        outcomes["peak_dQTcF_ms"].append(res["organs"]["heart"]["peak_dQTcF_ms"])
        outcomes["min_eGFR_rel"].append(res["organs"]["kidneys"]["min_eGFR_rel"])
        outcomes["min_TGFB"].append(res["min_TGFB"])
        outcomes["fvc_change_mL_yr"].append(res["fvc_change_mL_yr"])
        outcomes["is_ORR"].append(1.0 if res["is_ORR"] else 0.0)
        outcomes["safe_win"].append(1.0 if res["safe_win"] else 0.0)
        outcomes["strict_audited_win"].append(1.0 if res["strict_audited_win"] else 0.0)
        outcomes["seven_organ_safe_win"].append(1.0 if res["seven_organ_safe_win"] else 0.0)

    summaries = {k: summarize_distribution(v) for k, v in outcomes.items() if k not in ("is_ORR", "safe_win", "strict_audited_win", "seven_organ_safe_win")}
    rates_ci = {
        k: bootstrap_ci(np.asarray(outcomes[k]) * 100.0, np.mean, n_boot=800, seed=seed)
        for k in ("is_ORR", "safe_win", "strict_audited_win", "seven_organ_safe_win")
    }

    sensitivity = {
        target: compute_prcc(X, np.asarray(outcomes[target], dtype=float), names)
        for target in ("end_d_change_pct", "peak_ALT", "peak_PNEU", "min_TGFB")
    }

    return {
        "drug_key": drug_key,
        "drug_name": drug.name,
        "sampling_method": method,
        "n_samples": n_samples,
        "seed": seed,
        "auto_ckd_dose": auto_ckd_dose,
        "parameter_names": names,
        "distributions": summaries,
        "rate_estimates_pct_95ci": rates_ci,
        "sensitivity": sensitivity,
        "samples_preview": {
            "end_d_change_pct": outcomes["end_d_change_pct"],
            "peak_ALT": outcomes["peak_ALT"],
            "peak_PNEU": outcomes["peak_PNEU"],
            "min_TGFB": outcomes["min_TGFB"],
        },
        "uncertainty_note": (
            "Empirical uncertainty bands propagate assumed prior ranges through the 56-state ODE; "
            "they do not represent clinically calibrated posterior credible intervals without patient-level data."
        ),
    }


def run_scenario_analysis(
    drug_key: str = "oncovex_x2",
    days: int = 168,
    auto_ckd_dose: bool = False,
) -> Dict[str, Any]:
    """Evaluate canonical stress-test scenarios on the 56-state engine."""
    drug = v33.DRUG_REGISTRY[drug_key]
    base = {
        "BW": 70.0, "CYP3A4_base": 1.0, "CYP2D6_AS": 1.0, "I_3A4": 0.0, "IND_3A4": 1.0,
        "ADA_susceptible": 0.0, "ADA_cl_mult": 0.0, "k2_scale": 1.0, "pneu_sens": 1.0,
        "IL6_base": 6.0, "F_abs_gut": 0.86, "e_alv_base": 0.85, "chemo_boost": 0.0,
        "fib_base": 1.0, "renal_rel": 1.0, "qtcf_sensitivity": 1.0, "bm_reserve": 1.0,
        "gi_sensitivity": 1.0, "bbb_integrity": 1.0, "sbp_baseline": 122.0,
    }
    scenarios: Dict[str, Dict[str, Any]] = {
        "healthy_reference": {"dose_mult": 1.0, "overrides": {}},
        "ild_fragile_lung": {"dose_mult": 1.0, "overrides": {"pneu_sens": 2.15, "e_alv_base": 0.62, "fib_base": 1.15, "IL6_base": 16.0}},
        "ckd_stage_4": {"dose_mult": 1.0, "overrides": {"renal_rel": 0.25}},
        "tb_rifampin": {"dose_mult": 1.0, "overrides": {"IND_3A4": 3.5}},
        "strong_azole_cyp3a4i": {"dose_mult": 1.0, "overrides": {"I_3A4": 0.65}},
        "triple_hit_pm_il6_azole": {"dose_mult": 1.0, "overrides": {"CYP2D6_AS": 0.0, "IL6_base": 35.0, "I_3A4": 0.65}},
        "overdose_5x": {"dose_mult": 5.0, "overrides": {}},
    }
    results: Dict[str, Any] = {}
    for sc_name, spec in scenarios.items():
        cov = dict(base)
        cov.update(spec["overrides"])
        dm = spec["dose_mult"]
        fvc0 = 2650.0 if cov["pneu_sens"] > 1.5 else 3200.0
        r = simulate_patient_v8(
            drug, cov,
            dose_a_mg=80.0 * dm,
            dose_b_mg_kg=3.0 * min(dm, 10.0),
            days=days, fvc0_ml=fvc0,
            auto_ckd_dose=auto_ckd_dose,
        )
        results[sc_name] = {
            "end_d_change_pct": r["end_d_change_pct"],
            "is_ORR": r["is_ORR"],
            "peak_ALT": r["peak_ALT"],
            "peak_PNEU": r["peak_PNEU"],
            "peak_SBP": r["peak_SBP"],
            "peak_dQTcF_ms": r["organs"]["heart"]["peak_dQTcF_ms"],
            "min_eGFR_rel": r["organs"]["kidneys"]["min_eGFR_rel"],
            "nadir_ANC": r["nadir_ANC"],
            "peak_GI_TOX": r["organs"]["gastrointestinal"]["peak_GI_TOX"],
            "peak_CNS_TOX": r["organs"]["cns"]["peak_CNS_TOX"],
            "min_TGFB": r["min_TGFB"],
            "fvc_change_mL_yr": r["fvc_change_mL_yr"],
            "safe_win": r["safe_win"],
            "strict_audited_win": r["strict_audited_win"],
            "seven_organ_safe_win": r["seven_organ_safe_win"],
        }
    return {"drug_key": drug_key, "drug_name": drug.name, "scenarios": results}


def run_robustness_analysis(
    drug_key: str = "oncovex_x2",
    perturb_levels: Tuple[float, ...] = (0.20, 0.50),
    n_per_level: int = 8,
    seed: int = 20261223,
    days: int = 168,
) -> Dict[str, Any]:
    """Test how strongly key conclusions hold under ±20% and ±50% parameter perturbations."""
    drug = v33.DRUG_REGISTRY[drug_key]
    rng = np.random.default_rng(seed)
    base = {
        "BW": 70.0, "CYP3A4_base": 1.0, "CYP2D6_AS": 1.0, "I_3A4": 0.0, "IND_3A4": 1.0,
        "ADA_susceptible": 0.0, "ADA_cl_mult": 0.0, "k2_scale": 1.0, "pneu_sens": 1.0,
        "IL6_base": 6.0, "F_abs_gut": 0.86, "e_alv_base": 0.85, "chemo_boost": 0.0,
        "fib_base": 1.0, "renal_rel": 1.0, "qtcf_sensitivity": 1.0, "bm_reserve": 1.0,
        "gi_sensitivity": 1.0, "bbb_integrity": 1.0, "sbp_baseline": 122.0,
    }
    levels_out: Dict[str, Any] = {}
    for eps in perturb_levels:
        orr_ok, safe_ok, strict_ok, no_gr3_alt, no_gr3_pneu = 0, 0, 0, 0, 0
        dd_vals: List[float] = []
        for _ in range(n_per_level):
            cov = dict(base)
            for k in ("BW", "CYP3A4_base", "k2_scale", "IL6_base", "pneu_sens", "qtcf_sensitivity"):
                cov[k] = float(base[k] * rng.uniform(1.0 - eps, 1.0 + eps))
            cov["renal_rel"] = float(np.clip(rng.uniform(1.0 - eps, 1.0), 0.25, 1.0))
            r = simulate_patient_v8(drug, cov, days=days)
            dd_vals.append(r["end_d_change_pct"])
            orr_ok += int(r["is_ORR"])
            safe_ok += int(r["safe_win"])
            strict_ok += int(r["strict_audited_win"])
            no_gr3_alt += int(not r["gr3_ALT"])
            no_gr3_pneu += int(not r["gr3_PNEU"])
        levels_out[f"pm_{int(eps*100)}pct"] = {
            "n_runs": n_per_level,
            "orr_preserved_pct": round(100.0 * orr_ok / n_per_level, 1),
            "safe_win_preserved_pct": round(100.0 * safe_ok / n_per_level, 1),
            "strict_win_preserved_pct": round(100.0 * strict_ok / n_per_level, 1),
            "no_gr3_alt_pct": round(100.0 * no_gr3_alt / n_per_level, 1),
            "no_gr3_pneu_pct": round(100.0 * no_gr3_pneu / n_per_level, 1),
            "end_d_summary": summarize_distribution(dd_vals),
        }
    return {"drug_key": drug_key, "drug_name": drug.name, "robustness": levels_out}


def compare_models(
    model_predictions: List[Dict[str, Any]],
    observed_benchmarks: Dict[str, float],
) -> List[Dict[str, Any]]:
    """
    Compare candidate model configurations against shared published benchmarks using
    RMSE, mean absolute fold-error, and AIC-like parsimony score (lower = better).
    """
    ranked: List[Dict[str, Any]] = []
    keys = list(observed_benchmarks.keys())
    n = max(1, len(keys))
    for m in model_predictions:
        preds = m["predictions"]
        k_params = int(m.get("n_free_parameters", 1))
        sq_errs = []
        fold_errs = []
        for key in keys:
            obs = float(observed_benchmarks[key])
            pred = float(preds[key])
            sq_errs.append((pred - obs) ** 2)
            if obs > 0 and pred > 0:
                fold_errs.append(max(pred / obs, obs / pred))
            else:
                fold_errs.append(float("inf"))
        mse = float(np.mean(sq_errs))
        rmse = math.sqrt(mse)
        gmfe = float(np.exp(np.mean(np.log([fe for fe in fold_errs if math.isfinite(fe)])))) if any(math.isfinite(fe) for fe in fold_errs) else float("inf")
        aic_proxy = 2.0 * k_params + n * math.log(max(1e-9, mse))
        bic_proxy = k_params * math.log(max(2, n)) + n * math.log(max(1e-9, mse))
        ranked.append({
            "model_name": m["name"],
            "n_states": m.get("n_states"),
            "n_free_parameters": k_params,
            "rmse": round(rmse, 3),
            "gmfe": round(gmfe, 3) if math.isfinite(gmfe) else None,
            "aic_proxy": round(aic_proxy, 2),
            "bic_proxy": round(bic_proxy, 2),
        })
    ranked.sort(key=lambda r: r["aic_proxy"])
    return ranked
