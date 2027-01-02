"""
Main analysis module for binding isotherm fitting.

This module contains the core analysis functions for fitting NMR titration data
to various thermodynamic binding models and performing statistical diagnostics.

Author: Filip Hládek
License: MIT
"""

import logging
import os
import traceback
from typing import Any, Dict, List, Optional, Tuple, Union

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from .models import apply_model_overrides, model_definitions
from scipy import stats
from scipy.linalg import svd
from scipy.optimize import curve_fit, least_squares, minimize_scalar
from scipy.stats import pearsonr, spearmanr
from statsmodels.api import OLS, add_constant
from tabulate import tabulate
from .utils import (
    autocorrelation_tests,
    collect_global_max_deltadelta,
    DiagnosticThresholds,
    custom_residual_pattern_test,
    make_rng,
    save_combined_csv,
    validate_data,
)

# Type aliases for clarity
ArrayLike = Union[np.ndarray, list, float]


def smart_initial_guess(
    model_func,
    guess: List[float],
    bounds: Tuple[List[float], List[float]],
    H0: np.ndarray,
    d_delta_exp: np.ndarray,
    step: int = 10,
    max_iter: int = 10,
) -> np.ndarray:
    """
    Intelligently refine initial parameter guesses using multiple strategies.

    This redesigned function combines data-driven estimation with multi-scale
    optimization to find much better starting points for curve fitting.

    Args:
        model_func: The model function to test
        guess: Initial parameter guess
        bounds: Parameter bounds (lower, upper)
        H0: Host concentration data
        d_delta_exp: Experimental data to fit
        step: Step size for parameter perturbation (legacy parameter)
        max_iter: Maximum number of iterations

    Returns:
        Improved initial guess
    """
    
    # Ensure initial guess respects bounds and has minimum values
    guess = np.array(guess, dtype=float)
    lower_bounds, upper_bounds = bounds
    
    # Apply strict bounds checking with minimum values
    for i in range(len(guess)):
        if i < len(lower_bounds) and i < len(upper_bounds):
            # Ensure Ka (usually first parameter) has minimum value > 0
            if i == 0:  # Binding constant
                min_ka = max(lower_bounds[i], 1e-6)  # Minimum Ka = 1e-6 M^-1
                guess[i] = np.clip(guess[i], min_ka, upper_bounds[i])
            else:
                guess[i] = np.clip(guess[i], lower_bounds[i], upper_bounds[i])
    
    # Phase 1: Data-driven parameter estimation
    data_driven_guess = _estimate_parameters_from_data(H0, d_delta_exp, guess, bounds)
    
    # Phase 2: Multi-scale grid search with adaptive steps
    grid_optimized_guess = _adaptive_grid_search(
        model_func, data_driven_guess, bounds, H0, d_delta_exp, max_iter
    )
    
    # Phase 3: Fine-tune with coordinate descent
    final_guess = _coordinate_descent_refinement(
        model_func, grid_optimized_guess, bounds, H0, d_delta_exp
    )
    
    # Final bounds check to ensure no invalid values
    for i in range(len(final_guess)):
        if i < len(lower_bounds) and i < len(upper_bounds):
            if i == 0:  # Binding constant
                min_ka = max(lower_bounds[i], 1e-6)
                final_guess[i] = np.clip(final_guess[i], min_ka, upper_bounds[i])
            else:
                final_guess[i] = np.clip(final_guess[i], lower_bounds[i], upper_bounds[i])
    
    return final_guess


def _estimate_parameters_from_data(H0: np.ndarray, d_delta_exp: np.ndarray, 
                                   initial_guess: List[float], 
                                   bounds: Tuple[List[float], List[float]]) -> np.ndarray:
    """
    Estimate parameters directly from experimental data characteristics.
    
    This function analyzes the binding curve shape to provide intelligent
    initial estimates for binding constants and chemical shift parameters.
    
    Args:
        H0: Host concentration data
        d_delta_exp: Experimental chemical shift changes
        initial_guess: Initial parameter guess to refine
        bounds: Parameter bounds as (lower, upper) tuple
        
    Returns:
        Improved parameter guess based on data analysis
    """
    guess = np.array(initial_guess, dtype=float)
    lower_bounds, upper_bounds = bounds
    
    # Basic data analysis
    max_shift = np.max(np.abs(d_delta_exp))
    min_shift = np.min(d_delta_exp)
    
    # Skip if no significant binding observed
    if max_shift < 1.0:
        return guess
    
    # Find saturation behavior (use last 20% of data points)
    n_points = len(d_delta_exp)
    tail_start = max(1, int(0.8 * n_points))
    saturation_level = np.mean(np.abs(d_delta_exp[tail_start:]))
    
    # Estimate Ka from half-saturation point
    half_sat_target = saturation_level / 2.0
    
    # Find the point closest to half-saturation
    if max_shift > half_sat_target:
        half_idx = np.argmin(np.abs(np.abs(d_delta_exp) - half_sat_target))
        half_sat_H = H0[half_idx]
        
        # Estimate Ka based on binding model assumptions
        # For 1:1 binding: Ka ≈ 1/([H]_half) when guest is in excess
        if half_sat_H > 0:
            ka_estimate = 1.0 / half_sat_H
            
            # Apply reasonable bounds based on typical NMR binding constants
            ka_estimate = np.clip(ka_estimate, 1, 10000)
            
            # Update Ka parameter (usually first parameter) with minimum bound
            if len(guess) > 0 and 0 < len(lower_bounds):
                min_ka = max(lower_bounds[0], 1e-6)  # Ensure minimum Ka > 0
                ka_bounded = np.clip(ka_estimate, min_ka, upper_bounds[0])
                guess[0] = ka_bounded
    
    # Ensure Ka is never zero or negative
    if len(guess) > 0:
        min_ka = max(lower_bounds[0] if len(lower_bounds) > 0 else 1e-6, 1e-6)
        if guess[0] <= 0:
            guess[0] = min_ka
    
    # Estimate chemical shift parameters from data magnitude
    shift_estimate = max_shift * 1.2  # Slightly larger than observed maximum
    
    # Update chemical shift parameters (usually the last parameters)
    for i in range(len(guess)):
        # Look for parameters that could be chemical shifts (unbounded below, large upper bound)
        if (i < len(lower_bounds) and 
            lower_bounds[i] == -np.inf and 
            upper_bounds[i] == np.inf):
            
            # This looks like a chemical shift parameter
            if shift_estimate != 0:
                guess[i] = shift_estimate if d_delta_exp[-1] > d_delta_exp[0] else -shift_estimate
    
    # For multi-parameter models, apply heuristics
    if len(guess) >= 4:  # Models like HG₂, H₂G
        # Second binding constant is typically weaker (statistical factor of ~4)
        if len(guess) > 1 and guess[0] > 0:
            guess[1] = max(guess[0] / 4.0, 1e-6)  # Ensure minimum value
            guess[1] = np.clip(guess[1], 
                             max(lower_bounds[1], 1e-6) if len(lower_bounds) > 1 else 1e-6, 
                             upper_bounds[1] if len(upper_bounds) > 1 else guess[0])
    
    return guess


def _adaptive_grid_search(model_func, initial_guess: np.ndarray, 
                         bounds: Tuple[List[float], List[float]],
                         H0: np.ndarray, d_delta_exp: np.ndarray,
                         max_iter: int = 10) -> np.ndarray:
    """
    Perform adaptive multi-scale grid search optimization.
    
    This uses different step sizes for different parameter types and
    progressively refines the search around the best candidates.
    
    Args:
        model_func: Model function to optimize
        initial_guess: Initial parameter values
        bounds: Parameter bounds as (lower, upper) tuple
        H0: Host concentration data
        d_delta_exp: Experimental data to fit
        max_iter: Maximum optimization iterations
        
    Returns:
        Optimized parameter guess from grid search
    """
    best_guess = initial_guess.copy()
    lower_bounds, upper_bounds = bounds
    
    # Ensure Ka parameters have minimum values
    for i in range(len(best_guess)):
        if i < len(lower_bounds):
            if i == 0 or i == 1:
                min_val = max(lower_bounds[i], 1e-6)
                best_guess[i] = max(best_guess[i], min_val)
    
    try:
        # Initial evaluation with error handling
        test_vals = model_func(H0, *best_guess)
        if np.any(np.isnan(test_vals)) or np.any(np.isinf(test_vals)):
            raise ValueError("Initial guess produces invalid model values")
        best_rmse = np.sqrt(np.mean((test_vals - d_delta_exp) ** 2))
    except Exception:
        best_rmse = np.inf
    
    # Define adaptive step sizes based on parameter characteristics
    step_factors = []
    for i in range(len(best_guess)):
        param_val = abs(best_guess[i])
        
        if param_val == 0:
            step_factors.append(1.0)
        elif param_val < 1:
            step_factors.append(0.1)  # Small steps for parameters < 1
        elif param_val < 100:
            step_factors.append(param_val * 0.2)  # 20% steps for medium parameters
        else:
            step_factors.append(param_val * 0.5)  # 50% steps for large parameters
    
    # Multi-scale search: coarse to fine
    scale_factors = [2.0, 1.0, 0.5, 0.2]  # Multiple scales
    
    for scale in scale_factors:
        improved_this_scale = False
        
        for iteration in range(max_iter // len(scale_factors)):
            improved_this_iter = False
            
            # Try all parameter combinations
            for i in range(len(best_guess)):
                current_step = step_factors[i] * scale
                
                # Try both directions with current step size
                for direction in [-1, 1]:
                    candidate = best_guess.copy()
                    candidate[i] += direction * current_step
                    
                    # Respect bounds with special handling for Ka parameters
                    if i < len(lower_bounds):
                        if i == 0 or i == 1:  # Ka and Kd parameters
                            min_val = max(lower_bounds[i], 1e-6)
                            candidate[i] = np.clip(candidate[i], min_val, upper_bounds[i])
                        else:
                            candidate[i] = np.clip(candidate[i], lower_bounds[i], upper_bounds[i])
                    
                    try:
                        fit_vals = model_func(H0, *candidate)
                        # Check for invalid results
                        if np.any(np.isnan(fit_vals)) or np.any(np.isinf(fit_vals)):
                            continue
                            
                        rmse = np.sqrt(np.mean((fit_vals - d_delta_exp) ** 2))
                        
                        if rmse < best_rmse:
                            best_guess = candidate.copy()
                            best_rmse = rmse
                            improved_this_iter = True
                            improved_this_scale = True
                            
                    except Exception:
                        continue
            
            # If no improvement in this iteration, try smaller steps
            if not improved_this_iter:
                for i in range(len(step_factors)):
                    step_factors[i] *= 0.5
        
        # If no improvement at this scale, move to next scale
        if not improved_this_scale:
            continue
    
    return best_guess


def _coordinate_descent_refinement(model_func, initial_guess: np.ndarray,
                                 bounds: Tuple[List[float], List[float]],
                                 H0: np.ndarray, d_delta_exp: np.ndarray) -> np.ndarray:
    """
    Fine-tune parameters using coordinate descent with golden section search.
    
    This provides final refinement by optimizing each parameter individually
    using a more sophisticated 1D optimization approach.
    
    Args:
        model_func: Model function to optimize
        initial_guess: Initial parameter values
        bounds: Parameter bounds as (lower, upper) tuple
        H0: Host concentration data
        d_delta_exp: Experimental data to fit
        
    Returns:
        Refined parameter guess
    """
    best_guess = initial_guess.copy()
    lower_bounds, upper_bounds = bounds
    
    # Ensure Ka parameters have minimum values
    for i in range(len(best_guess)):
        if i < len(lower_bounds):
            if i == 0 or i == 1:
                min_val = max(lower_bounds[i], 1e-6)
                best_guess[i] = max(best_guess[i], min_val)
    
    try:
        test_vals = model_func(H0, *best_guess)
        if np.any(np.isnan(test_vals)) or np.any(np.isinf(test_vals)):
            return best_guess  # Return without refinement if initial guess is bad
        best_rmse = np.sqrt(np.mean((test_vals - d_delta_exp) ** 2))
    except Exception:
        return best_guess
    
    # Refine each parameter individually
    max_refinement_iter = 3
    
    for refinement_iter in range(max_refinement_iter):
        improved = False
        
        for i in range(len(best_guess)):
            # Define objective function for parameter i
            def param_objective(x):
                candidate = best_guess.copy()
                candidate[i] = x
                try:
                    fit_vals = model_func(H0, *candidate)
                    if np.any(np.isnan(fit_vals)) or np.any(np.isinf(fit_vals)):
                        return np.inf
                    return np.sqrt(np.mean((fit_vals - d_delta_exp) ** 2))
                except Exception:
                    return np.inf
            
            # Set search bounds for this parameter
            if i < len(lower_bounds) and i < len(upper_bounds):
                if i == 0 or i == 1:  # Ka and Kd parameters
                    min_val = max(lower_bounds[i], 1e-6)
                    param_lower = max(min_val, best_guess[i] - abs(best_guess[i]) * 0.5)
                    param_upper = min(upper_bounds[i], best_guess[i] + abs(best_guess[i]) * 0.5)
                else:
                    param_lower = max(lower_bounds[i], best_guess[i] - abs(best_guess[i]))
                    param_upper = min(upper_bounds[i], best_guess[i] + abs(best_guess[i]))
                
                # Ensure valid bounds
                if param_lower >= param_upper:
                    continue
                    
                try:
                    # Use scalar optimization for this parameter
                    result = minimize_scalar(
                        param_objective,
                        bounds=(param_lower, param_upper),
                        method='bounded',
                        options={'maxiter': 20}
                    )
                    
                    if result.success and result.fun < best_rmse:
                        best_guess[i] = result.x
                        best_rmse = result.fun
                        improved = True
                        
                except Exception:
                    continue
        
        # Stop if no improvement
        if not improved:
            break
    
    return best_guess


# Enhanced fitting functions removed - the main benefit comes from smart_initial_guess
# The complex weighting/scaling approaches showed no improvement over standard methods
# Keep it simple and focus on what works: better initial parameter estimates


def enhanced_curve_fit(model_name: str, model_func, H0: np.ndarray, d_delta_exp: np.ndarray,
                      initial_guess: list, bounds: tuple, maxfev: int = 100000) -> tuple:
    """
    Enhanced curve fitting with convergence detection and detailed logging.
    
    Wraps scipy's curve_fit to track function evaluations and detect potential
    convergence issues, providing detailed warnings when fits may be unreliable.
    
    Args:
        model_name: Name of the binding model being fitted
        model_func: Model function to fit
        H0: Total host concentration array
        d_delta_exp: Experimental chemical shift changes to fit
        initial_guess: Initial parameter guess
        bounds: Parameter bounds as (lower, upper) tuple
        maxfev: Maximum function evaluations (default: 100000)
        
    Returns:
        Tuple of (parameters, covariance_matrix) from curve_fit
        
    Raises:
        RuntimeError: If curve fitting fails
    """
    # Track function evaluations
    eval_count = [0]
    
    def wrapped_func(x, *params):
        eval_count[0] += 1
        return model_func(x, *params)
    
    try:
        params, covariance = curve_fit(
            wrapped_func, H0, d_delta_exp,
            p0=initial_guess,
            bounds=bounds,
            maxfev=maxfev
        )
        
        # Log actual function evaluations
        logging.info(f"[{model_name}] Function evaluations: {eval_count[0]}")
        
        # Check if maxfev was hit (indicates potential non-convergence)
        if eval_count[0] >= maxfev * 0.95:  # Within 5% of limit
            logging.warning(
                f"[{model_name}] Approached maxfev limit ({eval_count[0]}/{maxfev}). "
                "Fit may not have converged properly."
            )
            
            # Calculate fit quality
            residuals = d_delta_exp - model_func(H0, *params)
            rmse = np.sqrt(np.mean(residuals**2))
            max_data = np.max(np.abs(d_delta_exp))
            
            # If RMSE is more than 20% of data range, warn about poor fit
            if rmse > 0.2 * max_data:
                logging.warning(
                    f"[{model_name}] Poor fit quality (RMSE={rmse:.4f}, "
                    f"{100*rmse/max_data:.1f}% of data range). "
                    "Consider trying different initial guesses."
                )
        
        return params, covariance
        
    except RuntimeError as e:
        if "maxfev" in str(e).lower():
            logging.error(
                f"[{model_name}] Failed to converge within {maxfev} function evaluations. "
                f"Actual evaluations: {eval_count[0]}"
            )
        raise e
    except Exception as e:
        logging.error(f"[{model_name}] Fitting failed: {e}")
        raise e


def metric_value_range(metric: str) -> str:
    """
    Get the typical value range for a given diagnostic metric.
    
    Args:
        metric: Name of the diagnostic metric
        
    Returns:
        String describing the typical value range
    """
    """
    Get the expected value range for a given metric.

    Args:
        metric: Name of the metric

    Returns:
        String describing the expected range
    """
    ranges = {
        "r2": "0 to 1",
        "rmse": "0 to ∞",
        "wrmse": "0 to ∞",
        "aic": "−∞ to ∞",
        "bic": "−∞ to ∞",
        "normality": "✓ / ✗",
        "ljung": "0 to 1 (p-value)",
        "reset": "0 to 1 (p-value)",
        "pearson": "−1 to 1",
        "spearman": "−1 to 1",
        "rolling_r2": "0 to 1",
    }
    return ranges.get(metric, "n/a")


def interpret_diagnostic(
    metric: str, value: float, threshold: float, passed: bool
) -> str:
    """
    Provide interpretation of a diagnostic test result.
    
    Args:
        metric: Name of the diagnostic metric
        value: Computed value of the metric
        threshold: Threshold value for the test
        passed: Whether the test was passed
        
    Returns:
        Human-readable interpretation string
    """
    """
    Provide interpretation for diagnostic test results.

    Args:
        metric: Name of the diagnostic metric
        value: Test statistic value
        threshold: Significance threshold
        passed: Whether the test passed

    Returns:
        Interpretation string explaining the result
    """
    if passed:
        return "OK - No significant issues detected"

    explanations = {
        "normality": (
            "Residuals are not normally distributed. This could mean outliers, skewed error structure, "
            "or heavier tails than expected. It may affect confidence in fitted parameters."
        ),
        "shapiro": (
            "Shapiro-Wilk test indicates residuals are not normally distributed. This suggests outliers, "
            "skewness, or heavy tails that may affect parameter confidence intervals."
        ),
        "ljung": (
            "Residuals show repeating patterns or cycles, "
            "indicating poor model fit over time or concentration range."
        ),
        "reset": (
            "Model structure may be too simple. There may be a missing non-linear term or interaction "
            "not captured by the current model equation."
        ),
        "pearson": (
            "Residuals increase or decrease in a linear fashion across the domain. Suggests the model "
            "is systematically over- or under-predicting."
        ),
        "spearman": (
            "Residuals follow a consistent monotonic trend (e.g., always increasing or decreasing). "
            "Implies model misses a non-linear or saturating effect."
        ),
        "rolling_r2": (
            "Local trends or structure detected. Residuals show 'blocks' or gradual shifts, "
            "possibly due to unmodeled system behavior or missing covariates."
        ),
        "spectral_ratio": (
            "Residuals contain dominant low-frequency components, possibly indicating periodic behavior "
            "or systematic deviations."
        ),
        "run_ratio": (
            "Number of sign changes in residuals deviates from expected. Indicates clustering or directional drift."
        ),
        "zero_crossings": (
            "Residuals show fewer random fluctuations than expected. White-noise similarity is low, "
            "suggesting model misfit or trend."
        ),
        "cooks_distance": (
            "One or more data points may exert excessive influence on the model fit. Indicates potential outliers."
        ),
        "bg_p": (
            "Higher-order autocorrelation detected. Residuals are not independent across lags, "
            "suggesting temporal or concentration structure not captured by the model."
        ),
    }

    return explanations.get(
        metric, "Check the residuals for patterns not explained by the model."
    )


def compare_models_by_metric(
    output_rows: List[Dict[str, Any]],
    metric: str = "AIC",
    thresholds: Optional[DiagnosticThresholds] = None,
    log_table: bool = True,
) -> Optional[List[Dict[str, Any]]]:
    """
    Compare and rank models by a specified information criterion.
    
    Sorts models by the selected metric and logs a detailed comparison table
    showing all fit statistics and diagnostic results.
    
    Args:
        output_rows: List of dictionaries containing model results
        metric: Metric to use for ranking (default: "AIC")
        thresholds: Thresholds shown in the diagnostics table; None uses defaults
        log_table: If False, only sort (``general.compare_models: false``)
        
    Returns:
        Sorted list of model results (best model first)
    """
    t = thresholds or DiagnosticThresholds()
    if not output_rows:
        logging.warning("No models to compare")
        return

    # Filter rows that have the requested metric
    valid_rows = [
        row for row in output_rows if metric in row and row[metric] is not None
    ]

    if not valid_rows:
        logging.warning(f"No models contain valid '{metric}' values")
        return

    sorted_models = sorted(valid_rows, key=lambda r: r[metric])
    if not log_table:
        return sorted_models
    logging.info(f"\nModel ranking by {metric} (lower is better):")

    for rank, row in enumerate(sorted_models, 1):
        model = row["model"]
        aic = row.get("AIC", "N/A")
        bic = row.get("BIC", "N/A")
        r2 = row.get("r_squared", "N/A")
        rmse = row.get("RMSE", "N/A")
        wrmse = row.get("weighted_RMSE", "N/A")

        # Format metric value
        metric_val = row[metric]
        if isinstance(metric_val, (int, float)):
            metric_str = f"{metric_val:.3f}"
        else:
            metric_str = str(metric_val)

        logging.info(f"{rank}. {model}: {metric} = {metric_str}")
        logging.info(
            f"    R² = {r2:.4f}, RMSE = {rmse:.4f}"
            if isinstance(r2, (int, float)) and isinstance(rmse, (int, float))
            else ""
        )

        # Report any diagnostic flags
        flags = []
        if row.get("ljung_failed"):
            flags.append("Autocorr")
        if row.get("reset_failed"):
            flags.append("Reset")
        if row.get("composite_flagged"):
            flags.append("Pattern")

        if flags:
            logging.info(f"    Diagnostic flags: {', '.join(flags)}")

        logging.info("-" * 50)
        # Extract diagnostic values from row data
        cooks = row.get("cooks_max")
        zero_crossings = row.get("zero_crossings")
        crossing_sim = row.get("crossing_similarity")
        bg_white = row.get("bg_p")
        bg_or_white = row.get("bg_test")
        ljung = row.get("ljung_p")
        reset_p = row.get("reset_p")
        comp_stats = row.get("composite_stats", {})
        # Extract values from composite_stats if available
        spectral = comp_stats.get("spectral_ratio") if comp_stats else None
        run_ratio = comp_stats.get("run_ratio") if comp_stats else None

        # Build section headers and metric keys
        section_headers = {
            "=== Criteria ===": [
                "R²", 
                "RMSE", 
                "Weighted RMSE", 
                "AIC", 
                "BIC"],
            "=== Core Tests ===": [
                "Shapiro-Wilk p",
                "Ljung-Box p",
                "RESET p", 
                "Pearson corr",
                "Spearman corr",
                "Rolling R²",
            ],
            "=== Optional Tests ===": [
                "Run ratio",
                "Zero-crossings", 
                "Cook's Distance",
                "Breusch-Godfrey",
            ],
        }

        table_data = [
            ["Metric", "Value", "Acceptable Range", "Possible Range", "Interpretation"]
        ]

        for section, metrics in section_headers.items():
            full_span = f"=== {section} ===".center(95)
            table_data.append([full_span, "", "", "", ""])

            for metric_name in metrics:
                if metric_name == "R²":
                    table_data.append(
                        [
                            metric_name,
                            f"{r2:.4f}",
                            "> 0.98",
                            "0 to 1",
                            interpret_diagnostic("r2", r2, 0.98, r2 > 0.98),
                        ]
                    )
                elif metric_name == "RMSE":
                    table_data.append(
                        [
                            metric_name,
                            f"{rmse:.4f}",
                            "Low",
                            "0 to ∞",
                            "Lower indicates better fit",
                        ]
                    )
                elif metric_name == "Weighted RMSE" and wrmse is not None:
                    table_data.append(
                        [
                            metric_name,
                            f"{wrmse:.4f}",
                            "Low",
                            "0 to ∞",
                            "Used for comparison across datasets",
                        ]
                    )
                elif metric_name == "AIC":
                    table_data.append(
                        [
                            metric_name,
                            f"{aic:.2f}",
                            "Low",
                            "−∞ to ∞",
                            "Used to compare model fit (penalized)",
                        ]
                    )
                elif metric_name == "BIC":
                    table_data.append(
                        [
                            metric_name,
                            f"{bic:.2f}",
                            "Low",
                            "−∞ to ∞",
                            "Stricter than AIC for model comparison",
                        ]
                    )
                elif metric_name == "Shapiro-Wilk p":
                    shapiro_p = row.get("shapiro_p")
                    normality_pass = row.get("normality_pass", True)
                    if shapiro_p is not None:
                        table_data.append(
                            [
                                "Shapiro-Wilk p",
                                f"{shapiro_p:.3f}",
                                f"> {t.normality}",
                                "0 to 1",
                                interpret_diagnostic(
                                    "shapiro", shapiro_p, t.normality, shapiro_p > t.normality
                                ),
                            ]
                        )
                    else:
                        table_data.append(
                            [
                                metric_name,
                                "Passed" if normality_pass else "Failed",
                                "Passed",
                                "Passed / Failed",
                                interpret_diagnostic(
                                    "normality", None, None, normality_pass
                                ),
                            ]
                        )
                elif metric_name == "Ljung-Box p" and ljung is not None:
                    table_data.append(
                        [
                            metric_name,
                            f"{ljung:.3f}",
                            f"> {t.ljung_box}",
                            "0 to 1",
                            interpret_diagnostic("ljung", ljung, t.ljung_box, ljung > t.ljung_box),
                        ]
                    )
                elif metric_name == "RESET p" and reset_p is not None:
                    table_data.append(
                        [
                            metric_name,
                            f"{reset_p:.4f}",
                            f"> {t.reset}",
                            "0 to 1",
                            interpret_diagnostic(
                                "reset", reset_p, t.reset, reset_p > t.reset
                            ),
                        ]
                    )
                elif metric_name == "Pearson corr" and "pearson_corr" in comp_stats:
                    p = comp_stats["pearson_corr"]
                    table_data.append(
                        [
                            metric_name,
                            f"{p:.2f}",
                            f"< {t.pearson}",
                            "-1 to 1",
                            interpret_diagnostic("pearson", p, t.pearson, abs(p) < t.pearson),
                        ]
                    )
                elif metric_name == "Spearman corr" and "spearman_corr" in comp_stats:
                    s = comp_stats["spearman_corr"]
                    table_data.append(
                        [
                            metric_name,
                            f"{s:.2f}",
                            f"< {t.spearman}",
                            "-1 to 1",
                            interpret_diagnostic("spearman", s, t.spearman, abs(s) < t.spearman),
                        ]
                    )
                elif metric_name == "Rolling R²" and "avg_rolling_r2" in comp_stats:
                    r = comp_stats["avg_rolling_r2"]
                    table_data.append(
                        [
                            metric_name,
                            f"{r:.2f}",
                            f"< {t.rolling_r2}",
                            "0 to 1",
                            interpret_diagnostic("rolling_r2", r, t.rolling_r2, r < t.rolling_r2),
                        ]
                    )
                # This section was commented out - uncomment it:
                elif metric_name == "Run ratio" and "run_ratio" in comp_stats:  # CHANGED FROM run_ratio variable
                    run_ratio_val = comp_stats["run_ratio"]  # Get from comp_stats
                    passed = t.run_ratio_lower < run_ratio_val < t.run_ratio_upper
                    table_data.append(
                        [
                            metric_name,
                            f"{run_ratio_val:.2f}",
                            f"{t.run_ratio_lower} - {t.run_ratio_upper}",
                            "0 to ~2.0",
                            interpret_diagnostic("run_ratio", run_ratio_val, None, passed),
                        ]
                    )
                elif metric_name == "Zero-crossings" and crossing_sim is not None:
                    passed = crossing_sim > t.zero_crossing_similarity
                    table_data.append(
                        [
                            metric_name,
                            f"{crossing_sim:.1f}%",
                            f"> {t.zero_crossing_similarity:g}%",
                            "0 to 100%",
                            interpret_diagnostic(
                                "zero_crossings", crossing_sim, t.zero_crossing_similarity, passed
                            ),
                        ]
                    )
                elif metric_name == "Cook's Distance":
                    # This should always execute when Cook's Distance is in the Optional Tests section
                    cooks = row.get("cooks_max")
                    cooks_extreme = row.get("cooks_extreme") 
                    logging.info(f"Processing Cook's Distance: cooks_max={cooks}, cooks_extreme={cooks_extreme}")
                    
                    if cooks is not None:
                        passed = cooks < t.cooks_distance
                        display_value = f"{cooks:.3f}"
                        if cooks_extreme is not None:
                            display_value += f" ({cooks_extreme} extreme)"
                        
                        table_data.append(
                            [
                                metric_name,
                                display_value,
                                f"< {t.cooks_distance}",
                                "0 to ∞",
                                interpret_diagnostic("cooks_distance", cooks, t.cooks_distance, passed),
                            ]
                        )
                    else:
                        table_data.append(
                            [
                                metric_name,
                                "N/A",
                                f"< {t.cooks_distance}",
                                "0 to ∞",
                                "Cook's Distance not calculated (insufficient data points or error)",
                            ]
                        )

                elif metric_name == "Breusch-Godfrey" and bg_white is not None:
                    bg_test_name = row.get("bg_test", "Breusch-Godfrey")
                    passed = bg_white > t.alpha
                    table_data.append(
                        [
                            f"{bg_test_name} p",
                            f"{bg_white:.3f}",
                            f"> {t.alpha}",
                            "0 to 1",
                            interpret_diagnostic("bg_p", bg_white, t.alpha, passed),
                        ]
                    )

        logging.info(
            f"\n{rank}. Model: {model}\n"
            + tabulate(table_data, headers="firstrow", tablefmt="fancy_grid")
        )

    return sorted_models


def advanced_residual_diagnostics(
    H0: ArrayLike,
    residuals: ArrayLike,
    model_name: str,
    enable_tests: bool = True,
    enable_custom_corr: bool = True,
    rng: Optional[np.random.Generator] = None,
    thresholds: Optional[DiagnosticThresholds] = None,
    lags: int = 10,
) -> Dict[str, Any]:
    """
    Perform comprehensive residual diagnostics.

    Runs statistical tests including normality tests, autocorrelation analysis,
    and custom pattern detection to assess model fit quality.

    Args:
        H0: Host concentration data
        residuals: Model residuals
        model_name: Name of the model
        enable_tests: Whether to run statistical tests (default: True)
        enable_custom_corr: Whether to run custom correlation tests (default: True)
        rng: numpy Generator for simulation-based tests; None is unseeded
        thresholds: Pass/fail thresholds; None uses the defaults
        lags: Maximum number of lags for autocorrelation tests

    Returns:
        Dictionary containing all diagnostic results including test statistics and flags
    """
    if not enable_tests:
        logging.info(f"Skipping residual diagnostics for {model_name} due to CLI flag.")
        return {
            "skewness": None,
            "kurtosis": None,
            "normality_pass": None,
            "ljung_stat": None,
            "ljung_p": None,
            "ljung_failed": None,
            "bg_test": None,
            "bg_stat": None,
            "bg_p": None,
            "bg_failed": None,
            "reset_stat": None,
            "reset_p": None,
            "reset_failed": None,
            "cooks_max": None,
            "cooks_extreme": None,
            "zero_crossing_similarity": None,
        }

    # Run autocorrelation tests
    t = thresholds or DiagnosticThresholds()
    autocorr = autocorrelation_tests(
        H0, residuals, model_name, lags=lags, rng=rng, thresholds=t
    )

    # Shapiro-Wilk normality test
    try:
        if len(residuals) >= 3 and len(residuals) <= 5000:
            shapiro_stat, shapiro_p = stats.shapiro(residuals)
            normality_pass = shapiro_p > t.normality
        else:
            residuals_std = (residuals - np.mean(residuals)) / np.std(residuals)
            normality_pass = np.all(np.abs(residuals_std) < 3)
            shapiro_stat, shapiro_p = None, None
    except Exception:
        residuals_std = (residuals - np.mean(residuals)) / np.std(residuals)
        normality_pass = np.all(np.abs(residuals_std) < 3)
        shapiro_stat, shapiro_p = None, None

    skewness = pd.Series(residuals).skew()
    kurt = pd.Series(residuals).kurtosis()

    # Run custom pattern tests if enabled
    custom_results = {}
    if enable_custom_corr:
        custom_results = custom_residual_pattern_test(residuals, thresholds=t)

    # Combine all results
    results = {
        "skewness": skewness,
        "kurtosis": kurt,
        "normality_pass": normality_pass,
        "shapiro_stat": shapiro_stat,
        "shapiro_p": shapiro_p,
        **autocorr,
        **custom_results,
    }

    return results


def process_csv_files_in_folder(config, skip_tests=False, plot_normalized=False):
    """
    Process all CSV files in the input folder and fit binding models.
    
    This function reads NMR titration data from CSV files, fits multiple binding
    models, performs statistical diagnostics, and generates output files and plots.
    
    Args:
        config: Configuration dictionary containing analysis parameters
        skip_tests: If True, skip residual diagnostic tests
        plot_normalized: If True, include normalized residual plots
        
    Returns:
        None (outputs are written to files)
    """
    input_folder = config["general"]["input_dir"]
    output_folder = config["general"]["results_dir"]
    general = config["general"]
    lags = general.get("lags", 10)
    use_smart_guess = general.get("use_smart_guess", True)
    log_model_comparison = general.get("compare_models", True)
    thresholds = DiagnosticThresholds.from_config(config.get("diagnostics"))
    model_overrides = config.get("models") or {}

    # Diagnostics run unless disabled by --skip_tests or general.advanced_residuals
    skip_tests = config.get("cli_flags", {}).get("skip_tests", False) or not general.get(
        "advanced_residuals", True
    )
    skip_normres = config.get("cli_flags", {}).get("no_normalized", False)

    adaptive_maxfev = config["general"].get("adaptive_maxfev", False)
    base_maxfev = config["general"].get("base_maxfev", 100000)
    complex_multiplier = config["general"].get("complex_maxfev_multiplier", 5)
    seed = config["general"].get("seed")
    
    # Collect all warnings during processing
    all_warnings = []

    global_delta_range = collect_global_max_deltadelta(input_folder)
    if global_delta_range is None:
        warning_msg = "Global Δδ range could not be determined. Normalized residuals may be inaccurate."
        logging.warning(warning_msg)
        all_warnings.append(warning_msg)

    # Sorted so the processing (and log) order is the same on every system
    for filename in sorted(os.listdir(input_folder)):
        if not filename.endswith(".csv"):
            continue

        full_path = os.path.join(input_folder, filename)
        logging.info(f"Processing: {full_path}")

        try:
            df = pd.read_csv(full_path)
        except Exception as e:
            logging.error(f"Failed to read {filename}: {e}")
            continue

        if not validate_data(df):
            logging.error(f"Skipping {filename} due to validation error.")
            continue

        H0, G0, d_delta_exp = np.genfromtxt(
            full_path, delimiter=",", names=True, unpack=True
        )
        H0 = np.array(H0, dtype=float)
        G0 = np.array(G0, dtype=float)
        delta = np.array(d_delta_exp, dtype=float)
        d_delta_exp = np.abs(delta - delta[0])
        d_delta_exp[0] = 0

        models = apply_model_overrides(
            model_definitions(H0, G0, d_delta_exp), model_overrides
        )
        results = {}
        output_rows = []

        for model_name, model in models.items():
            # Independent, reproducible random stream per (file, model)
            rng = make_rng(seed, filename, model_name)
            try:
                # Warning for multi-equilibrium model with insufficient data
                if model_name == "H₂G + HG + H₂" and len(H0) < 25:
                    warning_msg = (
                        f"[{filename}] [{model_name}] Limited data for complex model: {len(H0)} points "
                        f"(recommended: >=25). Fit may be unreliable with {len(model['initial_guess'])} parameters."
                    )
                    logging.warning(warning_msg)
                    all_warnings.append(warning_msg)
                
                # Determine maxfev based on model complexity
                if adaptive_maxfev:
                    num_params = len(model["initial_guess"])
                    if num_params >= 5:  # Complex models
                        model_maxfev = base_maxfev * complex_multiplier
                    elif num_params >= 4:  # Medium complexity
                        model_maxfev = base_maxfev * 2
                    else:  # Simple models
                        model_maxfev = base_maxfev
                
                    logging.info(
                        f"[{model_name}] Using maxfev={model_maxfev} "
                        f"({num_params} parameters)"
                    )
                else:
                    model_maxfev = config["general"]["maxfev"]
            
                logging.info(f"\nEvaluating model: {model_name}")
                if use_smart_guess:
                    improved_guess = smart_initial_guess(
                        model["lambda"],
                        model["initial_guess"],
                        model["bounds"],
                        H0,
                        d_delta_exp,
                    )
                else:
                    improved_guess = np.array(model["initial_guess"], dtype=float)
                bounds = model["bounds"]
                func = model["lambda"]

                # Use enhanced curve fitting with weighting and scaling
                try:
                    params, cov = fit_with_retry(
                        model_name,
                        func,
                        H0,
                        d_delta_exp,
                        improved_guess,
                        bounds,
                        maxfev=model_maxfev,
                        max_retries=3,
                        rng=rng,
                    )
                    fit_vals = func(H0, *params)
                    residuals = fit_vals - d_delta_exp
                    std_err = np.sqrt(np.diag(cov))
                    n_iter = model_maxfev
                    logging.info(f"Enhanced fitting completed successfully.")
                    logging.info(f"Function evaluations: {n_iter}")
                    
                    # Warning for poorly determined parameters (>500% error)
                    for i, (param, err) in enumerate(zip(params, std_err)):
                        if abs(param) > 1e-10:
                            relative_error = err / abs(param)
                            if relative_error > 5.0:
                                param_name = model["parameter_names"][i] if i < len(model["parameter_names"]) else f"param_{i}"
                                warning_msg = (
                                    f"[{filename}] [{model_name}] Parameter '{param_name}' poorly determined: "
                                    f"{param:.3e} +/- {err:.3e} ({relative_error*100:.1f}% error). "
                                    f"Consider this fit unreliable."
                                )
                                logging.warning(warning_msg)
                                all_warnings.append(warning_msg)
                    
                except Exception as e:
                    logging.warning(f"Enhanced fitting failed, using least_squares: {e}")
                    
                    def residuals_func(params):
                        return func(H0, *params) - d_delta_exp

                    result = least_squares(
                        residuals_func, x0=improved_guess, bounds=bounds, max_nfev=model_maxfev
                    )
                    params = result.x
                    fit_vals = func(H0, *params)
                    residuals = fit_vals - d_delta_exp
                    n_iter = result.nfev * len(H0)

                    logging.info(f"Fallback fitting completed in {n_iter} function evaluations.")

                    _, s, VT = svd(result.jac, full_matrices=False)
                    threshold = np.finfo(float).eps * max(result.jac.shape) * s[0]
                    s = s[s > threshold]
                    VT = VT[: s.size]
                    cov = np.dot(VT.T / s**2, VT)
                    std_err = np.sqrt(np.diag(cov))

                delta_max = (
                    np.max(np.abs(d_delta_exp))
                    if np.max(np.abs(d_delta_exp)) > 0
                    else 1
                )
                normalized_residuals = residuals / global_delta_range
                weighted_rmse = np.sqrt(np.mean(normalized_residuals**2))

                rss = np.sum(residuals**2)
                r2 = 1 - rss / np.sum((d_delta_exp - np.mean(d_delta_exp)) ** 2)
                n = len(d_delta_exp)
                p = len(params)
                ll = -n / 2 * np.log(rss / n)
                aic = 2 * p - 2 * ll
                bic = p * np.log(n) - 2 * ll
                rmse = np.sqrt(rss / n)

                results[model_name] = (fit_vals, residuals)

                diagnostics = advanced_residual_diagnostics(
                    H0,
                    residuals,
                    model_name,
                    enable_tests=not skip_tests,
                    enable_custom_corr=thresholds.pattern_test,
                    rng=rng,
                    thresholds=thresholds,
                    lags=lags,
                )

                # Create parameter dictionary with names
                param_names = model.get(
                    "parameter_names", [f"param_{i+1}" for i in range(len(params))]
                )
                named_parameters = {
                    name: value for name, value in zip(param_names, params)
                }
                named_errors = {
                    f"{name}_error": error for name, error in zip(param_names, std_err)
                }

                output_rows.append(
                    {
                        "file": filename,
                        "model": model_name,
                        "parameters": params.tolist(),
                        "parameter_names": param_names,
                        "named_parameters": named_parameters,
                        "standard_errors": std_err.tolist(),
                        "named_errors": named_errors,
                        "r_squared": r2,
                        "AIC": aic,
                        "BIC": bic,
                        "RMSE": rmse,
                        "weighted_RMSE": weighted_rmse,
                        "confidence_intervals": [
                            (v - 1.96 * s, v + 1.96 * s)
                            for v, s in zip(params, std_err)
                        ],
                        "fitted_values": fit_vals.tolist(),
                        "residuals": residuals.tolist(),
                        "normalized_residuals": (
                            normalized_residuals.tolist() if not skip_normres else []
                        ),
                        "H_over_G": (H0 / G0).tolist(),
                        "nfev": n_iter,
                        **diagnostics,  # This should include cooks_max and cooks_extreme
                    }
                )
                
                logging.info(f"Model {model_name} fit completed")
                param_names = model.get(
                    "parameter_names", [f"param_{i+1}" for i in range(len(params))]
                )
                for name, value, error in zip(param_names, params, std_err):
                    logging.info(f"  {name}: {value:.6f} ± {error:.6f}")

            except Exception as e:
                logging.error(f"Exception in model {model_name}: {e}")
                logging.error(traceback.format_exc())
                continue

        sorted_models = compare_models_by_metric(
            output_rows,
            metric="AIC",
            thresholds=thresholds,
            log_table=log_model_comparison,
        )

        output_file = os.path.join(
            output_folder, filename.replace(".csv", "_results.csv")
        )
        save_combined_csv(sorted_models, output_file)

        plot_path = os.path.join(output_folder, filename.replace(".csv", "_plot.png"))
        plot_results(
            H0,
            G0,
            d_delta_exp,
            results,
            plot_path,
            file_title=filename,
            show_normalized=not skip_normres,
        )
    
    # Print warning summary at the end
    if all_warnings:
        logging.info("\n" + "="*80)
        logging.info("WARNING SUMMARY")
        logging.info("="*80)
        logging.info(f"Total warnings during analysis: {len(all_warnings)}")
        logging.info("")
        for idx, warning in enumerate(all_warnings, 1):
            logging.info(f"{idx}. {warning}")
        logging.info("="*80 + "\n")
    else:
        logging.info("\nAnalysis completed with no warnings.\n")


def plot_results(
    H0, G0, d_delta_exp, model_results, filename, file_title=None, show_normalized=True
):
    """
    Generate plots for all fitted binding models.
    
    Creates a multi-panel figure showing fitted curves, residuals, and optionally
    normalized residuals for each binding model.
    
    Args:
        H0: Total host concentration array
        G0: Total guest concentration array
        d_delta_exp: Experimental chemical shift changes
        model_results: Dictionary mapping model names to (fitted_values, residuals) tuples
        filename: Path where the plot will be saved
        file_title: Optional title for the figure (default: None)
        show_normalized: If True, include normalized residual plots (default: True)
        
    Returns:
        None (plot is saved to file)
    """
    fig, axes = plt.subplots(
        nrows=5, ncols=3 if show_normalized else 2, figsize=(18, 14)
    )
    model_names = list(model_results.keys())

    if file_title:
        fig.suptitle(
            f"File: {file_title}", fontsize=18, fontweight="bold", color="black", y=1.02
        )

    for i, model in enumerate(model_names):
        fitted, residuals = model_results[model]
        x = H0 / G0

        delta_max = np.max(np.abs(d_delta_exp))
        norm_residuals = residuals / delta_max if delta_max > 0 else residuals

        # Fit
        axes[i, 0].scatter(x, d_delta_exp, label="Experimental")
        axes[i, 0].plot(x, fitted, color="red", label=f"{model} Fit")
        axes[i, 0].set_title(f"{model} Fit")
        axes[i, 0].set_xlabel("[H]/[G]")
        axes[i, 0].set_ylabel("Δδ [Hz]")
        axes[i, 0].legend()

        # Residuals
        axes[i, 1].scatter(x, residuals, color="red")
        axes[i, 1].axhline(0, linestyle="--")
        axes[i, 1].set_title(f"{model} Residuals")
        axes[i, 1].set_xlabel("[H]/[G]")
        axes[i, 1].set_ylabel("Residual [Hz]")

        # Normalized Residuals (if enabled)
        if show_normalized:
            axes[i, 2].scatter(x, norm_residuals, color="purple")
            axes[i, 2].axhline(0, linestyle="--")
            axes[i, 2].set_title(f"{model} Normalized Residuals")
            axes[i, 2].set_xlabel("[H]/[G]")
            axes[i, 2].set_ylabel("Residual / Max")

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    plt.subplots_adjust(top=0.9)
    plt.savefig(filename)
    plt.close()


def fit_with_retry(model_name: str, model_func, H0: np.ndarray, d_delta_exp: np.ndarray,
                   initial_guess: list, bounds: tuple, maxfev: int = 100000,
                   max_retries: int = 3,
                   rng: Optional[np.random.Generator] = None) -> tuple:
    """
    Attempt curve fitting with retry logic using perturbed initial guesses.
    
    This function tries to fit the model multiple times with progressively
    perturbed initial guesses if convergence fails, improving robustness.
    
    Args:
        model_name: Name of the binding model being fitted
        model_func: Model function to fit
        H0: Total host concentration array
        d_delta_exp: Experimental chemical shift changes to fit
        initial_guess: Initial parameter guess
        bounds: Parameter bounds as (lower, upper) tuple
        maxfev: Maximum function evaluations (default: 100000)
        max_retries: Maximum number of retry attempts (default: 3)
        rng: numpy Generator for the retry perturbations; None is unseeded
        
    Returns:
        Tuple of (parameters, covariance_matrix) from successful fit
        
    Raises:
        Exception: If all retry attempts fail
    """
    if rng is None:
        rng = np.random.default_rng()

    last_exception = None
    
    for attempt in range(max_retries):
        try:
            if attempt == 0:
                # First attempt: use provided guess
                current_guess = initial_guess
                logging.info(f"[{model_name}] Attempt {attempt + 1}/{max_retries}")
            else:
                # Subsequent attempts: perturb the guess
                perturbation = 0.2 * (attempt + 1)  # Increase perturbation each time
                current_guess = [
                    p * (1 + rng.uniform(-perturbation, perturbation))
                    for p in initial_guess
                ]
                
                # Ensure bounds are respected
                lower, upper = bounds
                for i in range(len(current_guess)):
                    current_guess[i] = np.clip(current_guess[i], lower[i], upper[i])
                
                logging.warning(
                    f"[{model_name}] Retry {attempt + 1}/{max_retries} "
                    f"with perturbed guess (±{perturbation*100:.0f}%)"
                )
            
            params, covariance = enhanced_curve_fit(
                model_name, model_func, H0, d_delta_exp,
                current_guess, bounds, maxfev
            )
            
            # Success!
            if attempt > 0:
                logging.info(f"[{model_name}] Fit succeeded on attempt {attempt + 1}")
            
            return params, covariance
            
        except Exception as e:
            last_exception = e
            logging.warning(f"[{model_name}] Attempt {attempt + 1} failed: {e}")
            
            if attempt == max_retries - 1:
                # Last attempt failed
                logging.error(
                    f"[{model_name}] All {max_retries} fitting attempts failed. "
                    "Skipping this model."
                )
                raise last_exception
    
    raise last_exception
