"""
Binding isotherm models for NMR titration data analysis.

This module contains mathematical models for various host-guest binding scenarios
including 1:1, 1:2, 2:1 binding, dimerization, and multi-equilibrium systems.

Author: Filip Hládek
License: MIT
"""

import logging
from typing import Any, Callable, Dict, Optional, Tuple, Union

import numpy as np

# Type aliases for clarity
ArrayLike = Union[np.ndarray, list, float]


def select_physical_root(roots, lower, upper, epsilon=1e-10):
    """
    Select a physically valid root from real roots.

    Args:
        roots: array-like of candidate roots (complex allowed)
        lower: lower bound (e.g. 0)
        upper: upper bound (e.g. total concentration G0 or H0)
        epsilon: tolerance for positivity

    Returns:
        Selected root (float)
    """
    real_roots = np.real(roots[np.isreal(roots)])
    # Keep roots within the physical interval
    candidates = real_roots[
        (real_roots > lower + epsilon) & (real_roots <= upper + epsilon)
    ]
    if candidates.size > 0:
        # If multiple, pick the smallest (to stay physical/stable)
        return np.min(candidates)
    # Fallback: pick the smallest positive root if nothing in interval
    positives = real_roots[real_roots > lower + epsilon]
    if positives.size > 0:
        return np.min(positives)
    return epsilon


def binding_isotherm_1_1(
    H0: ArrayLike, G0: ArrayLike, Ka: float, d_inf: float
) -> np.ndarray:
    """
    Calculate chemical shift changes for 1:1 host-guest binding.

    This model describes simple 1:1 binding between host (H) and guest (G):
    H + G ⇌ HG

    Args:
        H0: Total host concentration(s)
        G0: Total guest concentration(s)
        Ka: Association constant (M⁻¹)
        d_inf: Chemical shift of bound host

    Returns:
        Calculated chemical shift changes (Δδ)
    """
    H0, G0 = np.asarray(H0), np.asarray(G0)
    
    # Protect against division by zero and ensure Ka > 0
    Ka_safe = max(Ka, 1e-6)  # Minimum Ka = 1e-6 M^-1
    
    # Quadratic formula solution for HG concentration
    term = G0 + H0 + (1 / Ka_safe)
    sqrt_term = np.sqrt(term * term - 4 * G0 * H0)
    HG = 0.5 * (term - sqrt_term)

    # Chemical shift calculation (guest-observed)
    d_delta_comp = d_inf * (HG / G0)
    return d_delta_comp


def binding_isotherm_1_2(
    H0: ArrayLike, G0: ArrayLike, Ka: float, Kd: float, d_inf_1: float, d_inf_2: float
) -> np.ndarray:
    """
    Calculate chemical shift changes for 1:2 host-guest binding.

    This model describes sequential binding of two guests to one host:
    H + G ⇌ HG    (Ka)
    HG + G ⇌ HG₂  (Kd)

    Args:
        H0: Total host concentration(s)
        G0: Total guest concentration(s)
        Ka: First binding constant (M⁻¹)
        Kd: Second binding constant (M⁻¹)
        d_inf_1: Chemical shift contribution from HG
        d_inf_2: Chemical shift contribution from HG₂

    Returns:
        Calculated chemical shift changes (Δδ)
    """
    H0, G0 = np.asarray(H0), np.asarray(G0)
    
    # Add protection against invalid Ka/Kd values
    Ka = max(Ka, 1e-6)
    Kd = max(Kd, 1e-6)
    
    d_delta_comp = np.zeros_like(H0, dtype=float)
    epsilon = 1e-10

    for i in range(len(H0)):
        H0_i, G0_i = H0[i], G0[i]

        # Cubic equation coefficients for G_free
        a = Ka * Kd
        b = Ka * (2 * Kd * H0_i - Kd * G0_i + 1)
        c = Ka * (H0_i - G0_i) + 1
        d = -G0_i

        roots = np.roots([a, b, c, d])
        G_free = select_physical_root(roots, 0.0, G0_i, epsilon)

        # Calculate complex concentrations
        denominator = 1 + Ka * G_free + Ka * Kd * G_free**2
        HG = (Ka * H0_i * G_free) / denominator
        HG2 = (Ka * Kd * H0_i * G_free**2) / denominator

        d_delta_comp[i] = (d_inf_1 * HG + d_inf_2 * 2 * HG2) / G0_i

    return d_delta_comp


def binding_isotherm_2_1(
    H0: ArrayLike, G0: ArrayLike, Ka: float, Kd: float, d_inf_1: float, d_inf_2: float
) -> np.ndarray:
    """
    Calculate chemical shift changes for 2:1 host-guest binding.

    This model describes sequential binding of two hosts to one guest:
    H + G ⇌ HG     (Ka)
    H + HG ⇌ H₂G   (Kd)

    Args:
        H0: Total host concentration(s)
        G0: Total guest concentration(s)
        Ka: First binding constant (M⁻¹)
        Kd: Second binding constant (M⁻¹)
        d_inf_1: Chemical shift contribution from HG
        d_inf_2: Chemical shift contribution from H₂G

    Returns:
        Calculated chemical shift changes (Δδ)
    """
    H0, G0 = np.asarray(H0), np.asarray(G0)
    
    # Add protection against invalid Ka/Kd values
    Ka = max(Ka, 1e-6)
    Kd = max(Kd, 1e-6)
    
    d_delta_comp = np.zeros_like(H0, dtype=float)
    epsilon = 1e-10

    for i in range(len(H0)):
        H0_i, G0_i = H0[i], G0[i]

        # Cubic equation coefficients for H_free
        a = Ka * Kd
        b = Ka * (2 * Kd * G0_i - Kd * H0_i + 1)
        c = Ka * (G0_i - H0_i) + 1
        d = -H0_i

        roots = np.roots([a, b, c, d])
        H_free = select_physical_root(roots, 0.0, H0_i, epsilon)

        # Calculate complex concentrations
        denominator = 1 + Ka * H_free + Ka * Kd * H_free**2
        HG = (Ka * H_free * G0_i) / denominator
        H2G = (Ka * Kd * H_free**2 * G0_i) / denominator

        d_delta_comp[i] = (d_inf_1 * HG + d_inf_2 * H2G) / G0_i

    return d_delta_comp


def binding_dimer(
    H0: ArrayLike, G0: ArrayLike, Ka: float, Kd: float, d_inf_1: float
) -> np.ndarray:
    """
    Calculate chemical shift changes for host-guest binding with host dimerization.

    This model describes binding with simultaneous host dimerization:
    H + G ⇌ HG     (Ka)
    2H ⇌ H₂       (Kd)

    Args:
        H0: Total host concentration(s)
        G0: Total guest concentration(s)
        Ka: Host-guest binding constant (M⁻¹)
        Kd: Host dimerization constant (M⁻¹)
        d_inf_1: Chemical shift change for guest in HG complex (guest-observed)
        d_inf_2: Chemical shift change for free guest (usually 0, for reference)

    Returns:
        Calculated chemical shift changes (Δδ) for guest-observed NMR
    """
    H0, G0 = np.asarray(H0), np.asarray(G0)
    
    # Add protection against invalid Ka/Kd values
    Ka = max(Ka, 1e-6)
    Kd = max(Kd, 1e-6)
    
    d_delta_comp = np.zeros_like(H0, dtype=float)
    epsilon = 1e-10

    for i in range(len(H0)):
        H0_i, G0_i = H0[i], G0[i]

        # Cubic equation coefficients for H_free
        # 2*Ka*Kd*[H]^3 + (Ka + 2*Kd)*[H]^2 + (Ka*(G0-H0) + 1)*[H] - H0 = 0
        a = 2.0 * Ka * Kd
        b = Ka + 2.0 * Kd
        c = Ka * (G0_i - H0_i) + 1.0
        d = -H0_i

        roots = np.roots([a, b, c, d])
        H_free = select_physical_root(roots, 0.0, H0_i, epsilon)
        G_free = G0_i / (1 + Ka * H_free)

        HG = Ka * H_free * G_free

        d_delta_comp[i] = (d_inf_1 * HG) / G0_i

    return d_delta_comp


def multi_model(
    H0: ArrayLike,
    G0: ArrayLike,
    KHG: float,
    Kd: float,
    KH2G: float,
    dHG: float,
    dH2G: float,
    max_iter: int = 100000,
    tol: float = 1e-6,
) -> np.ndarray:
    """
    Calculate chemical shift changes for multi-equilibrium system.

    This model describes a complex system with multiple equilibria:
    H + G ⇌ HG      (KHG)
    2H ⇌ H₂        (Kd)
    H + HG ⇌ H₂G    (KH2G)

    Args:
        H0: Total host concentration(s)
        G0: Total guest concentration(s)
        KHG: Host-guest binding constant (M⁻¹)
        Kd: Host dimerization constant (M⁻¹)
        KH2G: Host-HG binding constant for H₂G formation (M⁻¹)
        dG: Chemical shift of free guest (reference, usually 0)
        dHG: Chemical shift of guest in HG complex
        dH2G: Chemical shift of guest in H₂G complex
        max_iter: Maximum iterations for convergence
        tol: Convergence tolerance

    Returns:
        Calculated chemical shift changes (Δδ) for guest-observed NMR
    """
    H0, G0 = np.asarray(H0), np.asarray(G0)
    
    # Add protection against invalid K values
    KHG = max(KHG, 1e-6)
    Kd = max(Kd, 1e-6)
    KH2G = max(KH2G, 1e-6)
    
    d_delta_comp = np.zeros_like(H0, dtype=float)
    epsilon = 1e-10

    for i in range(len(H0)):
        H0_i, G0_i = H0[i], G0[i]

        # Initial guess for free concentrations
        H_free = H0_i / 2  # Start with reasonable guess
        G_free = G0_i / 2

        # Iterative solution for equilibrium concentrations
        for _ in range(max_iter):
            H_free_old = H_free
            G_free_old = G_free

            # Calculate complex concentrations from current free concentrations
            H2 = Kd * H_free**2
            HG = KHG * H_free * G_free
            H2G = KH2G * H_free * HG  # Changed: H + HG ⇌ H₂G

            # Update free concentrations from mass balance
            # From host mass balance: H0 = H_free + HG + 2*H2 + 2*H2G
            # From guest mass balance: G0 = G_free + HG + H2G

            # Guest mass balance: G0 = G_free + HG + H2G
            # G0 = G_free + KHG*H_free*G_free + KH2G*H_free*HG
            # G0 = G_free + KHG*H_free*G_free + KH2G*H_free*KHG*H_free*G_free
            # G0 = G_free * (1 + KHG*H_free + KH2G*KHG*H_free^2)
            H_old, G_old = H_free, G_free
            G_free = G0_i / (1 + KHG * H_free + KH2G * KHG * H_free**2)

            # Recalculate with updated G_free
            HG = KHG * H_free * G_free
            H2G = KH2G * H_free * HG

            # Host mass balance: H0 = H_free + HG + 2*H2 + 2*H2G
            # H0 = H_free + KHG*H_free*G_free + 2*Kd*H_free^2 + 2*KH2G*H_free*KHG*H_free*G_free
            # H0 = H_free * (1 + KHG*G_free + 2*Kd*H_free + 2*KH2G*KHG*H_free*G_free)

            # Rearrange to quadratic: (2*Kd + 2*KH2G*KHG*G_free)*H_free^2 + (1 + KHG*G_free)*H_free - H0 = 0
            a = 2 * Kd + 2 * KH2G * KHG * G_free
            b = 1 + KHG * G_free
            c = -H0_i

            if abs(a) < epsilon:
                H_free = -c / b if abs(b) > epsilon else epsilon
            else:
                disc = b**2 - 4 * a * c
                if disc >= 0:
                    sqrt_disc = np.sqrt(disc)
                    roots = np.array(
                        [(-b + sqrt_disc) / (2 * a), (-b - sqrt_disc) / (2 * a)]
                    )
                    H_free = select_physical_root(roots, 0.0, H0_i, epsilon)
                else:
                    H_free = epsilon

            if abs(H_free - H_old) < tol and abs(G_free - G_old) < tol:
                break

        # Calculate final species concentrations
        H2 = Kd * H_free**2
        HG = KHG * H_free * G_free
        H2G = KH2G * H_free * HG

        # Guest-observed chemical shift calculation
        # Only species containing guest contribute: G_free, HG, H2G
        # Standard weighted average: δ_obs = Σ(δ_i × [species_i]) / [total_guest]

        total_guest = G_free + HG + H2G
        if total_guest > epsilon:
            d_delta_comp[i] = (dHG * HG + dH2G * H2G) / total_guest
        else:
            d_delta_comp[i] = 0

    return d_delta_comp


def model_definitions(
    H0: ArrayLike, G0: ArrayLike, d_delta_exp: ArrayLike
) -> Dict[str, Dict[str, Any]]:
    """
    Define available binding models with their parameters and constraints.

    Args:
        H0: Total host concentration(s)
        G0: Total guest concentration(s)
        d_delta_exp: Experimental chemical shift changes (not used in definitions)

    Returns:
        Dictionary of model definitions with functions, initial guesses, bounds, and lambdas
    """
    
    # Estimate reasonable chemical shift bounds from experimental data
    max_delta = np.max(np.abs(d_delta_exp)) if len(d_delta_exp) > 0 else 1000
    # Allow up to 3x the observed maximum shift (accounts for incomplete saturation)
    delta_upper = max(max_delta * 3, 5000)
    delta_lower = -delta_upper
    
    return {
        "HG": {
            "function": binding_isotherm_1_1,
            "initial_guess": [100, max_delta * 1.5],  # Ka, d_inf
            "bounds": (
                [1e-3, delta_lower],           # Ka ≥ 1e-3 M⁻¹, shift lower bound
                [1e7, delta_upper]             # Ka ≤ 1e7 M⁻¹, shift upper bound
            ),
            "lambda": lambda H0, Ka, d_inf: binding_isotherm_1_1(H0, G0, Ka, d_inf),
            "description": "1:1 Host-Guest binding (H + G ⇌ HG)",
            "parameter_names": ["K(HG)", "d(HG)"],
        },
        "HG₂": {
            "function": binding_isotherm_1_2,
            "initial_guess": [100, 25, max_delta * 1.2, max_delta * 1.5],  # Ka, Kd, d_inf_1, d_inf_2
            "bounds": (
                [1e-3, 1e-3, delta_lower, delta_lower],     # Ka ≥ 1e-3 M⁻¹, Kd ≥ 1e-3 M⁻¹, shift bounds
                [1e7, 1e6, delta_upper, delta_upper]        # Ka ≤ 1e7 M⁻¹, Kd ≤ 1e6 M⁻¹, shift bounds
            ),
            "lambda": lambda H0, Ka, Kd, d_inf_1, d_inf_2: binding_isotherm_1_2(
                H0, G0, Ka, Kd, d_inf_1, d_inf_2
            ),
            "description": "1:2 Host-Guest binding (H + G ⇌ HG, HG + G ⇌ HG₂)",
            "parameter_names": ["K(HG)", "K(HG₂)", "d(HG)", "d(HG₂)"],
        },
        "H₂G": {
            "function": binding_isotherm_2_1,
            "initial_guess": [100, 25, max_delta * 1.2, max_delta * 1.5],  # Ka, Kd, d_inf_1, d_inf_2
            "bounds": (
                [1e-3, 1e-3, delta_lower, delta_lower],     # Ka ≥ 1e-3 M⁻¹, Kd ≥ 1e-3 M⁻¹, shift bounds
                [1e7, 1e6, delta_upper, delta_upper]        # Ka ≤ 1e7 M⁻¹, Kd ≤ 1e6 M⁻¹, shift bounds
            ),
            "lambda": lambda H0, Ka, Kd, d_inf_1, d_inf_2: binding_isotherm_2_1(
                H0, G0, Ka, Kd, d_inf_1, d_inf_2
            ),
            "description": "2:1 Host-Guest binding (H + G ⇌ HG, H + HG ⇌ H₂G)",
            "parameter_names": ["K(HG)", "K(H₂G)", "d(HG)", "d(H₂G)"],
        },
        "HG + H₂": {
            "function": binding_dimer,
            "initial_guess": [100, 10, max_delta * 1.5],  # Ka, Kd, d_inf_1
            "bounds": (
                [1e-3, 1e-3, delta_lower],          # Ka ≥ 1e-3 M⁻¹, Kd ≥ 1e-3 M⁻¹ (dimer formation), shift lower bound
                [1e7, 1e5, delta_upper]             # Ka ≤ 1e7 M⁻¹, Kd ≤ 1e5 M⁻¹, shift upper bound
            ),
            "lambda": lambda H0, Ka, Kd, d_inf_1: binding_dimer(
                H0, G0, Ka, Kd, d_inf_1
            ),
            "description": "Host-Guest binding with dimerization (H + G ⇌ HG, 2H ⇌ H₂)",
            "parameter_names": ["K(HG)", "K(H₂)", "d(HG)"],
        },
        "H₂G + HG + H₂": {
            "function": multi_model,
            "initial_guess": [
                100,                # KHG
                10,                 # Kd (dimer)
                25,                 # KH2G
                max_delta * 1.2,    # dHG
                max_delta * 1.5,    # dH2G
            ],
            "bounds": (
                [1e-3, 1e-3, 1e-3, delta_lower, delta_lower],        # All K ≥ 1e-3 M⁻¹, shift lower bounds
                [1e7, 1e5, 1e6, delta_upper, delta_upper]           # Upper limits: KHG ≤ 1e7, Kd ≤ 1e5, KH2G ≤ 1e6, shift uppers
            ),
            "lambda": lambda H0, KHG, Kd, KH2G, dHG, dH2G: multi_model(
                H0, G0, KHG, Kd, KH2G, dHG, dH2G
            ),
            "description": "Multi-equilibrium system (H + G ⇌ HG, 2H ⇌ H₂, H + HG ⇌ H₂G)",
            "parameter_names": ["K(HG)", "K(H₂)", "K(H₂G)", "d(HG)", "d(H₂G)"],
        },
    }


# Names used in older config files for the models in model_definitions
MODEL_ALIASES = {
    "1:1": "HG",
    "1:2": "HG₂",
    "2:1": "H₂G",
    "dimer": "HG + H₂",
    "multi": "H₂G + HG + H₂",
}


def apply_model_overrides(
    models: Dict[str, Dict[str, Any]], overrides: Optional[Dict[str, Any]]
) -> Dict[str, Dict[str, Any]]:
    """
    Apply ``models`` settings from the config to the model definitions.

    Each entry may set ``initial_guess`` (list, one value per parameter) and/or
    ``bounds`` (``lower`` and ``upper`` lists). Anything not set keeps the
    built-in, data-dependent default from model_definitions. Models are named
    as in the output (``HG``, ``HG₂``, ``H₂G``, ``HG + H₂``,
    ``H₂G + HG + H₂``); the older names ``1:1``, ``1:2``, ``2:1``, ``dimer``
    and ``multi`` are accepted too.

    Args:
        models: Output of model_definitions
        overrides: The config's ``models`` section (None or empty: no change)

    Returns:
        The model definitions with overrides applied

    Raises:
        ValueError: On unknown model names or keys, wrong lengths, or a
            configured initial guess outside the bounds (a default guess
            is moved inside configured bounds instead)
    """
    if not overrides:
        return models

    for key, settings in overrides.items():
        name = MODEL_ALIASES.get(key, key)
        if name not in models:
            valid = sorted(models) + sorted(MODEL_ALIASES)
            raise ValueError(f"Unknown model '{key}' in config. Valid names: {valid}")
        settings = settings or {}
        unknown = sorted(set(settings) - {"initial_guess", "bounds"})
        if unknown:
            raise ValueError(
                f"Unknown key(s) {unknown} for model '{key}'; use initial_guess and/or bounds"
            )

        model = models[name]
        n_params = len(model["parameter_names"])
        lower, upper = (list(b) for b in model["bounds"])

        if "bounds" in settings:
            bounds = settings["bounds"] or {}
            for side in ("lower", "upper"):
                if side in bounds:
                    values = [float(v) for v in bounds[side]]
                    if len(values) != n_params:
                        raise ValueError(
                            f"models.{key}.bounds.{side} needs {n_params} values "
                            f"({', '.join(model['parameter_names'])}), got {len(values)}"
                        )
                    if side == "lower":
                        lower = values
                    else:
                        upper = values
            if any(lo >= hi for lo, hi in zip(lower, upper)):
                raise ValueError(f"models.{key}.bounds: every lower bound must be below its upper bound")
            model["bounds"] = (lower, upper)

        if "initial_guess" in settings:
            guess = [float(v) for v in settings["initial_guess"]]
            if len(guess) != n_params:
                raise ValueError(
                    f"models.{key}.initial_guess needs {n_params} values "
                    f"({', '.join(model['parameter_names'])}), got {len(guess)}"
                )
            model["initial_guess"] = guess

        outside = [
            p for p, g, lo, hi in zip(model["parameter_names"], model["initial_guess"], lower, upper)
            if not lo <= g <= hi
        ]
        if outside and "initial_guess" in settings:
            raise ValueError(
                f"models.{key}: initial guess outside bounds for {', '.join(outside)}"
            )
        if outside:
            # Only bounds were set: move the built-in default guess inside them
            model["initial_guess"] = [
                min(max(g, lo), hi)
                for g, lo, hi in zip(model["initial_guess"], lower, upper)
            ]
            logging.info(
                f"[{name}] Default initial guess moved inside the configured bounds "
                f"for {', '.join(outside)}"
            )
        logging.info(f"[{name}] Using initial guess/bounds from config")

    return models
