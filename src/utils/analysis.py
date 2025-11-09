"""
Data analysis utilities.
"""

import numpy as np
from scipy.optimize import curve_fit
from typing import Tuple, Optional


def fit_power_law(x: np.ndarray, y: np.ndarray,
                  return_errors: bool = False) -> Tuple:
    """
    Fit data to power law: y = A * x^alpha

    Args:
        x: Independent variable
        y: Dependent variable
        return_errors: Return fitting errors

    Returns:
        Tuple of (A, alpha) or (A, alpha, errors) if return_errors=True
    """
    # Use log-log fit for initial guess
    log_x = np.log(x)
    log_y = np.log(np.abs(y))

    # Linear fit in log space
    coeffs = np.polyfit(log_x, log_y, 1)
    alpha_init = coeffs[0]
    A_init = np.exp(coeffs[1])

    # Refined fit
    def power_law(x, A, alpha):
        return A * x**alpha

    try:
        params, covariance = curve_fit(power_law, x, y, p0=[A_init, alpha_init])
        A, alpha = params

        if return_errors:
            errors = np.sqrt(np.diag(covariance))
            return A, alpha, errors
        else:
            return A, alpha
    except:
        if return_errors:
            return A_init, alpha_init, np.array([np.inf, np.inf])
        else:
            return A_init, alpha_init


def analyze_finite_size_scaling(sizes: np.ndarray, values: np.ndarray,
                                extrapolate: bool = True) -> Tuple:
    """
    Perform finite-size scaling analysis.

    Fits data to: value(L) = value(∞) + A / L^alpha

    Args:
        sizes: System sizes (L values)
        values: Observable values at each size
        extrapolate: Whether to extrapolate to L→∞

    Returns:
        Tuple of (value_infinity, A, alpha) or None if fit fails
    """
    inv_L = 1.0 / sizes

    # Define fitting function
    def scaling_func(inv_L, val_inf, A, alpha):
        return val_inf + A * inv_L**alpha

    try:
        # Initial guess
        val_inf_guess = values[-1]  # Largest system
        A_guess = values[0] - val_inf_guess
        alpha_guess = 1.0

        params, _ = curve_fit(scaling_func, inv_L, values,
                             p0=[val_inf_guess, A_guess, alpha_guess])

        val_inf, A, alpha = params

        if extrapolate:
            return val_inf, A, alpha
        else:
            return params
    except:
        return None


def calculate_structure_factor(correlations: np.ndarray, L: int) -> Tuple[np.ndarray, np.ndarray]:
    """
    Calculate structure factor S(q) from real-space correlations.

    S(q) = ∑_r e^{iqr} C(r)

    Args:
        correlations: Real-space correlation function C(r)
        L: System size

    Returns:
        Tuple of (q_values, S_q)
    """
    # Momentum values for finite system
    q_values = 2 * np.pi * np.arange(L) / L

    # Fourier transform
    S_q = np.zeros(L, dtype=np.complex128)
    r_values = np.arange(len(correlations))

    for i, q in enumerate(q_values):
        S_q[i] = np.sum(correlations * np.exp(1j * q * r_values))

    return q_values, np.real(S_q)
