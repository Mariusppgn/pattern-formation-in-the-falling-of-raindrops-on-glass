"""Frozen correlated wettability disorder."""

from __future__ import annotations

import numpy as np

from rain_glass.grid import FloatArray, SpectralGrid
from rain_glass.operators import fft2, ifft2_real


def correlated_gaussian_field(
    grid: SpectralGrid,
    correlation_length: float,
    rng: np.random.Generator,
) -> FloatArray:
    """Generate a zero-mean, unit-variance frozen Gaussian random field."""
    if correlation_length <= 0.0:
        raise ValueError("correlation_length must be positive")
    white_noise = rng.normal(size=grid.shape)
    gaussian_filter = np.exp(-0.5 * correlation_length**2 * grid.k_squared)
    field = ifft2_real(fft2(white_noise) * gaussian_filter)
    field -= np.mean(field)
    standard_deviation = float(np.std(field))
    if standard_deviation <= np.finfo(float).eps:
        raise ValueError("correlation length is too large for this domain and resolution")
    return np.asarray(field / standard_deviation, dtype=np.float64)


def wettability_field(
    grid: SpectralGrid,
    w0: float,
    sigma_w: float,
    correlation_length: float,
    rng: np.random.Generator,
) -> FloatArray:
    """Return ``W0 * (1 + sigma_W * xi)`` with frozen normalized disorder."""
    if sigma_w < 0.0:
        raise ValueError("sigma_w must be non-negative")
    if sigma_w == 0.0:
        return np.full(grid.shape, w0, dtype=float)
    disorder = correlated_gaussian_field(grid, correlation_length, rng)
    return np.asarray(w0 * (1.0 + sigma_w * disorder), dtype=np.float64)

