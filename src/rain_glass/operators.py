"""Fourier pseudo-spectral differential operators."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from rain_glass.grid import FloatArray, SpectralGrid

ComplexArray = NDArray[np.complex128]


def fft2(field: FloatArray) -> ComplexArray:
    return np.asarray(np.fft.fft2(field), dtype=np.complex128)


def ifft2_real(spectrum: ComplexArray) -> FloatArray:
    return np.asarray(np.fft.ifft2(spectrum).real, dtype=np.float64)


def gradient(field: FloatArray, grid: SpectralGrid) -> tuple[FloatArray, FloatArray]:
    """Return ``(d/dx, d/dy)`` using the periodic Fourier representation."""
    spectrum = fft2(field)
    return (
        ifft2_real(1j * grid.kx * spectrum),
        ifft2_real(1j * grid.ky * spectrum),
    )


def laplacian(field: FloatArray, grid: SpectralGrid) -> FloatArray:
    return ifft2_real(-grid.k_squared * fft2(field))


def divergence(
    flux_x: FloatArray,
    flux_y: FloatArray,
    grid: SpectralGrid,
) -> FloatArray:
    """Return the spectral divergence without expanding product derivatives."""
    spectrum = 1j * grid.kx * fft2(flux_x) + 1j * grid.ky * fft2(flux_y)
    return ifft2_real(spectrum)


def dealias(field: FloatArray, grid: SpectralGrid, enabled: bool = True) -> FloatArray:
    """Apply the two-thirds truncation rule to a real-space nonlinear field."""
    if not enabled:
        return np.asarray(field, dtype=np.float64)
    return ifft2_real(fft2(field) * grid.dealias_mask)

