"""Time integrators for the reduced thin-film equation."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from rain_glass.config import SimulationConfig
from rain_glass.grid import FloatArray, SpectralGrid
from rain_glass.operators import fft2, ifft2_real
from rain_glass.physics import deterministic_rhs, linear_symbol


@dataclass(frozen=True)
class SemiImplicitEuler:
    """First-order Euler method with implicit constant-mobility stiff terms."""

    grid: SpectralGrid
    config: SimulationConfig
    wettability: FloatArray

    def step(self, h: FloatArray, dt: float) -> FloatArray:
        if dt <= 0.0:
            raise ValueError("dt must be positive")
        # Use the largest resolved height as the implicit mobility scale. Adding and
        # subtracting the same linear operator leaves the PDE unchanged, while avoiding an
        # explicitly treated fourth-order remainder when impacts are much thicker than h_r.
        reference_height = max(self.config.film.h_reference, float(np.max(h)))
        symbol = linear_symbol(self.grid, self.config, reference_height)
        linear_h = ifft2_real(symbol * fft2(h))
        nonlinear_rhs = deterministic_rhs(h, self.grid, self.config, self.wettability) - linear_h
        updated_spectrum = (fft2(h) + dt * fft2(nonlinear_rhs)) / (1.0 - dt * symbol)
        return ifft2_real(updated_spectrum)
