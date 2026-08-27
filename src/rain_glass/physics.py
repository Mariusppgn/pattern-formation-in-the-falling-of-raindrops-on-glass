"""Conservative deterministic thin-film fluxes and right-hand side."""

from __future__ import annotations

import numpy as np

from rain_glass.config import SimulationConfig, Vector2
from rain_glass.grid import FloatArray, SpectralGrid
from rain_glass.operators import dealias, divergence, gradient, laplacian
from rain_glass.wetting import derjaguin_pressure


def _unit_vector(vector: Vector2, name: str) -> Vector2:
    norm = float(np.hypot(*vector))
    if norm == 0.0:
        raise ValueError(f"{name} direction cannot be zero when its forcing is active")
    return (vector[0] / norm, vector[1] / norm)


def deterministic_flux(
    h: FloatArray,
    grid: SpectralGrid,
    config: SimulationConfig,
    wettability: FloatArray,
    air_pressure: FloatArray | None = None,
) -> tuple[FloatArray, FloatArray]:
    r"""Build the real-space conservative flux.

    ``q = h^3[grad(Delta h) + grad(Pi) - B_n grad(h)]
           + G_t h^3 e_g + A_tau h^2 e_a - h^3 grad(P_a)``.
    """
    if h.shape != grid.shape or wettability.shape != grid.shape:
        raise ValueError("h and wettability must match the spectral grid")
    laplacian_h = laplacian(h, grid)
    capillary_x, capillary_y = gradient(laplacian_h, grid)
    pressure = derjaguin_pressure(h, config.film.delta, wettability)
    wetting_x, wetting_y = gradient(pressure, grid)
    slope_x, slope_y = gradient(h, grid)

    h_squared = h**2
    h_cubed = h**3
    flux_x = h_cubed * (
        capillary_x + wetting_x - config.physics.normal_gravity_coefficient * slope_x
    )
    flux_y = h_cubed * (
        capillary_y + wetting_y - config.physics.normal_gravity_coefficient * slope_y
    )

    if config.physics.tangential_gravity_coefficient != 0.0:
        gravity_x, gravity_y = _unit_vector(config.physics.gravity_direction, "gravity")
        flux_x += config.physics.tangential_gravity_coefficient * h_cubed * gravity_x
        flux_y += config.physics.tangential_gravity_coefficient * h_cubed * gravity_y

    if config.physics.air_shear_coefficient != 0.0:
        air_x, air_y = _unit_vector(config.physics.air_direction, "air")
        flux_x += config.physics.air_shear_coefficient * h_squared * air_x
        flux_y += config.physics.air_shear_coefficient * h_squared * air_y

    if air_pressure is not None:
        if air_pressure.shape != grid.shape:
            raise ValueError("air_pressure must match the spectral grid")
        pressure_x, pressure_y = gradient(air_pressure, grid)
        flux_x -= h_cubed * pressure_x
        flux_y -= h_cubed * pressure_y

    enabled = config.numerics.dealiasing
    return dealias(flux_x, grid, enabled), dealias(flux_y, grid, enabled)


def deterministic_rhs(
    h: FloatArray,
    grid: SpectralGrid,
    config: SimulationConfig,
    wettability: FloatArray,
    air_pressure: FloatArray | None = None,
) -> FloatArray:
    """Return ``-div(q) - E`` while retaining conservative flux form."""
    flux_x, flux_y = deterministic_flux(h, grid, config, wettability, air_pressure)
    rhs = -divergence(flux_x, flux_y, grid)
    if config.physics.evaporation_rate != 0.0:
        rhs = rhs - config.physics.evaporation_rate
    return np.asarray(rhs, dtype=np.float64)


def linear_symbol(
    grid: SpectralGrid,
    config: SimulationConfig,
    reference_height: float | None = None,
) -> FloatArray:
    r"""Return the Fourier symbol of the constant-mobility stiff operator.

    ``L_k = -h_*^3 (|k|^4 + B_n |k|^2)``.

    The integrator selects ``h_* = max(h_reference, max(h))`` at every accepted-state
    evaluation; callers may omit it to recover the configured reference splitting.
    """
    height = config.film.h_reference if reference_height is None else reference_height
    if height <= 0.0:
        raise ValueError("linear reference height must be positive")
    return np.asarray(
        -(height**3) * (grid.k_fourth + config.physics.normal_gravity_coefficient * grid.k_squared),
        dtype=np.float64,
    )
