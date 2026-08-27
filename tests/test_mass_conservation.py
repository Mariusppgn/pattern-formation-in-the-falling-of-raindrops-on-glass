from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from rain_glass.config import SimulationConfig
from rain_glass.grid import SpectralGrid
from rain_glass.integrators import SemiImplicitEuler
from rain_glass.physics import linear_symbol


def test_deterministic_step_conserves_mass() -> None:
    base = SimulationConfig()
    config = replace(
        base,
        grid=replace(base.grid, nx=32, ny=28, lx=8.0, ly=7.0),
        physics=replace(
            base.physics,
            tangential_gravity_coefficient=0.2,
            air_shear_coefficient=0.1,
            evaporation_rate=0.0,
        ),
        wetting=replace(base.wetting, sigma_w=0.0),
        rain=replace(base.rain, rate=0.0),
    )
    grid = SpectralGrid.from_config(config.grid)
    h = config.film.initial_height + 0.005 * (
        np.cos(2.0 * np.pi * grid.x_mesh / grid.lx)
        + 0.5 * np.sin(2.0 * np.pi * grid.y_mesh / grid.ly)
    )
    wettability = np.full(grid.shape, config.wetting.w0)
    updated = SemiImplicitEuler(grid, config, wettability).step(h, 1.0e-5)
    assert grid.integrate(updated) == pytest.approx(grid.integrate(h), abs=2.0e-13)


def test_linear_stabilization_scales_with_selected_height() -> None:
    config = SimulationConfig()
    grid = SpectralGrid.from_config(config.grid)
    reference_symbol = linear_symbol(grid, config)
    selected_height = 2.0 * config.film.h_reference
    adaptive_symbol = linear_symbol(grid, config, selected_height)
    np.testing.assert_allclose(adaptive_symbol, 8.0 * reference_symbol)
