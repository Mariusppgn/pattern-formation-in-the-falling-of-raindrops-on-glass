from __future__ import annotations

from dataclasses import replace

import numpy as np

from rain_glass.config import SimulationConfig
from rain_glass.grid import SpectralGrid
from rain_glass.integrators import SemiImplicitEuler
from rain_glass.physics import deterministic_rhs


def test_uniform_film_is_stationary_without_sources() -> None:
    base = SimulationConfig()
    config = replace(
        base,
        grid=replace(base.grid, nx=24, ny=20),
        physics=replace(
            base.physics,
            tangential_gravity_coefficient=0.0,
            air_shear_coefficient=0.0,
            evaporation_rate=0.0,
        ),
        rain=replace(base.rain, rate=0.0),
        wetting=replace(base.wetting, sigma_w=0.0),
    )
    grid = SpectralGrid.from_config(config.grid)
    h = np.full(grid.shape, config.film.initial_height)
    wettability = np.full(grid.shape, config.wetting.w0)
    np.testing.assert_allclose(deterministic_rhs(h, grid, config, wettability), 0.0, atol=1.0e-14)
    updated = SemiImplicitEuler(grid, config, wettability).step(h, config.time.dt)
    np.testing.assert_allclose(updated, h, atol=1.0e-14)
