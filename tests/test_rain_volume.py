from __future__ import annotations

import numpy as np
import pytest

from rain_glass.config import VolumeDistributionConfig
from rain_glass.grid import SpectralGrid
from rain_glass.rain import deposit_impact, periodic_gaussian_kernel, sample_volume


@pytest.mark.parametrize("center", [(0.0, 0.0), (2.99, 1.99), (1.23, 0.87)])
def test_periodic_impact_kernel_has_unit_integral(center: tuple[float, float]) -> None:
    grid = SpectralGrid(nx=48, ny=40, lx=3.0, ly=2.0)
    kernel = periodic_gaussian_kernel(grid, *center, width=0.11)
    assert grid.integrate(kernel) == pytest.approx(1.0, abs=5.0e-15)


def test_one_impact_increases_mass_by_deposited_volume() -> None:
    grid = SpectralGrid(nx=40, ny=36, lx=5.0, ly=4.0)
    initial = np.full(grid.shape, 0.1)
    volume = 0.37
    efficiency = 0.8
    updated = deposit_impact(initial, grid, 4.95, 0.03, volume, 0.18, efficiency)
    mass_change = grid.integrate(updated) - grid.integrate(initial)
    assert mass_change == pytest.approx(efficiency * volume, abs=2.0e-14)


def test_elongated_impact_is_oriented_and_volume_conserving() -> None:
    grid = SpectralGrid(nx=96, ny=96, lx=6.0, ly=6.0)
    kernel = periodic_gaussian_kernel(
        grid,
        center_x=3.0,
        center_y=3.0,
        width=0.12,
        aspect_ratio=5.0,
        direction=(0.0, -1.0),
    )
    x_variance = grid.integrate(kernel * (grid.x_mesh - 3.0) ** 2)
    y_variance = grid.integrate(kernel * (grid.y_mesh - 3.0) ** 2)
    assert grid.integrate(kernel) == pytest.approx(1.0, abs=5.0e-15)
    assert y_variance / x_variance == pytest.approx(25.0, rel=2.0e-3)
    reversed_axis = periodic_gaussian_kernel(
        grid,
        center_x=3.0,
        center_y=3.0,
        width=0.12,
        aspect_ratio=5.0,
        direction=(0.0, 1.0),
    )
    np.testing.assert_allclose(reversed_axis, kernel)


def test_custom_volume_distribution_uses_configured_support() -> None:
    distribution = VolumeDistributionConfig(
        kind="custom", values=(0.1, 0.4), probabilities=(0.0, 1.0)
    )
    assert sample_volume(distribution, np.random.default_rng(7)) == 0.4
