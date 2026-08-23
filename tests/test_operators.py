from __future__ import annotations

import numpy as np

from rain_glass.grid import SpectralGrid
from rain_glass.operators import divergence, gradient, laplacian


def test_gradient_and_laplacian_of_periodic_mode() -> None:
    grid = SpectralGrid(nx=32, ny=24, lx=2.0 * np.pi, ly=2.0 * np.pi)
    field = np.sin(3.0 * grid.x_mesh) * np.cos(2.0 * grid.y_mesh)
    expected_x = 3.0 * np.cos(3.0 * grid.x_mesh) * np.cos(2.0 * grid.y_mesh)
    expected_y = -2.0 * np.sin(3.0 * grid.x_mesh) * np.sin(2.0 * grid.y_mesh)
    derivative_x, derivative_y = gradient(field, grid)
    np.testing.assert_allclose(derivative_x, expected_x, atol=2.0e-13)
    np.testing.assert_allclose(derivative_y, expected_y, atol=2.0e-13)
    np.testing.assert_allclose(laplacian(field, grid), -13.0 * field, atol=5.0e-13)


def test_periodic_divergence_integrates_to_zero() -> None:
    grid = SpectralGrid(nx=18, ny=20, lx=3.0, ly=4.0)
    flux_x = np.sin(2.0 * np.pi * grid.x_mesh / grid.lx)
    flux_y = np.cos(4.0 * np.pi * grid.y_mesh / grid.ly)
    assert abs(grid.integrate(divergence(flux_x, flux_y, grid))) < 1.0e-13

