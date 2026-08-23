from __future__ import annotations

import numpy as np
import pytest

from rain_glass.grid import SpectralGrid
from rain_glass.observables import anisotropy_statistics, cluster_statistics


def test_cluster_statistics_detect_two_components() -> None:
    grid = SpectralGrid(nx=10, ny=8, lx=10.0, ly=8.0)
    mask = np.zeros(grid.shape, dtype=bool)
    mask[1:3, 1:4] = True
    mask[5:7, 7:9] = True
    statistics = cluster_statistics(mask, grid)
    assert statistics.count == 2
    assert statistics.largest_area == pytest.approx(6.0)
    assert statistics.largest_fraction_of_wet_area == pytest.approx(0.6)


def test_flat_field_has_zero_anisotropy() -> None:
    grid = SpectralGrid(nx=16, ny=16, lx=4.0, ly=4.0)
    statistics = anisotropy_statistics(np.ones(grid.shape), grid)
    assert statistics.index == 0.0

