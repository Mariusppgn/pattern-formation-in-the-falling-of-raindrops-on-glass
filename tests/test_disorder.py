from __future__ import annotations

import numpy as np
import pytest

from rain_glass.disorder import correlated_gaussian_field
from rain_glass.grid import SpectralGrid


def test_disorder_is_normalized_and_reproducible() -> None:
    grid = SpectralGrid(nx=40, ny=32, lx=10.0, ly=8.0)
    first = correlated_gaussian_field(grid, 0.7, np.random.default_rng(42))
    second = correlated_gaussian_field(grid, 0.7, np.random.default_rng(42))
    np.testing.assert_array_equal(first, second)
    assert float(np.mean(first)) == pytest.approx(0.0, abs=2.0e-16)
    assert float(np.std(first)) == pytest.approx(1.0, abs=2.0e-15)

