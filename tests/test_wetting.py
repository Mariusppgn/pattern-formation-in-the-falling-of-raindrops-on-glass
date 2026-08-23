from __future__ import annotations

import numpy as np

from rain_glass.wetting import derjaguin_pressure


def test_derjaguin_pressure_vanishes_at_precursor_height() -> None:
    delta = 0.1
    h = np.full((8, 7), delta)
    wettability = np.linspace(0.5, 1.5, h.size).reshape(h.shape)
    np.testing.assert_array_equal(derjaguin_pressure(h, delta, wettability), 0.0)


def test_derjaguin_pressure_rejects_non_positive_height() -> None:
    h = np.ones((3, 3))
    h[1, 1] = 0.0
    with np.testing.assert_raises(ValueError):
        derjaguin_pressure(h, 0.1, np.ones_like(h))

