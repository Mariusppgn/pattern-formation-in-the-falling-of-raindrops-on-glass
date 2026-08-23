"""Precursor-film Derjaguin pressure."""

from __future__ import annotations

import numpy as np

from rain_glass.grid import FloatArray


def derjaguin_pressure(h: FloatArray, delta: float, wettability: FloatArray) -> FloatArray:
    r"""Evaluate ``Pi = W[(delta/h)^6 - (delta/h)^3]``.

    The expression is finite because the numerical method rejects non-positive film heights.
    No positivity clipping is performed here.
    """
    if delta <= 0.0:
        raise ValueError("delta must be positive")
    if h.shape != wettability.shape:
        raise ValueError("h and wettability must have identical shapes")
    if np.any(h <= 0.0):
        raise ValueError("Derjaguin pressure is undefined for non-positive h")
    ratio_cubed = (delta / h) ** 3
    return np.asarray(wettability * (ratio_cubed**2 - ratio_cubed), dtype=np.float64)

