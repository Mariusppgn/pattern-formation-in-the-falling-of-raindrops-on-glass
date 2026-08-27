"""Reproducible point-process rainfall with volume-conserving impacts."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from rain_glass.config import RainConfig, VolumeDistributionConfig
from rain_glass.grid import FloatArray, SpectralGrid


def periodic_gaussian_kernel(
    grid: SpectralGrid,
    center_x: float,
    center_y: float,
    width: float,
    aspect_ratio: float = 1.0,
    direction: tuple[float, float] = (1.0, 0.0),
) -> FloatArray:
    """Return a normalized periodic Gaussian impact footprint.

    ``width`` is the transverse standard deviation. ``aspect_ratio`` multiplies the
    standard deviation along ``direction`` and represents the initial oblique spreading
    of a wind-driven impact on the glass.
    """
    if width <= 0.0:
        raise ValueError("impact width must be positive")
    if aspect_ratio < 1.0:
        raise ValueError("impact aspect ratio must be at least 1")
    direction_norm = float(np.hypot(*direction))
    if direction_norm == 0.0:
        raise ValueError("impact direction cannot be zero")
    direction_x = direction[0] / direction_norm
    direction_y = direction[1] / direction_norm
    distance_x = (grid.x_mesh - center_x + 0.5 * grid.lx) % grid.lx - 0.5 * grid.lx
    distance_y = (grid.y_mesh - center_y + 0.5 * grid.ly) % grid.ly - 0.5 * grid.ly
    distance_parallel = direction_x * distance_x + direction_y * distance_y
    distance_transverse = -direction_y * distance_x + direction_x * distance_y
    longitudinal_width = aspect_ratio * width
    kernel = np.exp(
        -0.5 * (distance_parallel**2 / longitudinal_width**2 + distance_transverse**2 / width**2)
    )
    normalization = grid.integrate(np.asarray(kernel, dtype=np.float64))
    if normalization <= 0.0:
        raise ValueError("impact kernel cannot be normalized on this grid")
    return np.asarray(kernel / normalization, dtype=np.float64)


def deposit_impact(
    h: FloatArray,
    grid: SpectralGrid,
    center_x: float,
    center_y: float,
    volume: float,
    width: float,
    efficiency: float = 1.0,
    aspect_ratio: float = 1.0,
    direction: tuple[float, float] = (1.0, 0.0),
) -> FloatArray:
    """Add one impact and increase total mass by exactly ``efficiency * volume``."""
    if volume < 0.0:
        raise ValueError("impact volume must be non-negative")
    if not 0.0 <= efficiency <= 1.0:
        raise ValueError("efficiency must lie in [0, 1]")
    kernel = periodic_gaussian_kernel(
        grid,
        center_x,
        center_y,
        width,
        aspect_ratio,
        direction,
    )
    return np.asarray(h + efficiency * volume * kernel, dtype=np.float64)


def sample_volume(
    distribution: VolumeDistributionConfig,
    rng: np.random.Generator,
) -> float:
    """Sample one reduced volume from a configured distribution."""
    if distribution.kind == "constant":
        volume = distribution.value
    elif distribution.kind == "lognormal":
        volume = float(rng.lognormal(mean=distribution.mean, sigma=distribution.sigma))
    elif distribution.kind == "custom":
        values = np.asarray(distribution.values, dtype=float)
        probabilities = None
        if distribution.probabilities:
            probabilities_array = np.asarray(distribution.probabilities, dtype=float)
            probabilities = probabilities_array / np.sum(probabilities_array)
        volume = float(rng.choice(values, p=probabilities))
    else:  # pragma: no cover - configuration typing and validation guard this branch
        raise ValueError(f"unsupported volume distribution: {distribution.kind}")
    if volume < 0.0:
        raise ValueError("sampled volume must be non-negative")
    return float(volume)


@dataclass(frozen=True)
class RainStep:
    field: FloatArray
    impact_count: int
    injected_volume: float


def apply_stochastic_rain(
    h: FloatArray,
    grid: SpectralGrid,
    config: RainConfig,
    dt: float,
    rng: np.random.Generator,
) -> RainStep:
    """Apply a Poisson number of impacts over ``dt``.

    ``config.rate`` is the total arrival intensity on the simulated domain, in impacts per
    nondimensional time. Positions are uniform in V1.
    """
    if dt < 0.0:
        raise ValueError("dt must be non-negative")
    impact_count = int(rng.poisson(config.rate * dt))
    updated = np.array(h, copy=True)
    injected_volume = 0.0
    for _ in range(impact_count):
        volume = sample_volume(config.distribution, rng)
        center_x = float(rng.uniform(0.0, grid.lx))
        center_y = float(rng.uniform(0.0, grid.ly))
        updated = deposit_impact(
            updated,
            grid,
            center_x,
            center_y,
            volume,
            config.kernel_width,
            config.efficiency,
            config.footprint_aspect_ratio,
            config.footprint_direction,
        )
        injected_volume += config.efficiency * volume
    return RainStep(updated, impact_count, injected_volume)
