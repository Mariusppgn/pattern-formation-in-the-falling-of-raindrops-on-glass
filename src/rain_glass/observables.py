"""Statistical observables for wetting-pattern classification."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy import ndimage

from rain_glass.grid import FloatArray, SpectralGrid
from rain_glass.operators import fft2


@dataclass(frozen=True)
class ClusterStatistics:
    count: int
    areas: FloatArray
    largest_area: float
    largest_fraction_of_wet_area: float
    percolates_horizontally: bool
    percolates_vertically: bool


@dataclass(frozen=True)
class AnisotropyStatistics:
    eigenvalues: FloatArray
    principal_direction: FloatArray
    index: float


@dataclass(frozen=True)
class SnapshotObservables:
    wet_fraction: float
    cluster_count: int
    largest_cluster_area: float
    largest_cluster_fraction: float
    percolates_horizontally: bool
    percolates_vertically: bool
    anisotropy: float


def wet_mask(h: FloatArray, delta: float, threshold: float) -> NDArray[np.bool_]:
    """Classify cells as wet when ``h > delta + threshold``."""
    if threshold < 0.0:
        raise ValueError("wet threshold must be non-negative")
    return np.asarray(h > delta + threshold, dtype=np.bool_)


def wet_fraction(mask: NDArray[np.bool_]) -> float:
    return float(np.mean(mask))


def cluster_statistics(mask: NDArray[np.bool_], grid: SpectralGrid) -> ClusterStatistics:
    """Measure 4-connected clusters.

    V1 intentionally uses non-periodic labeling. Periodic derivatives remain exact, but clusters
    crossing a domain edge are counted separately. A periodic union-find implementation is planned.
    """
    structure = ndimage.generate_binary_structure(rank=2, connectivity=1)
    labels, count = ndimage.label(mask, structure=structure)
    if count == 0:
        areas = np.empty(0, dtype=float)
        return ClusterStatistics(0, areas, 0.0, 0.0, False, False)

    cell_counts = np.bincount(labels.ravel())[1:]
    areas = np.asarray(cell_counts * grid.cell_area, dtype=np.float64)
    largest_area = float(np.max(areas))
    wet_area = float(np.sum(areas))

    horizontal = False
    vertical = False
    for label_index in range(1, count + 1):
        horizontal = horizontal or bool(
            np.any(labels[:, 0] == label_index) and np.any(labels[:, -1] == label_index)
        )
        vertical = vertical or bool(
            np.any(labels[0, :] == label_index) and np.any(labels[-1, :] == label_index)
        )
    return ClusterStatistics(
        int(count),
        areas,
        largest_area,
        largest_area / wet_area,
        horizontal,
        vertical,
    )


def structure_factor(h: FloatArray) -> FloatArray:
    """Return ``|FFT(h - mean(h))|^2 / N`` with the zero mode removed."""
    fluctuation = h - np.mean(h)
    power = np.abs(fft2(np.asarray(fluctuation, dtype=np.float64))) ** 2 / h.size
    power[0, 0] = 0.0
    return np.asarray(power, dtype=np.float64)


def radial_structure_factor(
    h: FloatArray,
    grid: SpectralGrid,
    bins: int | None = None,
) -> tuple[FloatArray, FloatArray]:
    """Return radial wave-number centers and azimuthally averaged structure factor."""
    bin_count = bins or max(8, min(grid.nx, grid.ny) // 2)
    radial_wave_number = np.sqrt(grid.k_squared).ravel()
    power = structure_factor(h).ravel()
    edges = np.linspace(0.0, float(np.max(radial_wave_number)), bin_count + 1)
    indices = np.clip(np.digitize(radial_wave_number, edges) - 1, 0, bin_count - 1)
    sums = np.bincount(indices, weights=power, minlength=bin_count)
    counts = np.bincount(indices, minlength=bin_count)
    radial_power = np.divide(sums, counts, out=np.zeros_like(sums), where=counts > 0)
    centers = 0.5 * (edges[:-1] + edges[1:])
    return np.asarray(centers), np.asarray(radial_power)


def dominant_wavelength(h: FloatArray, grid: SpectralGrid) -> float | None:
    wave_numbers, radial_power = radial_structure_factor(h, grid)
    valid = wave_numbers > 0.0
    if not np.any(valid) or float(np.max(radial_power[valid])) <= 0.0:
        return None
    peak = float(wave_numbers[valid][np.argmax(radial_power[valid])])
    return 2.0 * np.pi / peak


def anisotropy_statistics(h: FloatArray, grid: SpectralGrid) -> AnisotropyStatistics:
    """Compute the normalized second spectral-moment tensor and its anisotropy."""
    power = structure_factor(h)
    denominator = float(np.sum(grid.k_squared * power))
    if denominator <= np.finfo(float).eps:
        return AnisotropyStatistics(np.zeros(2), np.array([1.0, 0.0]), 0.0)
    tensor = np.array(
        [
            [np.sum(grid.kx * grid.kx * power), np.sum(grid.kx * grid.ky * power)],
            [np.sum(grid.kx * grid.ky * power), np.sum(grid.ky * grid.ky * power)],
        ],
        dtype=float,
    ) / denominator
    eigenvalues, eigenvectors = np.linalg.eigh(tensor)
    principal = eigenvectors[:, -1]
    anisotropy_index = float(
        (eigenvalues[-1] - eigenvalues[0]) / max(float(np.sum(eigenvalues)), np.finfo(float).eps)
    )
    return AnisotropyStatistics(
        np.asarray(eigenvalues), np.asarray(principal), anisotropy_index
    )


def measure_snapshot(
    h: FloatArray,
    grid: SpectralGrid,
    delta: float,
    wet_threshold: float,
) -> SnapshotObservables:
    mask = wet_mask(h, delta, wet_threshold)
    clusters = cluster_statistics(mask, grid)
    anisotropy = anisotropy_statistics(h, grid)
    return SnapshotObservables(
        wet_fraction(mask),
        clusters.count,
        clusters.largest_area,
        clusters.largest_fraction_of_wet_area,
        clusters.percolates_horizontally,
        clusters.percolates_vertically,
        anisotropy.index,
    )

