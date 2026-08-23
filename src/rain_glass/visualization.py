"""Matplotlib diagnostics for simulation runs."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from rain_glass.config import SimulationConfig
from rain_glass.grid import SpectralGrid
from rain_glass.observables import structure_factor, wet_mask
from rain_glass.solver import SimulationResult


def save_figures(
    result: SimulationResult,
    config: SimulationConfig,
    output_directory: str | Path | None = None,
) -> tuple[Path, ...]:
    """Create final field, wet mask, histories and structure-factor PNG files."""
    directory = Path(output_directory or config.outputs.directory)
    directory.mkdir(parents=True, exist_ok=True)
    grid = SpectralGrid.from_config(config.grid)
    final_field = result.fields[-1]
    threshold = 0.25 * config.film.delta
    extent = (0.0, grid.lx, 0.0, grid.ly)
    paths: list[Path] = []

    for filename, data, title, color_map in (
        ("final_thickness.png", final_field, "Final water thickness", "viridis"),
        (
            "final_wet_mask.png",
            wet_mask(final_field, config.film.delta, threshold),
            "Final wet mask",
            "Blues",
        ),
    ):
        figure, axis = plt.subplots(figsize=(6.2, 5.1), constrained_layout=True)
        image = axis.imshow(data, origin="lower", extent=extent, cmap=color_map, aspect="equal")
        axis.set(xlabel="x", ylabel="y", title=title)
        figure.colorbar(image, ax=axis)
        path = directory / filename
        figure.savefig(path, dpi=180)
        plt.close(figure)
        paths.append(path)

    figure, axes = plt.subplots(2, 1, figsize=(7.0, 6.5), sharex=True, constrained_layout=True)
    axes[0].plot(result.times, result.masses, marker="o", markersize=3)
    axes[0].set(ylabel="Mass", title="Conservation and wetting history")
    axes[0].grid(alpha=0.3)
    axes[1].plot(
        result.times,
        [item.wet_fraction for item in result.observables],
        marker="o",
        markersize=3,
    )
    axes[1].set(xlabel="Time", ylabel="Wet fraction")
    axes[1].grid(alpha=0.3)
    history_path = directory / "histories.png"
    figure.savefig(history_path, dpi=180)
    plt.close(figure)
    paths.append(history_path)

    figure, axis = plt.subplots(figsize=(6.2, 5.1), constrained_layout=True)
    image = axis.imshow(
        np.fft.fftshift(structure_factor(final_field)),
        origin="lower",
        cmap="magma",
    )
    axis.set(title="Final structure factor", xlabel="shifted kx index", ylabel="shifted ky index")
    figure.colorbar(image, ax=axis)
    structure_path = directory / "structure_factor.png"
    figure.savefig(structure_path, dpi=180)
    plt.close(figure)
    paths.append(structure_path)
    return tuple(paths)
