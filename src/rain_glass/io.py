"""Portable simulation output serialization."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from rain_glass.config import SimulationConfig
from rain_glass.solver import SimulationResult


def save_result(
    result: SimulationResult,
    config: SimulationConfig,
    output_directory: str | Path | None = None,
) -> Path:
    """Save fields, diagnostics, observables and parameters to a compressed NPZ."""
    directory = Path(output_directory or config.outputs.directory)
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / "simulation.npz"
    np.savez_compressed(
        path,
        times=result.times,
        fields=result.fields,
        masses=result.masses,
        minima=result.minima,
        maxima=result.maxima,
        wet_fraction=np.array([item.wet_fraction for item in result.observables]),
        cluster_count=np.array([item.cluster_count for item in result.observables]),
        largest_cluster_area=np.array(
            [item.largest_cluster_area for item in result.observables]
        ),
        anisotropy=np.array([item.anisotropy for item in result.observables]),
        rejected_steps=result.rejected_steps,
        impact_count=result.impact_count,
        injected_volume=result.injected_volume,
        wettability=result.wettability,
        parameters=json.dumps(config.to_dict(), sort_keys=True),
    )
    with (directory / "parameters.json").open("w", encoding="utf-8") as stream:
        json.dump(config.to_dict(), stream, indent=2, sort_keys=True)
    return path

