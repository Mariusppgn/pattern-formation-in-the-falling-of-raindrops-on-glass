"""Simulation driver with positivity-aware step rejection."""

from __future__ import annotations

import logging
from dataclasses import dataclass

import numpy as np

from rain_glass.config import SimulationConfig
from rain_glass.disorder import wettability_field
from rain_glass.grid import FloatArray, SpectralGrid
from rain_glass.integrators import SemiImplicitEuler
from rain_glass.observables import SnapshotObservables, measure_snapshot
from rain_glass.rain import apply_stochastic_rain

LOGGER = logging.getLogger(__name__)


class SimulationInstability(RuntimeError):
    """Raised when positivity cannot be recovered above the configured minimum time step."""


@dataclass(frozen=True)
class SimulationResult:
    times: FloatArray
    fields: FloatArray
    masses: FloatArray
    minima: FloatArray
    maxima: FloatArray
    observables: tuple[SnapshotObservables, ...]
    rejected_steps: int
    impact_count: int
    injected_volume: float
    wettability: FloatArray


def _diagnostic_message(
    time: float,
    dt: float,
    h: FloatArray,
    grid: SpectralGrid,
    initial_mass: float,
) -> str:
    mass = grid.integrate(h)
    return (
        f"time={time:.8g}, dt={dt:.8g}, min(h)={np.min(h):.8g}, "
        f"max(h)={np.max(h):.8g}, mass={mass:.12g}, "
        f"mass_change={mass - initial_mass:.6e}"
    )


def run_simulation(
    config: SimulationConfig,
    initial_field: FloatArray | None = None,
    wet_threshold: float | None = None,
) -> SimulationResult:
    """Run one reproducible simulation and return snapshots plus diagnostics."""
    config.validate()
    grid = SpectralGrid.from_config(config.grid)
    seed_sequence = np.random.SeedSequence(config.seed)
    disorder_seed, rain_seed = seed_sequence.spawn(2)
    disorder_rng = np.random.default_rng(disorder_seed)
    rain_rng = np.random.default_rng(rain_seed)
    wettability = wettability_field(
        grid,
        config.wetting.w0,
        config.wetting.sigma_w,
        config.wetting.correlation_length,
        disorder_rng,
    )
    if initial_field is None:
        h = np.full(grid.shape, config.film.initial_height, dtype=float)
    else:
        if initial_field.shape != grid.shape:
            raise ValueError(f"initial field must have shape {grid.shape}")
        h = np.asarray(initial_field, dtype=float).copy()
    if float(np.min(h)) < config.film.delta:
        raise ValueError("initial field must satisfy h >= delta")

    integrator = SemiImplicitEuler(grid, config, wettability)
    threshold = wet_threshold if wet_threshold is not None else 0.25 * config.film.delta
    time = 0.0
    next_snapshot = config.time.snapshot_interval
    current_dt = config.time.dt
    initial_mass = grid.integrate(h)
    rejected_steps = 0
    impact_count = 0
    injected_volume = 0.0

    times = [time]
    fields = [h.copy()]
    masses = [initial_mass]
    minima = [float(np.min(h))]
    maxima = [float(np.max(h))]
    measured = [measure_snapshot(h, grid, config.film.delta, threshold)]

    while time < config.time.t_final - 10.0 * np.finfo(float).eps:
        step_dt = min(current_dt, config.time.t_final - time)
        candidate = integrator.step(h, step_dt)
        # The Derjaguin pressure is defined for every strictly positive thickness.  The
        # precursor ``delta`` is an equilibrium scale, not a hard lower obstacle: a moving
        # contact region may transiently become thinner than delta.  Reject only when the
        # numerical solution approaches zero by the configured fraction of delta.
        lower_bound = config.film.delta * config.time.positivity_tolerance
        if not np.all(np.isfinite(candidate)) or float(np.min(candidate)) < lower_bound:
            rejected_steps += 1
            current_dt = 0.5 * step_dt
            LOGGER.warning(
                "Rejected non-positive or non-finite step: %s",
                _diagnostic_message(time, step_dt, candidate, grid, initial_mass),
            )
            if current_dt < config.time.min_dt:
                raise SimulationInstability(
                    "minimum time step reached after positivity rejection: "
                    + _diagnostic_message(time, step_dt, candidate, grid, initial_mass)
                )
            continue

        rain_step = apply_stochastic_rain(candidate, grid, config.rain, step_dt, rain_rng)
        h = rain_step.field
        impact_count += rain_step.impact_count
        injected_volume += rain_step.injected_volume
        time += step_dt
        current_dt = min(config.time.dt, current_dt * 1.1)

        if time + 10.0 * np.finfo(float).eps >= next_snapshot or time >= config.time.t_final:
            times.append(time)
            fields.append(h.copy())
            masses.append(grid.integrate(h))
            minima.append(float(np.min(h)))
            maxima.append(float(np.max(h)))
            measured.append(measure_snapshot(h, grid, config.film.delta, threshold))
            while next_snapshot <= time + 10.0 * np.finfo(float).eps:
                next_snapshot += config.time.snapshot_interval

    return SimulationResult(
        times=np.asarray(times),
        fields=np.asarray(fields),
        masses=np.asarray(masses),
        minima=np.asarray(minima),
        maxima=np.asarray(maxima),
        observables=tuple(measured),
        rejected_steps=rejected_steps,
        impact_count=impact_count,
        injected_volume=injected_volume,
        wettability=wettability,
    )
