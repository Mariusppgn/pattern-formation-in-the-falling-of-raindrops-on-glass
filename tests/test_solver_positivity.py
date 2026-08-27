from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

import rain_glass.solver as solver_module
from rain_glass.config import SimulationConfig


class _PrescribedIntegrator:
    def __init__(self, *_args: object, **_kwargs: object) -> None:
        pass

    def step(self, h: np.ndarray, _dt: float) -> np.ndarray:
        updated = np.array(h, copy=True)
        updated[0, 0] = 0.5 * SimulationConfig().film.delta
        return updated


def test_precursor_is_not_treated_as_a_hard_positivity_floor(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    base = SimulationConfig()
    config = replace(
        base,
        grid=replace(base.grid, nx=8, ny=8),
        time=replace(base.time, dt=1.0e-3, t_final=1.0e-3, snapshot_interval=1.0e-3),
        rain=replace(base.rain, rate=0.0),
    )
    monkeypatch.setattr(solver_module, "SemiImplicitEuler", _PrescribedIntegrator)
    result = solver_module.run_simulation(config)
    assert result.rejected_steps == 0
    assert result.minima[-1] == 0.5 * config.film.delta
