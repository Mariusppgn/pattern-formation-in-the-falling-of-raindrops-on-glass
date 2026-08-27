"""Typed configuration and YAML loading for rain-glass simulations."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field, replace
from math import hypot
from pathlib import Path
from typing import Any, Literal, cast

import yaml

from rain_glass.scaling import (
    AerodynamicModel,
    AirProperties,
    DimensionalParameters,
    NondimensionalGroups,
    OperatingConditions,
    ReferenceScales,
    WaterProperties,
    derive_nondimensional_groups,
)

Vector2 = tuple[float, float]


@dataclass(frozen=True)
class GridConfig:
    nx: int = 128
    ny: int = 128
    lx: float = 20.0
    ly: float = 20.0


@dataclass(frozen=True)
class TimeConfig:
    dt: float = 2.0e-4
    t_final: float = 2.0e-2
    snapshot_interval: float = 2.0e-3
    min_dt: float = 1.0e-8
    positivity_tolerance: float = 1.0e-6


@dataclass(frozen=True)
class FilmConfig:
    delta: float = 0.1
    initial_height: float = 0.12
    h_reference: float = 0.12


@dataclass(frozen=True)
class PhysicsConfig:
    normal_gravity_coefficient: float = 0.0
    tangential_gravity_coefficient: float = 0.0
    gravity_direction: Vector2 = (0.0, -1.0)
    air_shear_coefficient: float = 0.0
    air_direction: Vector2 = (1.0, 0.0)
    evaporation_rate: float = 0.0


@dataclass(frozen=True)
class WettingConfig:
    w0: float = 0.002
    sigma_w: float = 0.0
    correlation_length: float = 1.0


@dataclass(frozen=True)
class VolumeDistributionConfig:
    kind: Literal["constant", "lognormal", "custom"] = "constant"
    value: float = 0.08
    mean: float = -2.8
    sigma: float = 0.25
    values: tuple[float, ...] = ()
    probabilities: tuple[float, ...] = ()


@dataclass(frozen=True)
class RainConfig:
    rate: float = 0.0
    efficiency: float = 1.0
    kernel_width: float = 0.28
    footprint_aspect_ratio: float = 1.0
    footprint_direction: Vector2 = (0.0, -1.0)
    distribution: VolumeDistributionConfig = field(default_factory=VolumeDistributionConfig)


@dataclass(frozen=True)
class NumericsConfig:
    dealiasing: bool = True


@dataclass(frozen=True)
class OutputConfig:
    directory: str = "outputs/baseline"


@dataclass(frozen=True)
class SimulationConfig:
    grid: GridConfig = field(default_factory=GridConfig)
    time: TimeConfig = field(default_factory=TimeConfig)
    film: FilmConfig = field(default_factory=FilmConfig)
    physics: PhysicsConfig = field(default_factory=PhysicsConfig)
    wetting: WettingConfig = field(default_factory=WettingConfig)
    rain: RainConfig = field(default_factory=RainConfig)
    numerics: NumericsConfig = field(default_factory=NumericsConfig)
    outputs: OutputConfig = field(default_factory=OutputConfig)
    dimensional: DimensionalParameters | None = None
    nondimensional: NondimensionalGroups | None = None
    seed: int = 0

    def validate(self) -> None:
        """Reject configurations that violate numerical or physical preconditions."""
        if min(self.grid.nx, self.grid.ny) < 4:
            raise ValueError("nx and ny must both be at least 4")
        if min(self.grid.lx, self.grid.ly) <= 0.0:
            raise ValueError("domain lengths must be positive")
        if self.film.delta <= 0.0:
            raise ValueError("precursor thickness delta must be positive")
        if self.film.initial_height < self.film.delta:
            raise ValueError("initial_height must be greater than or equal to delta")
        if self.film.h_reference <= 0.0:
            raise ValueError("h_reference must be positive")
        if self.time.dt <= 0.0 or self.time.t_final < 0.0:
            raise ValueError("dt must be positive and t_final non-negative")
        if self.time.min_dt <= 0.0 or self.time.min_dt > self.time.dt:
            raise ValueError("min_dt must be positive and no larger than dt")
        if not 0.0 < self.time.positivity_tolerance < 1.0:
            raise ValueError("positivity_tolerance must lie strictly between 0 and 1")
        if self.time.snapshot_interval <= 0.0:
            raise ValueError("snapshot_interval must be positive")
        if self.rain.rate < 0.0 or not 0.0 <= self.rain.efficiency <= 1.0:
            raise ValueError("rain rate must be non-negative and efficiency must lie in [0, 1]")
        if self.rain.kernel_width <= 0.0:
            raise ValueError("rain kernel_width must be positive")
        if self.rain.footprint_aspect_ratio < 1.0:
            raise ValueError("rain footprint_aspect_ratio must be at least 1")
        if hypot(*self.rain.footprint_direction) == 0.0:
            raise ValueError("rain footprint_direction cannot be zero")
        distribution = self.rain.distribution
        if distribution.kind == "constant" and distribution.value < 0.0:
            raise ValueError("constant rain volume must be non-negative")
        if distribution.kind == "lognormal" and distribution.sigma < 0.0:
            raise ValueError("lognormal sigma must be non-negative")
        if distribution.kind == "custom":
            if not distribution.values:
                raise ValueError("custom volume distribution requires values")
            if any(value < 0.0 for value in distribution.values):
                raise ValueError("custom volume values must be non-negative")
            if distribution.probabilities:
                if len(distribution.probabilities) != len(distribution.values):
                    raise ValueError("custom probabilities must match custom values")
                if any(probability < 0.0 for probability in distribution.probabilities):
                    raise ValueError("custom probabilities must be non-negative")
                if sum(distribution.probabilities) <= 0.0:
                    raise ValueError("custom probabilities must have a positive sum")
        if self.wetting.sigma_w < 0.0 or self.wetting.correlation_length <= 0.0:
            raise ValueError("wetting sigma must be non-negative and correlation length positive")
        coefficients = (
            self.physics.normal_gravity_coefficient,
            self.physics.tangential_gravity_coefficient,
            self.physics.air_shear_coefficient,
        )
        if any(coefficient < 0.0 for coefficient in coefficients):
            raise ValueError("derived forcing coefficients must be non-negative")
        if (self.dimensional is None) != (self.nondimensional is None):
            raise ValueError("dimensional inputs and nondimensional diagnostics must be paired")

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-serializable nested dictionary."""
        return asdict(self)


def _vector2(value: Any, name: str) -> Vector2:
    if not isinstance(value, (list, tuple)) or len(value) != 2:
        raise ValueError(f"{name} must contain exactly two components")
    return (float(value[0]), float(value[1]))


def _load_dimensional_parameters(raw: dict[str, Any]) -> DimensionalParameters:
    aerodynamic_raw = dict(raw.get("aerodynamic", {}))
    return DimensionalParameters(
        reference=ReferenceScales(**raw.get("reference", {})),
        water=WaterProperties(**raw.get("water", {})),
        air=AirProperties(**raw.get("air", {})),
        operating=OperatingConditions(**raw.get("operating", {})),
        aerodynamic=AerodynamicModel(**aerodynamic_raw),
    )


def with_dimensional_parameters(
    config: SimulationConfig,
    dimensional: DimensionalParameters,
) -> SimulationConfig:
    """Replace dimensional inputs and consistently recompute all forcing coefficients."""
    groups = derive_nondimensional_groups(dimensional)
    physics = replace(
        config.physics,
        normal_gravity_coefficient=groups.normal_gravity_coefficient,
        tangential_gravity_coefficient=groups.tangential_gravity_coefficient,
        air_shear_coefficient=groups.air_shear_coefficient,
    )
    updated = replace(
        config,
        physics=physics,
        dimensional=dimensional,
        nondimensional=groups,
    )
    updated.validate()
    return updated


def load_config(path: str | Path) -> SimulationConfig:
    """Load and validate a :class:`SimulationConfig` from YAML."""
    with Path(path).open(encoding="utf-8") as stream:
        raw = yaml.safe_load(stream) or {}
    if not isinstance(raw, dict):
        raise ValueError("the YAML root must be a mapping")

    physics_raw = dict(raw.get("physics", {}))
    legacy_coefficients = {"b_normal", "g_gravity", "a_air"} & physics_raw.keys()
    if legacy_coefficients:
        raise ValueError(
            "legacy manual coefficients are no longer accepted: "
            + ", ".join(sorted(legacy_coefficients))
            + "; define dimensional inputs instead"
        )
    if "gravity_direction" in physics_raw:
        physics_raw["gravity_direction"] = _vector2(
            physics_raw["gravity_direction"], "gravity_direction"
        )
    if "air_direction" in physics_raw:
        physics_raw["air_direction"] = _vector2(physics_raw["air_direction"], "air_direction")

    rain_raw = dict(raw.get("rain", {}))
    distribution_raw = dict(rain_raw.pop("distribution", {}))
    if "footprint_direction" in rain_raw:
        rain_raw["footprint_direction"] = _vector2(
            rain_raw["footprint_direction"], "rain footprint_direction"
        )
    if "kind" in distribution_raw:
        distribution_raw["kind"] = cast(
            Literal["constant", "lognormal", "custom"], distribution_raw["kind"]
        )
    for key in ("values", "probabilities"):
        if key in distribution_raw:
            distribution_raw[key] = tuple(float(item) for item in distribution_raw[key])
    rain_raw["distribution"] = VolumeDistributionConfig(**distribution_raw)

    dimensional_raw = raw.get("dimensional")
    dimensional = None
    groups = None
    if dimensional_raw is not None:
        if not isinstance(dimensional_raw, dict):
            raise ValueError("dimensional must be a mapping")
        dimensional = _load_dimensional_parameters(dimensional_raw)
        groups = derive_nondimensional_groups(dimensional)
        physics_raw.update(
            normal_gravity_coefficient=groups.normal_gravity_coefficient,
            tangential_gravity_coefficient=groups.tangential_gravity_coefficient,
            air_shear_coefficient=groups.air_shear_coefficient,
        )

    config = SimulationConfig(
        grid=GridConfig(**raw.get("grid", {})),
        time=TimeConfig(**raw.get("time", {})),
        film=FilmConfig(**raw.get("film", {})),
        physics=PhysicsConfig(**physics_raw),
        wetting=WettingConfig(**raw.get("wetting", {})),
        rain=RainConfig(**rain_raw),
        numerics=NumericsConfig(**raw.get("numerics", {})),
        outputs=OutputConfig(**raw.get("outputs", {})),
        dimensional=dimensional,
        nondimensional=groups,
        seed=int(raw.get("seed", 0)),
    )
    config.validate()
    return config
