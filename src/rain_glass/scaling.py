"""Dimensional reference data and thin-film nondimensionalization."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

import numpy as np

SkinFrictionModel = Literal[
    "white_christoph_turbulent",
    "one_fifth_power_turbulent",
    "laminar_flat_plate",
]


@dataclass(frozen=True)
class ReferenceScales:
    """Long-wave height and lateral scales in SI units."""

    film_thickness_m: float = 100.0e-6
    lateral_length_m: float = 1.0e-3


@dataclass(frozen=True)
class WaterProperties:
    """Liquid-water properties at the configured reference temperature."""

    temperature_c: float = 20.0
    density_kg_m3: float = 998.2
    dynamic_viscosity_pa_s: float = 1.0019e-3
    surface_tension_n_m: float = 0.07274


@dataclass(frozen=True)
class AirProperties:
    """Dry-air properties at the configured reference temperature and pressure."""

    temperature_c: float = 20.0
    density_kg_m3: float = 1.204
    dynamic_viscosity_pa_s: float = 1.8225e-5


@dataclass(frozen=True)
class OperatingConditions:
    """Vehicle and windshield operating point."""

    gravity_m_s2: float = 9.81
    windshield_angle_deg: float = 45.0
    vehicle_speed_kmh: float = 100.0
    boundary_layer_length_m: float = 1.0
    project_vehicle_speed_onto_glass: bool = True


@dataclass(frozen=True)
class AerodynamicModel:
    """Reduced wall-shear closure used instead of solving the airflow."""

    skin_friction_model: SkinFrictionModel = "white_christoph_turbulent"
    skin_friction_coefficient_override: float | None = None


@dataclass(frozen=True)
class DimensionalParameters:
    """All dimensional inputs needed to derive the reduced forcing coefficients."""

    reference: ReferenceScales = field(default_factory=ReferenceScales)
    water: WaterProperties = field(default_factory=WaterProperties)
    air: AirProperties = field(default_factory=AirProperties)
    operating: OperatingConditions = field(default_factory=OperatingConditions)
    aerodynamic: AerodynamicModel = field(default_factory=AerodynamicModel)


@dataclass(frozen=True)
class NondimensionalGroups:
    """Derived scales and coefficients used by the dimensionless PDE."""

    aspect_ratio: float
    capillary_time_s: float
    vehicle_speed_m_s: float
    tangential_air_speed_m_s: float
    air_reynolds_number: float
    skin_friction_coefficient: float
    air_shear_stress_pa: float
    normal_gravity_coefficient: float
    tangential_gravity_coefficient: float
    air_shear_coefficient: float


def _validate_dimensional_parameters(parameters: DimensionalParameters) -> None:
    positive_values = {
        "film_thickness_m": parameters.reference.film_thickness_m,
        "lateral_length_m": parameters.reference.lateral_length_m,
        "water density": parameters.water.density_kg_m3,
        "water viscosity": parameters.water.dynamic_viscosity_pa_s,
        "surface tension": parameters.water.surface_tension_n_m,
        "air density": parameters.air.density_kg_m3,
        "air viscosity": parameters.air.dynamic_viscosity_pa_s,
        "gravity": parameters.operating.gravity_m_s2,
        "boundary_layer_length_m": parameters.operating.boundary_layer_length_m,
    }
    invalid = [name for name, value in positive_values.items() if value <= 0.0]
    if invalid:
        raise ValueError(f"dimensional parameters must be positive: {', '.join(invalid)}")
    if not 0.0 <= parameters.operating.windshield_angle_deg <= 90.0:
        raise ValueError("windshield_angle_deg must lie in [0, 90]")
    if parameters.operating.vehicle_speed_kmh < 0.0:
        raise ValueError("vehicle_speed_kmh must be non-negative")
    override = parameters.aerodynamic.skin_friction_coefficient_override
    if override is not None and override < 0.0:
        raise ValueError("skin_friction_coefficient_override must be non-negative")


def skin_friction_coefficient(
    reynolds_number: float,
    model: SkinFrictionModel,
) -> float:
    """Return a smooth-flat-plate skin-friction coefficient.

    Turbulent closures are rejected below ``Re_x = 5e5`` because transition and the
    windshield pressure gradient are then too important to hide behind the correlation.
    """
    if reynolds_number < 0.0:
        raise ValueError("reynolds_number must be non-negative")
    if reynolds_number == 0.0:
        return 0.0
    if model == "laminar_flat_plate":
        return float(0.664 / np.sqrt(reynolds_number))
    if reynolds_number < 5.0e5:
        raise ValueError(
            f"{model} requires Re_x >= 5e5; provide a laminar model or an override"
        )
    if model == "one_fifth_power_turbulent":
        return float(0.0577 / reynolds_number**0.2)
    if model == "white_christoph_turbulent":
        return float(0.42 / np.log(0.056 * reynolds_number) ** 2)
    raise ValueError(f"unsupported skin-friction model: {model}")


def derive_nondimensional_groups(parameters: DimensionalParameters) -> NondimensionalGroups:
    r"""Derive the coefficients for the capillary-scaled long-wave equation.

    The reference time is ``T = 3 mu L^4 / (gamma H^3)``. The returned forcing
    coefficients multiply the same terms as the historical ``B``, ``G`` and ``A`` values,
    but are named explicitly to prevent dimensional and dimensionless inputs from mixing.
    """
    _validate_dimensional_parameters(parameters)
    height = parameters.reference.film_thickness_m
    length = parameters.reference.lateral_length_m
    water = parameters.water
    air = parameters.air
    operating = parameters.operating

    angle = np.deg2rad(operating.windshield_angle_deg)
    vehicle_speed = operating.vehicle_speed_kmh / 3.6
    tangential_speed = vehicle_speed
    if operating.project_vehicle_speed_onto_glass:
        tangential_speed *= float(np.cos(angle))

    reynolds_number = (
        air.density_kg_m3
        * tangential_speed
        * operating.boundary_layer_length_m
        / air.dynamic_viscosity_pa_s
    )
    override = parameters.aerodynamic.skin_friction_coefficient_override
    friction = (
        override
        if override is not None
        else skin_friction_coefficient(
            reynolds_number, parameters.aerodynamic.skin_friction_model
        )
    )
    shear_stress = 0.5 * air.density_kg_m3 * tangential_speed**2 * friction

    capillary_time = (
        3.0
        * water.dynamic_viscosity_pa_s
        * length**4
        / (water.surface_tension_n_m * height**3)
    )
    normal_gravity = (
        water.density_kg_m3
        * operating.gravity_m_s2
        * float(np.cos(angle))
        * length**2
        / water.surface_tension_n_m
    )
    tangential_gravity = (
        water.density_kg_m3
        * operating.gravity_m_s2
        * float(np.sin(angle))
        * length**3
        / (water.surface_tension_n_m * height)
    )
    air_shear = (
        3.0
        * shear_stress
        * length**3
        / (2.0 * water.surface_tension_n_m * height**2)
    )
    return NondimensionalGroups(
        aspect_ratio=height / length,
        capillary_time_s=capillary_time,
        vehicle_speed_m_s=vehicle_speed,
        tangential_air_speed_m_s=tangential_speed,
        air_reynolds_number=reynolds_number,
        skin_friction_coefficient=float(friction),
        air_shear_stress_pa=shear_stress,
        normal_gravity_coefficient=normal_gravity,
        tangential_gravity_coefficient=tangential_gravity,
        air_shear_coefficient=air_shear,
    )
