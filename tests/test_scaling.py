from __future__ import annotations

import json
from pathlib import Path

import pytest

from rain_glass.config import load_config
from rain_glass.scaling import DimensionalParameters, derive_nondimensional_groups


def test_reference_vehicle_case_derives_expected_coefficients() -> None:
    groups = derive_nondimensional_groups(DimensionalParameters())
    assert groups.aspect_ratio == pytest.approx(0.1)
    assert groups.capillary_time_s == pytest.approx(0.0413211438, rel=1.0e-9)
    assert groups.vehicle_speed_m_s == pytest.approx(27.7777778, rel=1.0e-9)
    assert groups.tangential_air_speed_m_s == pytest.approx(19.6418550, rel=1.0e-8)
    assert groups.air_reynolds_number == pytest.approx(1.29760184e6, rel=1.0e-8)
    assert groups.skin_friction_coefficient == pytest.approx(0.00335202925, rel=1.0e-8)
    assert groups.air_shear_stress_pa == pytest.approx(0.778519140, rel=1.0e-8)
    assert groups.normal_gravity_coefficient == pytest.approx(0.0951915237, rel=1.0e-8)
    assert groups.tangential_gravity_coefficient == pytest.approx(0.951915237, rel=1.0e-8)
    assert groups.air_shear_coefficient == pytest.approx(1.60541478, rel=1.0e-8)


def test_baseline_loads_coefficients_from_dimensional_inputs() -> None:
    repository_root = Path(__file__).resolve().parents[1]
    config = load_config(repository_root / "configs" / "baseline.yaml")
    assert config.dimensional is not None
    assert config.nondimensional is not None
    assert config.physics.normal_gravity_coefficient == pytest.approx(
        config.nondimensional.normal_gravity_coefficient
    )
    assert config.physics.tangential_gravity_coefficient == pytest.approx(
        config.nondimensional.tangential_gravity_coefficient
    )
    assert config.physics.air_shear_coefficient == pytest.approx(
        config.nondimensional.air_shear_coefficient
    )
    json.dumps(config.to_dict())
