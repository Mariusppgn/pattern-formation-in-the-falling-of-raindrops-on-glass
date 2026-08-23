"""Mesoscopic stochastic thin-film simulation of rain on glass."""

from rain_glass.config import SimulationConfig, load_config
from rain_glass.grid import SpectralGrid
from rain_glass.integrators import SemiImplicitEuler
from rain_glass.scaling import DimensionalParameters, derive_nondimensional_groups

__all__ = [
    "DimensionalParameters",
    "SemiImplicitEuler",
    "SimulationConfig",
    "SpectralGrid",
    "derive_nondimensional_groups",
    "load_config",
]
__version__ = "0.1.0"
