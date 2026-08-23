"""Periodic Cartesian grid and Fourier wave numbers."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from numpy.typing import NDArray

from rain_glass.config import GridConfig

FloatArray = NDArray[np.float64]


@dataclass(frozen=True)
class SpectralGrid:
    """Uniform 2D periodic grid using the array convention ``(y, x)``."""

    nx: int
    ny: int
    lx: float
    ly: float
    dx: float = field(init=False)
    dy: float = field(init=False)
    x: FloatArray = field(init=False, repr=False)
    y: FloatArray = field(init=False, repr=False)
    x_mesh: FloatArray = field(init=False, repr=False)
    y_mesh: FloatArray = field(init=False, repr=False)
    kx: FloatArray = field(init=False, repr=False)
    ky: FloatArray = field(init=False, repr=False)
    k_squared: FloatArray = field(init=False, repr=False)
    k_fourth: FloatArray = field(init=False, repr=False)
    dealias_mask: NDArray[np.bool_] = field(init=False, repr=False)

    def __post_init__(self) -> None:
        if min(self.nx, self.ny) < 4 or min(self.lx, self.ly) <= 0.0:
            raise ValueError("grid sizes must be >= 4 and domain lengths must be positive")
        dx = self.lx / self.nx
        dy = self.ly / self.ny
        x = np.arange(self.nx, dtype=float) * dx
        y = np.arange(self.ny, dtype=float) * dy
        x_mesh, y_mesh = np.meshgrid(x, y, indexing="xy")

        kx_1d = 2.0 * np.pi * np.fft.fftfreq(self.nx, d=dx)
        ky_1d = 2.0 * np.pi * np.fft.fftfreq(self.ny, d=dy)
        kx, ky = np.meshgrid(kx_1d, ky_1d, indexing="xy")
        k_squared = kx**2 + ky**2

        mode_x = np.abs(np.fft.fftfreq(self.nx) * self.nx)
        mode_y = np.abs(np.fft.fftfreq(self.ny) * self.ny)
        modes_x, modes_y = np.meshgrid(mode_x, mode_y, indexing="xy")
        mask = (modes_x <= self.nx / 3.0) & (modes_y <= self.ny / 3.0)

        object.__setattr__(self, "dx", dx)
        object.__setattr__(self, "dy", dy)
        object.__setattr__(self, "x", x)
        object.__setattr__(self, "y", y)
        object.__setattr__(self, "x_mesh", x_mesh)
        object.__setattr__(self, "y_mesh", y_mesh)
        object.__setattr__(self, "kx", kx)
        object.__setattr__(self, "ky", ky)
        object.__setattr__(self, "k_squared", k_squared)
        object.__setattr__(self, "k_fourth", k_squared**2)
        object.__setattr__(self, "dealias_mask", mask)

    @classmethod
    def from_config(cls, config: GridConfig) -> SpectralGrid:
        return cls(nx=config.nx, ny=config.ny, lx=config.lx, ly=config.ly)

    @property
    def shape(self) -> tuple[int, int]:
        return (self.ny, self.nx)

    @property
    def cell_area(self) -> float:
        return self.dx * self.dy

    @property
    def domain_area(self) -> float:
        return self.lx * self.ly

    def integrate(self, field: FloatArray) -> float:
        """Return the periodic rectangle-rule integral, exact for Fourier modes."""
        if field.shape != self.shape:
            raise ValueError(f"expected field shape {self.shape}, got {field.shape}")
        return float(np.sum(field) * self.cell_area)

