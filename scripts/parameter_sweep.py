"""Run a deliberately small Cartesian parameter sweep and write a CSV summary."""

from __future__ import annotations

import argparse
import csv
import itertools
import sys
from dataclasses import replace
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY_ROOT / "src"))

from rain_glass.config import load_config, with_dimensional_parameters  # noqa: E402
from rain_glass.io import save_result  # noqa: E402
from rain_glass.solver import run_simulation  # noqa: E402


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--windshield-angle-deg", nargs="+", type=float, required=True)
    parser.add_argument("--vehicle-speed-kmh", nargs="+", type=float, required=True)
    parser.add_argument("--rain-rate", nargs="+", type=float, required=True)
    parser.add_argument("--w0", nargs="+", type=float, required=True)
    parser.add_argument("--sigma-w", nargs="+", type=float, required=True)
    parser.add_argument("--realizations", type=int, default=1)
    parser.add_argument("--output", type=Path, default=Path("outputs/sweep"))
    return parser.parse_args()


def main() -> None:
    arguments = parse_arguments()
    if arguments.realizations < 1:
        raise ValueError("realizations must be at least one")
    baseline = load_config(arguments.config)
    if baseline.dimensional is None:
        raise ValueError("parameter sweeps require a dimensional baseline configuration")
    arguments.output.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, float | int | bool | str]] = []
    combinations = itertools.product(
        arguments.windshield_angle_deg,
        arguments.vehicle_speed_kmh,
        arguments.rain_rate,
        arguments.w0,
        arguments.sigma_w,
        range(arguments.realizations),
    )
    for run_index, (angle, speed, rain_rate, w0, sigma_w, realization) in enumerate(
        combinations
    ):
        run_directory = arguments.output / f"run_{run_index:04d}"
        dimensional = replace(
            baseline.dimensional,
            operating=replace(
                baseline.dimensional.operating,
                windshield_angle_deg=angle,
                vehicle_speed_kmh=speed,
            ),
        )
        config = with_dimensional_parameters(
            replace(
                baseline,
                wetting=replace(baseline.wetting, w0=w0, sigma_w=sigma_w),
                rain=replace(baseline.rain, rate=rain_rate),
                outputs=replace(baseline.outputs, directory=str(run_directory)),
                seed=baseline.seed + run_index,
            ),
            dimensional,
        )
        result = run_simulation(config)
        save_result(result, config)
        final = result.observables[-1]
        rows.append(
            {
                "run": run_index,
                "realization": realization,
                "seed": config.seed,
                "windshield_angle_deg": angle,
                "vehicle_speed_kmh": speed,
                "normal_gravity_coefficient": config.physics.normal_gravity_coefficient,
                "tangential_gravity_coefficient": (
                    config.physics.tangential_gravity_coefficient
                ),
                "air_shear_coefficient": config.physics.air_shear_coefficient,
                "rain_rate": rain_rate,
                "w0": w0,
                "sigma_w": sigma_w,
                "final_mass": float(result.masses[-1]),
                "wet_fraction": final.wet_fraction,
                "cluster_count": final.cluster_count,
                "largest_cluster_fraction": final.largest_cluster_fraction,
                "anisotropy": final.anisotropy,
                "percolates_horizontal": final.percolates_horizontally,
                "percolates_vertical": final.percolates_vertically,
                "rejected_steps": result.rejected_steps,
                "directory": str(run_directory),
            }
        )
    summary_path = arguments.output / "summary.csv"
    with summary_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
