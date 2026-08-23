"""Run one configured rain-glass simulation."""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY_ROOT / "src"))

from rain_glass.config import load_config  # noqa: E402
from rain_glass.io import save_result  # noqa: E402
from rain_glass.solver import run_simulation  # noqa: E402
from rain_glass.visualization import save_figures  # noqa: E402


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True, help="YAML configuration path")
    return parser.parse_args()


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    arguments = parse_arguments()
    config = load_config(arguments.config)
    if config.nondimensional is not None:
        groups = config.nondimensional
        logging.info(
            "Derived scaling: T=%.6g s B_n=%.6g G_t=%.6g A_tau=%.6g "
            "Re_air=%.6g tau_air=%.6g Pa",
            groups.capillary_time_s,
            groups.normal_gravity_coefficient,
            groups.tangential_gravity_coefficient,
            groups.air_shear_coefficient,
            groups.air_reynolds_number,
            groups.air_shear_stress_pa,
        )
    result = run_simulation(config)
    result_path = save_result(result, config)
    figure_paths = save_figures(result, config)
    initial_mass = float(result.masses[0])
    expected_final_mass = initial_mass + result.injected_volume
    mass_residual = float(result.masses[-1] - expected_final_mass)
    logging.info(
        "Run complete: snapshots=%d impacts=%d rejected_steps=%d mass_residual=%.3e",
        len(result.times),
        result.impact_count,
        result.rejected_steps,
        mass_residual,
    )
    logging.info("Saved %s and %d figures", result_path, len(figure_paths))


if __name__ == "__main__":
    main()
