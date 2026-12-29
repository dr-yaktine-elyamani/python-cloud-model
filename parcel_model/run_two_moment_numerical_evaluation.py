
"""
Numerical performance evaluation of the warm-cloud
two-moment parcel model.

Baseline experiment:
    Updraft velocity: 1 m/s
    Aerosol concentration: 100 cm^-3
    Simulation duration: 300 s
    Provisional reference timestep: 0.0125 s

The original microphysics equations remain unchanged.
"""

from pathlib import Path
from datetime import datetime
import math
import time

import pandas as pd
import matplotlib.pyplot as plt

from parcel_model.run_two_moment_warm import run


# Experiment configuration

REFERENCE_DT = 0.0125

DT_VALUES = [
    0.0125,
    0.025,
    0.05,
    0.1,
    0.25,
    0.5,
    1.0,
    2.0,
    5.0,
    10.0,
    30.0,
    60.0,
    120.0,
    300.0,
]

W = 1.0
AEROSOL_N = 100e6
T_END = 300.0

METRICS = [
    "SSmax",
    "qc_final",
    "Nc_final",
    "qv_final",
    "mean_radius_um",
    "T_final_K",
    "activation_time_s",
    "saturation_time_s",
    "time_from_saturation_to_activation_s",
    "time_of_SSmax_s",
]


def relative_error(value, reference):
    """Absolute relative difference in percent."""

    if value is None or reference is None:
        return float("nan")

    if not math.isfinite(value):
        return float("nan")

    if not math.isfinite(reference):
        return float("nan")

    if reference == 0.0:
        return float("nan")

    return 100.0 * abs(value - reference) / abs(reference)


def run_case(dt):
    """Run one timestep experiment."""

    start = time.perf_counter()

    try:
        result = run(
            w=W,
            aerosol_N=AEROSOL_N,
            aerosol_radius=0.05e-6,
            aerosol_kappa=0.3,
            aerosol_sigma=1.4,
            activation_scheme="simple_kappa",
            dt=dt,
            t_end=T_END,
            verbose=False,
        )

        result["runtime_s"] = time.perf_counter() - start

        required = [
            "SSmax",
            "qc_final",
            "qv_final",
            "Nc_final",
            "T_final_K",
            "p_final_Pa",
            "water_error",
            "simulation_time_s",
        ]

        finite = all(
            result.get(key) is not None
            and math.isfinite(result[key])
            for key in required
        )

        if not finite:
            result["status"] = "non_finite_result"

        elif (
            result["qc_final"] < 0
            or result["qv_final"] < 0
            or result["Nc_final"] < 0
            or result["Nc_final"] > AEROSOL_N
            or result["T_final_K"] <= 0
            or result["p_final_Pa"] <= 0
        ):
            result["status"] = "invalid_final_state"

        elif not math.isclose(
            result["simulation_time_s"],
            T_END,
            rel_tol=0.0,
            abs_tol=1e-6,
        ):
            result["status"] = "incomplete"

        elif result["T_final_K"] <= 273.15:
            result["status"] = "outside_warm_cloud_range"

        else:
            result["status"] = "completed"

        return result

    except Exception as exc:
        return {
            "dt_s": dt,
            "status": "failed",
            "failure_reason": str(exc),
            "runtime_s": time.perf_counter() - start,
        }


def main():

    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")

    output_dir = (
        Path("data")
        / "numerical_evaluation"
        / f"baseline_{timestamp}"
    )

    output_dir.mkdir(parents=True, exist_ok=False)

    print("Running provisional reference solution...")

    reference = run_case(REFERENCE_DT)

    if reference["status"] != "completed":
        pd.DataFrame([reference]).to_csv(
            output_dir / "reference_failure.csv",
            index=False,
        )
        raise RuntimeError("Reference simulation failed.")

    results = []

    for dt in DT_VALUES:

        print(f"Testing dt = {dt} s")

        if dt == REFERENCE_DT:
            result = reference.copy()
        else:
            result = run_case(dt)

        if result["status"] == "completed":

            for metric in METRICS:

                result[f"error_{metric}_percent"] = (
                    relative_error(
                        result.get(metric),
                        reference.get(metric),
                    )
                )

            result["absolute_water_error"] = abs(
                result["water_error"]
            )

            for metric in [
                "activation_time_s",
                "saturation_time_s",
                "time_from_saturation_to_activation_s",
                "time_of_SSmax_s",
            ]:
                value = result.get(metric)
                ref_value = reference.get(metric)

                result[f"absolute_error_{metric}"] = (
                    abs(value - ref_value)
                    if value is not None
                    and ref_value is not None
                    else float("nan")
                )

        results.append(result)

        print(f"Status: {result['status']}")

        # Save progress after each experiment.
        pd.DataFrame(results).to_csv(
            output_dir / "numerical_evaluation.csv",
            index=False,
        )

    df = pd.DataFrame(results)

    valid = df[
        (df["status"] == "completed")
        & (df["dt_s"] != REFERENCE_DT)
    ]

    plots = {
        "SSmax": "Maximum supersaturation",
        "qc_final": "Final cloud water",
        "Nc_final": "Final droplet number",
        "activation_time_s": "Activation time",
    }

    for metric, label in plots.items():

        column = f"error_{metric}_percent"

        plt.figure(figsize=(9, 6))

        plt.plot(
            valid["dt_s"],
            valid[column],
            marker="o",
            linewidth=2,
        )

        plt.xscale("log")
        plt.xlabel("Timestep (s)")
        plt.ylabel("Absolute relative difference (%)")
        plt.title(f"Timestep sensitivity: {label}")
        plt.grid(True, which="both", alpha=0.3)
        plt.tight_layout()

        plt.savefig(
            output_dir / f"error_{metric}.png",
            dpi=300,
        )

        plt.close()

    print("\nNumerical evaluation completed.")

    print(
        df[
            [
                "dt_s",
                "status",
                "error_SSmax_percent",
                "error_qc_final_percent",
                "error_Nc_final_percent",
                "error_activation_time_s_percent",
            ]
        ].to_string(index=False)
    )

    print(f"\nResults saved in: {output_dir}")


if __name__ == "__main__":
    main()
