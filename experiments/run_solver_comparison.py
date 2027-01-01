"""Compare explicit and semi-implicit warm-cloud solvers."""

import argparse
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

from parcel_model.run_two_moment_warm_solver import run


TIMESTEPS = [
    0.00625, 0.0125, 0.025, 0.05, 0.1,
    0.25, 0.5, 1, 2, 5, 10, 30, 60, 120, 300,
]

SCHEMES = ["simple_kappa", "lognormal_kohler"]
SOLVERS = ["explicit", "semi_implicit"]

REGIMES = {
    "baseline": (1.0, 100e6),
    "moderate": (0.5, 500e6),
    "fast": (5.0, 50e6),
}

REFERENCE_DT = 0.00625
T_END = 300.0
TOLERANCE = 5.0

GRID = np.linspace(0, T_END, 3001)

VARIABLES = ["Nc_m3", "qc", "qv", "S", "T_K", "RH_percent"]


def simulate(scheme, solver, dt, w, N):

    start = time.perf_counter()

    result = run(
        w=w,
        aerosol_N=N,
        activation_scheme=scheme,
        solver=solver,
        dt=dt,
        t_end=T_END,
        verbose=False,
        return_history=True,
    )

    runtime = time.perf_counter() - start

    return pd.DataFrame(result["history"]), runtime


def interpolate(df, variable):

    return np.interp(
        GRID,
        df["time_s"],
        df[variable],
    )


def nrmse(values, reference):

    denominator = np.sum(reference**2)

    if denominator == 0.0:
        return np.nan

    return 100 * np.sqrt(
        np.sum((values - reference)**2)
        / denominator
    )


def evaluate(df, ref, N, runtime):

    completed = abs(
        df["time_s"].iloc[-1] - T_END
    ) < 1e-8

    finite = np.isfinite(
        df[VARIABLES + ["time_s", "p_Pa"]]
    ).all().all()

    increasing_time = (
        df["time_s"].diff().dropna() > 0
    ).all()

    nc_without_qc = int(
        ((df["Nc_m3"] > 0) & (df["qc"] <= 0)).sum()
    )

    water_error = float(
        df["water_error"].abs().max()
    )

    basic_ok = bool(
        completed
        and finite
        and increasing_time
        and df["T_K"].min() >= 273.15
        and df["p_Pa"].min() > 0
        and df["qc"].min() >= 0
        and df["qv"].min() > 0
        and df["Nc_m3"].min() >= 0
        and df["Nc_m3"].max() <= N * (1 + 1e-12)
        and nc_without_qc == 0
        and water_error <= 1e-12
    )

    out = {
        "completed": completed,
        "basic_ok": basic_ok,
        "end_time_s": df["time_s"].iloc[-1],
        "Nc_without_qc": nc_without_qc,
        "max_water_error": water_error,
        "min_T_K": df["T_K"].min(),
        "max_poststep_S_percent": 100 * df["S"].max(),
        "final_Nc_cm3": df["Nc_m3"].iloc[-1] / 1e6,
        "final_qc_g_kg": 1000 * df["qc"].iloc[-1],
        "runtime_s": runtime,
    }

    for variable in VARIABLES:

        out[f"NRMSE_{variable}_percent"] = (
            nrmse(
                interpolate(df, variable),
                interpolate(ref, variable),
            )
            if completed and finite and increasing_time
            else np.nan
        )

    out["accuracy_ok"] = all(
        out[f"NRMSE_{v}_percent"] <= TOLERANCE
        for v in ["Nc_m3", "qc", "S"]
    )

    out["accepted"] = (
        out["basic_ok"] and out["accuracy_ok"]
    )

    return out


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--regime",
        choices=REGIMES,
        default="baseline",
    )

    args = parser.parse_args()

    w, N = REGIMES[args.regime]

    folder = Path("data/solver_comparison") / (
        args.regime + "_"
        + datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    )

    folder.mkdir(parents=True, exist_ok=False)

    rows = []

    for scheme in SCHEMES:

        print("\nReference:", scheme, flush=True)

        reference, reference_runtime = simulate(
            scheme, "explicit", REFERENCE_DT, w, N
        )

        for solver in SOLVERS:

            for dt in TIMESTEPS:

                print(
                    scheme, solver, dt,
                    flush=True,
                )

                row = {
                    "regime": args.regime,
                    "scheme": scheme,
                    "solver": solver,
                    "dt_s": dt,
                }

                try:

                    if solver == "explicit" and dt == REFERENCE_DT:
                        df = reference
                        runtime = reference_runtime
                    else:
                        df, runtime = simulate(
                            scheme, solver, dt, w, N
                        )

                    row.update(
                        evaluate(df, reference, N, runtime)
                    )

                    row["status"] = (
                        "completed" if row["completed"]
                        else "incomplete"
                    )

                except Exception as exc:

                    row.update({
                        "status": "error",
                        "basic_ok": False,
                        "accuracy_ok": False,
                        "accepted": False,
                        "error": str(exc),
                    })

                rows.append(row)

                pd.DataFrame(rows).to_csv(
                    folder / "solver_comparison_metrics.csv",
                    index=False,
                )

    results = pd.DataFrame(rows)

    columns = [
        "scheme", "solver", "dt_s",
        "NRMSE_Nc_m3_percent",
        "NRMSE_qc_percent",
        "NRMSE_S_percent",
        "basic_ok", "accepted",
    ]

    print("\nFINAL RESULTS")
    print(results[columns].to_string(index=False))

    print("\nLargest accepted tested timestep:")

    print(
        results[results["accepted"]]
        .groupby(["scheme", "solver"])["dt_s"]
        .max()
    )

    print("\nSaved results:", folder)


if __name__ == "__main__":
    main()
