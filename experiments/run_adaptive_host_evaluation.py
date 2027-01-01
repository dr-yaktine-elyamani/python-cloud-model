import numpy as np
import pandas as pd

from pathlib import Path
from datetime import datetime
from time import perf_counter
from statistics import median
import argparse

from parcel_model.run_two_moment_warm_solver import run as reference
from parcel_model.run_two_moment_warm_step_kernel import run as fixed
from parcel_model.run_two_moment_warm_adaptive import run as adaptive

grid = np.linspace(0, 300, 3001)
rows = []

parser = argparse.ArgumentParser()
parser.add_argument(
    "--copy-strategy",
    choices=["deepcopy", "lightweight"],
    default="deepcopy",
)
args = parser.parse_args()


def repeated(run, **kwargs):

    timings = []

    for _ in range(5):
        start = perf_counter()
        result = run(**kwargs)
        timings.append(perf_counter()-start)

    return result, median(timings)


def nrmse(history, ref, variable):

    def sample(h):

        return np.interp(
            grid,
            [r["time_s"] for r in h],
            [r[variable] for r in h],
        )

    x = sample(history)
    y = sample(ref)

    return 100*np.sqrt(
        np.sum((x-y)**2)/np.sum(y**2)
    )


for case, w, N in [
    ("Baseline", 1.0, 100e6),
    ("Moderate", 0.5, 500e6),
    ("Fast", 5.0, 50e6),
]:

    for scheme in ["simple_kappa", "lognormal_kohler"]:

        params = dict(
            w=w,
            aerosol_N=N,
            activation_scheme=scheme,
            t_end=300.0,
            verbose=False,
            return_history=True,
        )

        ref = reference(
            dt=0.00625,
            solver="explicit",
            **params,
        )["history"]

        for host_dt in [60, 120, 300]:

            f, fixed_time = repeated(
                fixed,
                dt=host_dt,
                max_substep=0.25,
                solver="semi_implicit",
                **params,
            )

            a, adaptive_time = repeated(
                adaptive,
                dt=host_dt,
                solver="semi_implicit",
                adaptive_rtol=0.03,
                qv_error_scale="state",
                copy_strategy=args.copy_strategy,
                min_trial_dt=0.00001,
                max_trial_dt=10.0,
                initial_trial_dt=0.5,
                **params,
            )

            h = a["history"]
            df = pd.DataFrame(h)

            boundaries = [
                r["time_s"] for r in h
                if r["host_boundary"]
            ]

            expected = list(range(0, 300, host_dt)) + [300]

            basic_ok = (
                a["simulation_time_s"] == 300.0
                and boundaries == expected
                and (np.diff(df["time_s"]) > 0).all()
                and np.isfinite(
                    df[["T_K","p_Pa","S","Nc_m3","qc","qv"]]
                ).all().all()
                and (df["T_K"] >= 273.15).all()
                and (df["p_Pa"] > 0).all()
                and (df["qv"] > 0).all()
                and (df["qc"] >= 0).all()
                and (df["Nc_m3"] >= 0).all()
                and (df["Nc_m3"] <= N*(1+1e-12)).all()
                and not ((df["Nc_m3"] > 0) & (df["qc"] == 0)).any()
                and df["water_error"].abs().max() < 1e-12
                and a["max_accepted_error"] <= 1
                and a["n_micro_steps"] == 2*a["n_accepted_trials"]
                and a["n_kernel_calls"] == 3*a["n_trials"]
            )

            errors = {
                v: nrmse(h, ref, v)
                for v in ["Nc_m3", "qc", "S"]
            }

            peak_ref = max(r["S"] for r in ref)
            peak = max(r["S"] for r in h)

            peak_error = (
                100*abs(peak-peak_ref)/abs(peak_ref)
            )

            row = {
                "case": case,
                "scheme": scheme,
                "host_dt_s": host_dt,
                "copy_strategy": args.copy_strategy,
                "fixed_calls": f["n_micro_steps"],
                "adaptive_calls": a["n_kernel_calls"],
                "rejected_trials": a["n_rejected_trials"],
                "fixed_median_runtime_s": fixed_time,
                "adaptive_median_runtime_s": adaptive_time,
                "speedup": fixed_time/adaptive_time,
                "NRMSE_Nc_percent": errors["Nc_m3"],
                "NRMSE_qc_percent": errors["qc"],
                "NRMSE_S_percent": errors["S"],
                "peak_S_error_percent": peak_error,
                "max_water_error": df["water_error"].abs().max(),
                "basic_ok": basic_ok,
                "accepted": basic_ok and max(errors.values()) <= 5,
            }

            rows.append(row)

            print(
                case, scheme, host_dt,
                "PASSED" if row["accepted"] else "FAILED",
                "| Calls:", row["adaptive_calls"],
                "| Speedup:", round(row["speedup"], 3),
            )

output = pd.DataFrame(rows)

folder = Path("data/adaptive_evaluation")
folder.mkdir(parents=True, exist_ok=True)

path = folder / (
    f"host_evaluation_{args.copy_strategy}_"
    + datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    + ".csv"
)

output.to_csv(path, index=False)

print("\nFINAL RESULTS")
print(output.to_string(index=False))

print("\nAccepted:", output["accepted"].sum(), "/", len(output))
print("Saved:", path)
