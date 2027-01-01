import numpy as np
import pandas as pd

from pathlib import Path
from datetime import datetime
from time import perf_counter

from parcel_model.run_two_moment_warm_solver import run as reference
from parcel_model.run_two_moment_warm_step_kernel import run as fixed
from parcel_model.run_two_moment_warm_adaptive import run as adaptive

cases = [
    ("Baseline", 1.0, 100e6),
    ("Moderate", 0.5, 500e6),
    ("Fast", 5.0, 50e6),
]

schemes = ["simple_kappa", "lognormal_kohler"]
grid = np.linspace(0, 300, 3001)
rows = []


def nrmse(history, ref, variable):

    def interpolate(h):
        return np.interp(
            grid,
            [r["time_s"] for r in h],
            [r[variable] for r in h],
        )

    x = interpolate(history)
    y = interpolate(ref)

    return 100 * np.sqrt(
        np.sum((x-y)**2) / np.sum(y**2)
    )


for case, w, N in cases:
    for scheme in schemes:

        params = dict(
            w=w,
            aerosol_N=N,
            activation_scheme=scheme,
            t_end=300.0,
            verbose=False,
            return_history=True,
        )

        print("\nReference:", case, scheme)

        ref = reference(
            dt=0.00625,
            solver="explicit",
            **params,
        )["history"]

        for tol in [None, 0.001, 0.003, 0.01, 0.03]:

            row = {
                "case": case,
                "scheme": scheme,
                "method": "fixed" if tol is None else "adaptive",
                "rtol": tol,
            }

            try:

                start = perf_counter()

                if tol is None:
                    result = fixed(
                        dt=60,
                        max_substep=0.25,
                        solver="semi_implicit",
                        **params,
                    )
                    calls = result["n_micro_steps"]

                else:
                    result = adaptive(
                        dt=60,
                        min_trial_dt=0.00001,
                        max_trial_dt=10.0,
                        adaptive_rtol=tol,
                        **params,
                    )
                    calls = result["n_kernel_calls"]

                runtime = perf_counter() - start

                h = result["history"]
                df = pd.DataFrame(h)

                boundaries = [
                    r["time_s"] for r in h
                    if r["host_boundary"]
                ]

                basic_ok = (
                    result["simulation_time_s"] == 300.0
                    and boundaries == [0, 60, 120, 180, 240, 300]
                    and np.isfinite(
                        df[["T_K", "p_Pa", "S", "Nc_m3", "qc", "qv"]]
                    ).all().all()
                    and (df["T_K"] >= 273.15).all()
                    and (df["p_Pa"] > 0).all()
                    and (df["qv"] > 0).all()
                    and (df["qc"] >= 0).all()
                    and (df["Nc_m3"] >= 0).all()
                    and (df["Nc_m3"] <= N*(1+1e-12)).all()
                    and not ((df["Nc_m3"] > 0) & (df["qc"] == 0)).any()
                    and df["water_error"].abs().max() < 1e-12
                )

                errors = {
                    v: nrmse(h, ref, v)
                    for v in ["Nc_m3", "qc", "S"]
                }

                peak_ref = max(r["S"] for r in ref)
                peak = max(r["S"] for r in h)

                peak_error = (
                    100 * abs(peak-peak_ref) / abs(peak_ref)
                )

                row.update({
                    "status": "completed",
                    "basic_ok": basic_ok,
                    "kernel_calls": calls,
                    "runtime_s": runtime,
                    "NRMSE_Nc_percent": errors["Nc_m3"],
                    "NRMSE_qc_percent": errors["qc"],
                    "NRMSE_S_percent": errors["S"],
                    "peak_S_error_percent": peak_error,
                    "water_error": df["water_error"].abs().max(),
                    "accepted": basic_ok and max(errors.values()) <= 5,
                })

            except RuntimeError as exc:

                row.update({
                    "status": str(exc),
                    "accepted": False,
                })

            rows.append(row)
            print(row)

output = pd.DataFrame(rows)

folder = Path("data/adaptive_evaluation")
folder.mkdir(parents=True, exist_ok=True)

path = folder / (
    "tolerance_comparison_"
    + datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    + ".csv"
)

output.to_csv(path, index=False)

print("\nFINAL RESULTS")
print(output.to_string(index=False))
print("\nSaved:", path)
