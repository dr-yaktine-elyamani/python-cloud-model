import numpy as np
import pandas as pd

from pathlib import Path
from datetime import datetime
from time import perf_counter
from statistics import median

from experiments.run_host_reference_convergence import (
    CASES, SCHEMES, make_initial, record, integrate_fixed,
)

from parcel_model.host_forcing import HostForcing
from parcel_model.host_microphysics import AerosolProperties
from parcel_model.host_adaptive import advance_host_step
from parcel_model.abdul_razzak_1998 import ammonium_sulfate_B


def integrate_adaptive(initial, aerosol, forcing, host_dt):

    state = initial
    t = 0.0
    calls = 0
    max_error = 0.0
    boundaries = [0.0]
    history = [record(0.0, state)]

    while t < 300.0:

        h = min(host_dt, 300.0-t)

        result = advance_host_step(
            state, aerosol, forcing, h,
            return_history=True,
        )

        for local_t, s in result.history[1:]:
            history.append(record(t+local_t, s))

        state = result.state
        t += h

        boundaries.append(t)
        calls += result.n_operator_calls
        max_error = max(max_error, result.max_accepted_error)

    return pd.DataFrame(history), calls, boundaries, max_error


def main():

    rows = []
    grid = np.linspace(0, 300, 3001)

    def nrmse(df, ref, v):

        x = np.interp(grid, df["time_s"], df[v])
        y = np.interp(grid, ref["time_s"], ref[v])

        return 100*np.sqrt(
            np.sum((x-y)**2)/np.sum(y**2)
        )

    for case, cooling, dp, N in CASES:

        initial = make_initial(N)
        forcing = HostForcing(dT_dt=cooling, dp_dt=dp)

        for scheme in SCHEMES:

            aerosol = AerosolProperties(
                activation_scheme=scheme,
                lognormal_B=ammonium_sulfate_B(),
            )

            print("Reference:", case, scheme, flush=True)

            ref = integrate_fixed(
                initial, aerosol, forcing, dt=0.00625
            )

            fixed_times = []

            for _ in range(5):

                start = perf_counter()

                fixed = integrate_fixed(
                    initial, aerosol, forcing, dt=0.25
                )

                fixed_times.append(perf_counter()-start)

            for host_dt in [60, 120, 300]:

                timings = []

                for _ in range(5):

                    start = perf_counter()

                    df, calls, boundaries, max_error = (
                        integrate_adaptive(
                            initial, aerosol, forcing, host_dt
                        )
                    )

                    timings.append(perf_counter()-start)

                errors = {
                    v: nrmse(df, ref, v)
                    for v in ["Nc_kg", "Nc_m3", "qc", "S"]
                }

                water_error = abs(
                    df["qv"]+df["qc"]-initial.total_water
                ).max()

                peak_error = (
                    100*abs(df["S"].max()-ref["S"].max())
                    / abs(ref["S"].max())
                )

                basic_ok = (
                    np.isfinite(df.to_numpy()).all()
                    and (np.diff(df["time_s"]) > 0).all()
                    and df["time_s"].iloc[-1] == 300
                    and boundaries ==
                    list(range(0, 300, host_dt))+[300]
                    and (df["T_K"] >= 273.15).all()
                    and (df["p_Pa"] > 0).all()
                    and (df["qv"] >= 0).all()
                    and (df["qc"] >= 0).all()
                    and (df["Nc_kg"] >= 0).all()
                    and (df["Nc_kg"] <= initial.N_total_kg*(1+1e-12)).all()
                    and water_error < 1e-12
                    and max_error <= 1.0
                )

                row = {
                    "case": case,
                    "scheme": scheme,
                    "host_dt_s": host_dt,
                    "fixed_calls": 1200,
                    "adaptive_calls": calls,
                    "fixed_runtime_s": median(fixed_times),
                    "adaptive_runtime_s": median(timings),
                    "speedup": median(fixed_times)/median(timings),
                    **{f"NRMSE_{v}_percent": e for v, e in errors.items()},
                    "peak_S_error_percent": peak_error,
                    "water_error": water_error,
                    "basic_ok": basic_ok,
                    "accepted": basic_ok and max(errors.values()) <= 5,
                }

                rows.append(row)
                print(row, flush=True)

    output = pd.DataFrame(rows)

    folder = Path("data/host_interface_evaluation")
    folder.mkdir(parents=True, exist_ok=True)

    path = folder / (
        "adaptive_host_interface_"
        + datetime.now().strftime("%Y%m%d_%H%M%S_%f")
        + ".csv"
    )

    output.to_csv(path, index=False)

    print("\nFINAL RESULTS")
    print(output.to_string(index=False))
    print("\nAccepted:", output["accepted"].sum(), "/", len(output))
    print("Saved:", path)


if __name__ == "__main__":
    main()
