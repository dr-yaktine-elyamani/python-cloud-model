import math
import numpy as np
import pandas as pd

from pathlib import Path
from datetime import datetime

from parcel_model.host_state import HostState
from parcel_model.host_forcing import (
    HostForcing, forced_microphysics_step,
)
from parcel_model.host_microphysics import AerosolProperties
from parcel_model.abdul_razzak_1998 import ammonium_sulfate_B
from parcel_model.two_moment_warm import liquid_supersaturation


CASES = [
    ("Baseline", -0.009, -10.0, 100e6),
    ("Moderate", -0.0045, -5.0, 500e6),
    ("Fast", -0.045, -50.0, 50e6),
]

SCHEMES = ["simple_kappa", "lognormal_kohler"]


def make_initial(N):

    return HostState.from_concentrations(
        T_K=283.15,
        p_Pa=90000.0,
        qv=0.00817,
        qc=0.0,
        Nc_m3=0.0,
        N_total_m3=N,
    )


def record(t, state):

    return {
        "time_s": t,
        "T_K": state.T_K,
        "p_Pa": state.p_Pa,
        "qv": state.qv,
        "qc": state.qc,
        "Nc_kg": state.Nc_kg,
        "Nc_m3": state.Nc_m3,
        "S": liquid_supersaturation(
            state.qv, state.T_K, state.p_Pa
        ),
    }


def integrate_fixed(initial, aerosol, forcing, dt, t_end=300.0):

    state = initial
    history = [record(0.0, initial)]

    t = 0.0

    for i in range(1, math.ceil(t_end/dt)+1):

        end = min(i*dt, t_end)

        if end <= t:
            break

        result = forced_microphysics_step(
            state, aerosol, forcing, end-t
        )

        state = result.state
        t = end

        history.append(record(t, state))

    return pd.DataFrame(history)


def main():

    rows = []

    grid = np.linspace(0, 300, 3001)

    for case, cooling, pressure_rate, N in CASES:

        forcing = HostForcing(
            dT_dt=cooling,
            dp_dt=pressure_rate,
        )

        initial = make_initial(N)

        for scheme in SCHEMES:

            aerosol = AerosolProperties(
                activation_scheme=scheme,
                lognormal_B=ammonium_sulfate_B(),
            )

            histories = {}

            for dt in [0.025, 0.0125, 0.00625]:

                print("Running:", case, scheme, dt, flush=True)

                histories[dt] = integrate_fixed(
                    initial, aerosol, forcing, dt
                )

            for variable in ["Nc_kg", "qc", "S"]:

                x, y, z = [
                    np.interp(
                        grid, histories[dt]["time_s"],
                        histories[dt][variable],
                    )
                    for dt in [0.025, 0.0125, 0.00625]
                ]

                d1 = np.sqrt(np.mean((x-y)**2))
                d2 = np.sqrt(np.mean((y-z)**2))

                order = (
                    np.log2(d1/d2)
                    if d1 > 0 and d2 > 0 else np.nan
                )

                row = {
                    "case": case,
                    "scheme": scheme,
                    "variable": variable,
                    "RMSE_coarse_medium": d1,
                    "RMSE_medium_fine": d2,
                    "observed_order": order,
                }

                rows.append(row)
                print(row)

            fine = histories[0.00625]

            print("Fine reference final time:", fine["time_s"].iloc[-1])
            print("Final Nc/cm3:", fine["Nc_m3"].iloc[-1]/1e6)
            print("Final qc g/kg:", fine["qc"].iloc[-1]*1000)
            print("Peak S (%):", fine["S"].max()*100)

            print("Max water error:",
                abs(fine["qv"]+fine["qc"]-initial.total_water).max()
            )

    folder = Path("data/host_interface_evaluation")
    folder.mkdir(parents=True, exist_ok=True)

    path = folder / (
        "reference_convergence_"
        + datetime.now().strftime("%Y%m%d_%H%M%S_%f")
        + ".csv"
    )

    pd.DataFrame(rows).to_csv(path, index=False)

    print("\nSaved:", path)


if __name__ == "__main__":
    main()
