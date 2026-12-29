import numpy as np
import pandas as pd
from pathlib import Path
from datetime import datetime

from parcel_model.thermodynamics import esat_water, Sw
from parcel_model.activation import check_activation
from parcel_model.aerosol import AerosolPopulation
from parcel_model.abdul_razzak_1998 import (
    ARGAerosolMode,
    ammonium_sulfate_B,
    curvature_A,
    mode_critical_supersaturation,
    activated_fraction_ARG,
)

def main():
    T0 = 283.15
    p = 90000.0
    epsilon = 0.622
    RH0 = 0.95
    cooling_rate = 0.001
    dt = 0.025
    t_end = 900.0

    e0 = RH0 * esat_water(T0)
    qv = epsilon * e0 / (p - e0)

    aerosol = AerosolPopulation(
        name="CCN",
        N=100e6,
        radius=0.05e-6,
        kappa=0.3,
        rho_p=1770.0
    )

    mode = ARGAerosolMode(
        N=100e6,
        am=0.05e-6,
        sigma=1.4,
        B=ammonium_sulfate_B(soluble_mass_fraction=1.0)
    )

    rows = []

    for t in np.linspace(0, t_end, round(t_end / dt) + 1):
        T = T0 - cooling_rate * t
        e = qv * p / (epsilon + qv)
        S = Sw(e, T)

        _, Sc = check_activation(S, aerosol, T=T)
        f_simple = aerosol.activated_fraction

        Sm = mode_critical_supersaturation(
            mode, curvature_A(T)
        )

        f_log = activated_fraction_ARG(mode, S, Sm)

        rows.append({
            "time_s": t,
            "T_K": T,
            "p_Pa": p,
            "qv": qv,
            "S": S,
            "RH_percent": 100 * (1 + S),
            "Sc": Sc,
            "Sm": Sm,
            "fraction_simple": f_simple,
            "fraction_lognormal": f_log,
            "target_Nc_simple_m3": aerosol.N * f_simple,
            "target_Nc_lognormal_m3": mode.N * f_log,
            "dt_s": dt,
            "cooling_rate_K_s": cooling_rate,
            "aerosol_N_m3": aerosol.N,
            "dry_radius_m": aerosol.radius,
            "kappa": aerosol.kappa,
            "B": mode.B,
            "sigma_g": mode.sigma,
        })

    df = pd.DataFrame(rows)

    folder = Path("data/numerical_evaluation") / (
        "original_activation_" +
        datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    )
    folder.mkdir(parents=True, exist_ok=False)

    df.to_csv(folder / "matched_trajectory.csv", index=False)

    def crossing(column, threshold):
        selected = df[df[column] >= threshold]
        if selected.empty:
            return float("nan")
        return selected["time_s"].iloc[0]

    metrics = []

    for scheme in ["simple", "lognormal"]:
        column = f"fraction_{scheme}"

        result = {
            "scheme": scheme,
            "t_sat_s": crossing("S", 0.0)
        }

        for threshold in [1, 10, 50, 90, 99]:
            result[f"t_{threshold}pct_s"] = crossing(
                column, threshold / 100
            )

        result["transition_10_90_s"] = (
            result["t_90pct_s"] - result["t_10pct_s"]
        )

        result["final_fraction"] = df[column].iloc[-1]
        metrics.append(result)

    summary = pd.DataFrame(metrics)
    summary.to_csv(folder / "activation_metrics.csv", index=False)

    print(summary.to_string(index=False))
    print("\nSaved results:", folder)
    print("Number of recorded states:", len(df))

if __name__ == "__main__":
    main()
