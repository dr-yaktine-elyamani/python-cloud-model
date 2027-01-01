"""Regression tests for fixed host-model substepping."""

import numpy as np

from parcel_model.run_two_moment_warm_solver import run as reference
from parcel_model.run_two_moment_warm_substepped import run as substepped


def main():

    cases = [
        ("Baseline", 1.0, 100e6),
        ("Moderate", 0.5, 500e6),
        ("Fast", 5.0, 50e6),
    ]

    schemes = ["simple_kappa", "lognormal_kohler"]

    variables = [
        "time_s", "T_K", "p_Pa", "S",
        "Nc_m3", "qc", "qv", "water_error",
    ]

    passed = 0

    for case, w, N in cases:
        for scheme in schemes:

            params = dict(
                w=w,
                aerosol_N=N,
                activation_scheme=scheme,
                solver="semi_implicit",
                t_end=300.0,
                verbose=False,
                return_history=True,
            )

            ref = reference(dt=0.25, **params)["history"]

            for host_dt in [60, 120, 300]:

                result = substepped(
                    dt=host_dt,
                    max_substep=0.25,
                    **params
                )

                hist = result["history"]

                for v in variables:
                    assert np.array_equal(
                        [r[v] for r in ref],
                        [r[v] for r in hist]
                    ), (case, scheme, host_dt, v)

                assert result["n_micro_steps"] == 1200
                assert result["simulation_time_s"] == 300.0
                assert abs(result["water_error"]) < 1e-12

                passed += 1

                print(case, scheme, host_dt, "PASSED")

    print(f"\nTOTAL: {passed}/18 tests passed")


if __name__ == "__main__":
    main()
