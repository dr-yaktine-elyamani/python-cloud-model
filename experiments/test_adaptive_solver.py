"""Regression tests for adaptive integration and state copying."""

from parcel_model.adaptive_step_control import clone_bundle
from parcel_model.two_moment_warm import TwoMomentState, TwoMomentConfig
from parcel_model.aerosol import AerosolPopulation
from parcel_model.run_two_moment_warm_adaptive import run


def main():

    state = TwoMomentState(
        T=283.15,
        p=90000,
        qv=0.00817,
    )

    config = TwoMomentConfig()

    aerosol = AerosolPopulation(
        "test", 100e6, 0.05e-6, 0.3, 1770.0
    )

    state.test_mutable = [1, 2, 3]

    cloned, _, _ = clone_bundle(
        (state, config, aerosol),
        "lightweight",
    )

    cloned.test_mutable.append(4)

    assert state.test_mutable == [1, 2, 3]

    print("Mutable-object fallback: PASSED")

    passed = 0

    for case, w, N in [
        ("Baseline", 1.0, 100e6),
        ("Moderate", 0.5, 500e6),
        ("Fast", 5.0, 50e6),
    ]:

        for scheme in ["simple_kappa", "lognormal_kohler"]:

            for host_dt in [60, 120, 300]:

                params = dict(
                    w=w,
                    aerosol_N=N,
                    activation_scheme=scheme,
                    dt=host_dt,
                    t_end=300.0,
                    adaptive_rtol=0.03,
                    qv_error_scale="state",
                    min_trial_dt=0.00001,
                    verbose=False,
                    return_history=True,
                )

                ref = run(
                    copy_strategy="deepcopy",
                    **params,
                )

                test = run(
                    copy_strategy="lightweight",
                    **params,
                )

                ref.pop("copy_strategy")
                test.pop("copy_strategy")

                assert ref == test

                assert test["simulation_time_s"] == 300.0
                assert test["max_accepted_error"] <= 1.0
                assert abs(test["water_error"]) < 1e-12

                boundaries = [
                    r["time_s"] for r in test["history"]
                    if r["host_boundary"]
                ]

                assert boundaries == (
                    list(range(0, 300, host_dt)) + [300]
                )

                passed += 1
                print(case, scheme, host_dt, "PASSED")

    print(f"\nTOTAL: {passed}/18 configurations passed")


if __name__ == "__main__":
    main()
