from parcel_model.host_state import HostState
from parcel_model.host_forcing import HostForcing
from parcel_model.host_microphysics import AerosolProperties, LV, CP
from parcel_model.host_adaptive import advance_host_step
from parcel_model.thermodynamics import esat_water
from parcel_model.abdul_razzak_1998 import ammonium_sulfate_B


def initial_state(S, qc, Nc):

    T = 283.15
    p = 90000.0

    e = (1+S)*esat_water(T)
    qv = 0.622*e/(p-e)

    return HostState.from_concentrations(
        T_K=T,
        p_Pa=p,
        qv=qv,
        qc=qc,
        Nc_m3=Nc,
        N_total_m3=100e6,
    )


def main():

    passed = 0

    for scheme in ["simple_kappa", "lognormal_kohler"]:

        aerosol = AerosolProperties(
            activation_scheme=scheme,
            lognormal_B=ammonium_sulfate_B(),
        )

        cloud = initial_state(0.0, 1e-4, 80e6)
        clear = initial_state(-0.05, 0.0, 0.0)

        cases = [
            (
                "Heating",
                cloud,
                [(300, HostForcing(dT_dt=0.005))],
            ),
            (
                "Moistening",
                clear,
                [(300, HostForcing(dqv_dt=3e-6))],
            ),
            (
                "Drying",
                cloud,
                [(300, HostForcing(dqv_dt=-2e-6))],
            ),
            (
                "Evaporation-reactivation",
                cloud,
                [
                    (180, HostForcing(dT_dt=0.005)),
                    (180, HostForcing(dT_dt=-0.005)),
                ],
            ),
        ]

        for name, initial, phases in cases:

            state = initial
            qv_external = 0.0
            T_external = 0.0
            calls = 0

            for index, (duration, forcing) in enumerate(phases):

                result = advance_host_step(
                    state, aerosol, forcing, duration
                )

                state = result.state

                calls += result.n_operator_calls
                qv_external += forcing.dqv_dt*duration
                T_external += forcing.dT_dt*duration

                assert result.max_accepted_error <= 1.0

                if name == "Evaporation-reactivation" and index == 0:
                    assert state.qc == 0.0
                    assert state.Nc_kg == 0.0

            water_error = (
                state.total_water-initial.total_water-qv_external
            )

            energy_error = (
                CP*(state.T_K-initial.T_K-T_external)
                + LV*(state.qv-initial.qv-qv_external)
            )

            assert abs(water_error) < 1e-12
            assert abs(energy_error) < 1e-8
            assert state.N_total_kg == initial.N_total_kg

            if name in ("Heating", "Drying"):
                assert state.qc == 0.0
                assert state.Nc_kg == 0.0

            else:
                assert state.qc > 0.0
                assert state.Nc_kg > 0.0

            passed += 1

            print(
                scheme, name, "PASSED",
                "| Nc/cm3:", state.Nc_m3/1e6,
                "| qc g/kg:", state.qc*1000,
                "| Calls:", calls,
                "| Water error:", water_error,
            )

    print(f"\nTOTAL: {passed}/8 tests passed")


if __name__ == "__main__":
    main()
