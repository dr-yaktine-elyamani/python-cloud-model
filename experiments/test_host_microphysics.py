"""Tests for the standalone host microphysics operator."""

from parcel_model.host_state import HostState
from parcel_model.host_microphysics import (
    microphysics_step,
    AerosolProperties,
)
from parcel_model.thermodynamics import esat_water
from parcel_model.abdul_razzak_1998 import ammonium_sulfate_B


def make_state(S, qc, Nc, N_total):

    T = 283.15
    p = 90000.0

    e = (1.0+S)*esat_water(T)
    qv = 0.622*e/(p-e)

    return HostState.from_concentrations(
        T_K=T,
        p_Pa=p,
        qv=qv,
        qc=qc,
        Nc_m3=Nc,
        N_total_m3=N_total,
    )


def main():

    cases = [
        ("No cloud", -0.01, 0.0, 0.0, 100e6),
        ("Condensation", 0.01, 1e-4, 100e6, 100e6),
        ("Evaporation", -0.01, 1e-4, 100e6, 100e6),
        ("Complete evaporation", -0.5, 1e-8, 100e6, 100e6),
        ("New activation", 0.01, 0.0, 0.0, 100e6),
        ("No aerosol", 0.01, 0.0, 0.0, 0.0),
    ]

    passed = 0

    for scheme in ["simple_kappa", "lognormal_kohler"]:

        aerosol = AerosolProperties(
            activation_scheme=scheme,
            lognormal_B=ammonium_sulfate_B(),
        )

        for name, S, qc, Nc, N_total in cases:

            initial = make_state(S, qc, Nc, N_total)

            result = microphysics_step(
                initial, aerosol, dt=60.0
            )

            final = result.state

            assert final.p_Pa == initial.p_Pa
            assert final.N_total_kg == initial.N_total_kg
            assert abs(result.water_error) < 1e-12
            assert abs(result.latent_energy_residual) < 1e-8

            if name in ("No cloud", "No aerosol"):
                assert final == initial

            elif name == "Condensation":
                assert final.qc > initial.qc
                assert final.T_K > initial.T_K
                assert final.Nc_kg == initial.Nc_kg
                assert 0 <= result.S_after < result.S_before

            elif name == "Evaporation":
                assert 0 < final.qc < initial.qc
                assert final.T_K < initial.T_K
                assert final.Nc_kg == initial.Nc_kg
                assert result.S_before < result.S_after <= 0

            elif name == "Complete evaporation":
                assert final.qc == 0.0
                assert final.Nc_kg == 0.0

            elif name == "New activation":
                assert final.qc > 0.0
                assert final.Nc_kg > 0.0

            passed += 1

            print(
                scheme,
                name,
                "PASSED",
                f"| Water error={result.water_error:.3e}",
                f"| Energy residual={result.latent_energy_residual:.3e}",
            )

    print(f"\nTOTAL: {passed}/12 tests passed")


if __name__ == "__main__":
    main()
