"""Warm-cloud microphysics operator for externally supplied states."""

import math
from dataclasses import dataclass

from parcel_model.host_state import HostState
from parcel_model.aerosol import AerosolPopulation
from parcel_model.activation import check_activation

from parcel_model.two_moment_warm import (
    TwoMomentConfig,
    TwoMomentState,
    apply_activation_step,
    liquid_supersaturation,
)

from parcel_model.condensation_semi_implicit import (
    semi_implicit_condensation_increment,
)

from parcel_model.run_two_moment_warm_step_kernel import (
    maxwell_G_liquid,
)

from parcel_model.abdul_razzak_1998 import (
    ARGAerosolMode,
    curvature_A,
    mode_critical_supersaturation,
    activated_fraction_ARG,
)

LV = 2.5e6
CP = 1004.0


@dataclass(frozen=True)
class AerosolProperties:

    activation_scheme: str = "simple_kappa"
    dry_radius_m: float = 0.05e-6
    kappa: float = 0.3
    sigma: float = 1.4
    density_kg_m3: float = 1770.0
    seed_radius_m: float = 1e-6
    lognormal_B: float = None

    def __post_init__(self):

        values = (
            self.dry_radius_m, self.kappa, self.sigma,
            self.density_kg_m3, self.seed_radius_m,
        )

        if not all(math.isfinite(v) for v in values):
            raise ValueError("Nonfinite aerosol properties")

        if (
            self.dry_radius_m <= 0
            or self.kappa < 0
            or self.sigma < 1
            or self.density_kg_m3 <= 0
            or self.seed_radius_m <= 0
        ):
            raise ValueError("Invalid aerosol properties")

        if self.activation_scheme not in (
            "simple_kappa", "lognormal_kohler"
        ):
            raise ValueError("Unknown activation scheme")

        if self.activation_scheme == "lognormal_kohler":

            if (
                self.lognormal_B is None
                or not math.isfinite(self.lognormal_B)
                or self.lognormal_B < 0
            ):
                raise ValueError("Explicit lognormal_B is required")


@dataclass(frozen=True)
class MicrophysicsResult:

    state: HostState
    dT_dt: float
    dqv_dt: float
    dqc_dt: float
    dNc_kg_dt: float
    S_before: float
    S_after: float
    water_error: float
    latent_energy_residual: float


def microphysics_step(initial, aerosol, dt):

    if not math.isfinite(dt) or dt <= 0:
        raise ValueError("Positive finite timestep required")

    rho_d = initial.rho_d

    config = TwoMomentConfig(
        dt=dt,
        aerosol_N=initial.N_total_m3,
        aerosol_radius=aerosol.dry_radius_m,
        aerosol_kappa=aerosol.kappa,
        aerosol_sigma=aerosol.sigma,
        aerosol_density=aerosol.density_kg_m3,
        initial_droplet_radius=aerosol.seed_radius_m,
        rho_air=rho_d,
        G_liquid=maxwell_G_liquid(
            initial.T_K, initial.p_Pa
        ),
    )

    S0 = liquid_supersaturation(
        initial.qv, initial.T_K, initial.p_Pa
    )

    state = TwoMomentState(
        T=initial.T_K,
        p=initial.p_Pa,
        qv=initial.qv,
        qc=initial.qc,
        Nc=initial.Nc_m3,
        S=S0,
    )

    Nc_before = state.Nc

    if aerosol.activation_scheme == "simple_kappa":

        population = AerosolPopulation(
            "host_aerosol",
            config.aerosol_N,
            aerosol.dry_radius_m,
            aerosol.kappa,
            aerosol.density_kg_m3,
        )

        check_activation(S0, population, T=state.T)

        fraction = population.activated_fraction

    else:

        mode = ARGAerosolMode(
            N=config.aerosol_N,
            am=aerosol.dry_radius_m,
            sigma=aerosol.sigma,
            B=aerosol.lognormal_B,
        )

        Sc = mode_critical_supersaturation(
            mode, curvature_A(state.T)
        )

        fraction = (
            activated_fraction_ARG(mode, S0, Sc)
            if S0 > 0 and aerosol.lognormal_B > 0
            else 0.0
        )

    apply_activation_step(
        state, config, activated_fraction=fraction
    )

    activation_delta_qc = state.qc-initial.qc

    Nc_kg = initial.Nc_kg + (state.Nc-Nc_before)/rho_d

    delta_qc = semi_implicit_condensation_increment(
        state,
        config,
        activation_delta_qc=activation_delta_qc,
        Lv=LV,
        cp=CP,
    )

    state.qv -= delta_qc
    state.qc += delta_qc

    T_final = initial.T_K + (
        LV/CP
    )*(state.qc-initial.qc)

    # Provisional policy:
    # recycle sites into the aerosol population
    # when all cloud liquid has evaporated.
    if state.qc == 0.0:
        Nc_kg = 0.0

    final = HostState(
        T_K=T_final,
        p_Pa=initial.p_Pa,
        qv=state.qv,
        qc=state.qc,
        Nc_kg=Nc_kg,
        N_total_kg=initial.N_total_kg,
    )

    return MicrophysicsResult(
        state=final,
        dT_dt=(final.T_K-initial.T_K)/dt,
        dqv_dt=(final.qv-initial.qv)/dt,
        dqc_dt=(final.qc-initial.qc)/dt,
        dNc_kg_dt=(final.Nc_kg-initial.Nc_kg)/dt,
        S_before=S0,
        S_after=liquid_supersaturation(
            final.qv, final.T_K, final.p_Pa
        ),
        water_error=final.total_water-initial.total_water,
        latent_energy_residual=(
            CP*(final.T_K-initial.T_K)
            + LV*(final.qv-initial.qv)
        ),
    )
