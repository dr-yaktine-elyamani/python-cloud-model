"""External atmospheric forcing for standalone cloud microphysics."""

import math
from dataclasses import dataclass, replace

from parcel_model.host_state import HostState
from parcel_model.host_microphysics import (
    microphysics_step,
    MicrophysicsResult,
    LV,
    CP,
)


@dataclass(frozen=True)
class HostForcing:
    """
    Non-microphysical tendencies supplied by the host.

    dT_dt: K/s
    dp_dt: Pa/s
    dqv_dt: kg/kg dry air/s

    Tendencies are constant over the supplied interval.
    """

    dT_dt: float = 0.0
    dp_dt: float = 0.0
    dqv_dt: float = 0.0

    def __post_init__(self):

        if not all(
            math.isfinite(v)
            for v in (self.dT_dt, self.dp_dt, self.dqv_dt)
        ):
            raise ValueError("Nonfinite external forcing")


@dataclass(frozen=True)
class ForcedStepResult:

    state: HostState
    forced_state: HostState
    microphysics: MicrophysicsResult
    water_balance_residual: float
    latent_energy_residual: float


def apply_forcing(initial, forcing, dt):

    if not math.isfinite(dt) or dt <= 0:
        raise ValueError("Positive finite timestep required")

    return replace(
        initial,
        T_K=initial.T_K+forcing.dT_dt*dt,
        p_Pa=initial.p_Pa+forcing.dp_dt*dt,
        qv=initial.qv+forcing.dqv_dt*dt,
    )


def forced_microphysics_step(initial, aerosol, forcing, dt):

    forced = apply_forcing(initial, forcing, dt)

    micro = microphysics_step(forced, aerosol, dt)

    final = micro.state

    water_residual = (
        final.total_water
        - initial.total_water
        - forcing.dqv_dt*dt
    )

    energy_residual = (
        CP*(final.T_K-initial.T_K-forcing.dT_dt*dt)
        + LV*(final.qv-initial.qv-forcing.dqv_dt*dt)
    )

    return ForcedStepResult(
        state=final,
        forced_state=forced,
        microphysics=micro,
        water_balance_residual=water_residual,
        latent_energy_residual=energy_residual,
    )
