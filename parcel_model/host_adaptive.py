"""Adaptive integration of externally forced warm-cloud microphysics."""

import math

from dataclasses import dataclass
from types import SimpleNamespace

from parcel_model.host_state import HostStateError
from parcel_model.host_forcing import forced_microphysics_step
from parcel_model.host_microphysics import LV, CP
from parcel_model.two_moment_warm import liquid_supersaturation
from parcel_model.adaptive_step_control import scaled_error


@dataclass(frozen=True)
class HostIntegrationSettings:
    rtol: float = 0.03
    max_trial_dt: float = 10.0
    min_trial_dt: float = 0.00001
    initial_trial_dt: float = 0.5
    max_trials: int = 100000

    def __post_init__(self):

        for v in (
            self.rtol, self.max_trial_dt,
            self.min_trial_dt, self.initial_trial_dt,
        ):
            if not math.isfinite(v) or v <= 0:
                raise ValueError("Invalid integration settings")

        if self.min_trial_dt > self.max_trial_dt:
            raise ValueError("Invalid timestep bounds")

        if self.max_trials < 1:
            raise ValueError("Invalid maximum number of trials")


@dataclass(frozen=True)
class MicrophysicsTendencies:
    dT_dt: float
    dqv_dt: float
    dqc_dt: float
    dNc_kg_dt: float


@dataclass(frozen=True)
class HostAdvanceResult:
    state: object
    tendencies: MicrophysicsTendencies
    n_trials: int
    n_accepted_trials: int
    n_rejected_trials: int
    n_operator_calls: int
    max_accepted_error: float
    water_balance_residual: float
    latent_energy_residual: float
    history: tuple


def view(s):

    return SimpleNamespace(
        T=s.T_K,
        p=s.p_Pa,
        qv=s.qv,
        qc=s.qc,
        Nc=s.Nc_kg,
        S=liquid_supersaturation(s.qv, s.T_K, s.p_Pa),
    )


def advance_host_step(
    initial, aerosol, forcing, host_dt,
    *, settings=None, return_history=False
):

    if not math.isfinite(host_dt) or host_dt <= 0:
        raise ValueError("Positive finite host timestep required")

    if settings is None:
        settings = HostIntegrationSettings()

    current = initial
    time = 0.0

    next_dt = min(
        settings.max_trial_dt,
        max(settings.min_trial_dt, settings.initial_trial_dt),
    )

    trials = accepted = rejected = calls = 0
    max_error = 0.0
    history = []

    if return_history:
        history.append((0.0, initial))

    while time < host_dt:

        if trials >= settings.max_trials:
            raise RuntimeError("Maximum adaptive trials exceeded")

        remaining = host_dt-time

        h = min(next_dt, remaining)

        end = host_dt if h == remaining else time+h
        mid = time+0.5*(end-time)

        if not time < mid < end:
            raise RuntimeError("Invalid adaptive interval")

        trials += 1
        reason = ""

        try:

            calls += 1
            coarse = forced_microphysics_step(
                current, aerosol, forcing, end-time
            ).state

            calls += 1
            first = forced_microphysics_step(
                current, aerosol, forcing, mid-time
            ).state

            calls += 1
            fine = forced_microphysics_step(
                first, aerosol, forcing, end-mid
            ).state

            error = scaled_error(
                view(current),
                view(coarse),
                view(fine),
                current.N_total_kg,
                settings.rtol,
                qv_error_scale="state",
            )

        except HostStateError as exc:

            error = math.inf
            reason = str(exc)

        if math.isfinite(error) and error <= 1.0:

            accepted += 1
            max_error = max(max_error, error)

            if return_history:
                history.append((mid, first))
                history.append((end, fine))

            current = fine
            time = end

            factor = (
                2.0 if error == 0
                else min(2.0, 0.9/math.sqrt(error))
            )

            next_dt = min(
                settings.max_trial_dt,
                max(settings.min_trial_dt, h*factor),
            )

        else:

            rejected += 1

            if h <= settings.min_trial_dt*(1+1e-12):
                raise RuntimeError(
                    f"Minimum host substep failed at {time}: "
                    f"error={error}; {reason}"
                )

            factor = (
                0.2 if not math.isfinite(error)
                else max(0.1, min(0.5, 0.9/math.sqrt(error)))
            )

            next_dt = max(settings.min_trial_dt, h*factor)

    final = current

    dT_micro = final.T_K-initial.T_K-forcing.dT_dt*host_dt
    dqv_micro = final.qv-initial.qv-forcing.dqv_dt*host_dt

    return HostAdvanceResult(
        state=final,
        tendencies=MicrophysicsTendencies(
            dT_dt=dT_micro/host_dt,
            dqv_dt=dqv_micro/host_dt,
            dqc_dt=(final.qc-initial.qc)/host_dt,
            dNc_kg_dt=(final.Nc_kg-initial.Nc_kg)/host_dt,
        ),
        n_trials=trials,
        n_accepted_trials=accepted,
        n_rejected_trials=rejected,
        n_operator_calls=calls,
        max_accepted_error=max_error,
        water_balance_residual=(
            final.total_water-initial.total_water
            - forcing.dqv_dt*host_dt
        ),
        latent_energy_residual=CP*dT_micro+LV*dqv_micro,
        history=tuple(history),
    )
