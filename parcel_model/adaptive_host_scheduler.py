"""Adaptive host-timestep scheduling with step doubling."""

import math
from dataclasses import dataclass

from parcel_model.adaptive_step_control import trial_step_pair


@dataclass
class AdaptiveStats:
    n_trials: int = 0
    n_accepted_trials: int = 0
    n_rejected_trials: int = 0
    n_kernel_calls: int = 0
    max_accepted_error: float = 0.0


def iter_adaptive_host_steps(
    state, config, aerosol, step, *,
    host_dt,
    t_end,
    stats,
    max_trial_dt=10.0,
    initial_trial_dt=0.5,
    min_trial_dt=0.001,
    rtol=1e-3,
    qv_error_scale="increment",
    copy_strategy="deepcopy",
    T_min=273.15,
):

    for value in (
        host_dt, t_end, max_trial_dt,
        initial_trial_dt, min_trial_dt, rtol,
    ):
        if not math.isfinite(value) or value <= 0.0:
            raise ValueError("Invalid adaptive timestep setting")

    if min_trial_dt > max_trial_dt:
        raise ValueError("Minimum timestep exceeds maximum")

    t = 0.0
    host_index = 0

    next_dt = min(
        max_trial_dt,
        max(min_trial_dt, initial_trial_dt),
    )

    while t < t_end:

        host_index += 1
        host_end = min(host_index * host_dt, t_end)

        while t < host_end:

            remaining = host_end - t
            h = min(next_dt, remaining)

            end = host_end if h == remaining else t + h

            trial = trial_step_pair(
                state, config, aerosol, step,
                t, end, rtol=rtol, T_min=T_min,
                qv_error_scale=qv_error_scale,
                copy_strategy=copy_strategy,
            )

            stats.n_trials += 1
            stats.n_kernel_calls += 3

            error = trial.error

            if math.isfinite(error) and error <= 1.0:

                stats.n_accepted_trials += 1

                stats.max_accepted_error = max(
                    stats.max_accepted_error, error
                )

                yield (
                    trial.midpoint,
                    host_index,
                    False,
                    error,
                )

                yield (
                    trial.endpoint,
                    host_index,
                    end == host_end,
                    error,
                )

                state = trial.endpoint.state
                config = trial.endpoint.config
                aerosol = trial.endpoint.aerosol

                t = end

                factor = (
                    2.0 if error == 0.0
                    else min(2.0, 0.9 / math.sqrt(error))
                )

                next_dt = min(
                    max_trial_dt,
                    max(min_trial_dt, h * factor),
                )

            else:

                stats.n_rejected_trials += 1

                if h <= min_trial_dt * (1.0 + 1e-12):
                    raise RuntimeError(
                        f"Minimum adaptive timestep failed "
                        f"at t={t}, error={error}"
                    )

                factor = (
                    0.2 if not math.isfinite(error)
                    else max(0.1, min(0.5, 0.9 / math.sqrt(error)))
                )

                next_dt = max(min_trial_dt, h * factor)
