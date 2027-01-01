"""Local error estimation using step doubling."""

import math
from copy import copy, deepcopy
import numpy as np
from parcel_model.two_moment_warm import TwoMomentState, TwoMomentConfig
from parcel_model.aerosol import AerosolPopulation
from dataclasses import dataclass


@dataclass
class StepSnapshot:
    time_s: float
    state: object
    config: object
    aerosol: object
    diagnostics: object


@dataclass
class StepTrial:
    error: float
    midpoint: StepSnapshot
    endpoint: StepSnapshot


SCALAR_TYPES = {
    type(None), bool, int, float, str, bytes,
    np.float64, np.float32, np.int64, np.int32, np.bool_,
}


def clone_bundle(bundle, strategy):

    if strategy not in ("deepcopy", "lightweight"):
        raise ValueError("Unknown copy strategy")

    if (
        strategy == "lightweight"
        and tuple(type(obj) for obj in bundle) ==
        (TwoMomentState, TwoMomentConfig, AerosolPopulation)
        and all(
            type(value) in SCALAR_TYPES
            for obj in bundle
            for value in vars(obj).values()
        )
    ):
        return tuple(copy(obj) for obj in bundle)

    return deepcopy(bundle)


def valid_state(state, aerosol_N, T_min):

    values = [
        state.T, state.p, state.qv,
        state.qc, state.Nc, state.S,
    ]

    return (
        all(math.isfinite(v) for v in values)
        and state.T >= T_min
        and state.p > 0.0
        and state.qv > 0.0
        and state.qc >= 0.0
        and 0.0 <= state.Nc <= aerosol_N * (1.0 + 1e-12)
        and not (state.Nc > 0.0 and state.qc == 0.0)
    )


def scaled_error(initial, coarse, fine, aerosol_N, rtol, *,
                 qv_error_scale="increment"):

    if qv_error_scale not in ("increment", "state"):
        raise ValueError("Unknown qv error scaling")

    tolerances = {
        "T": 1e-4,
        "p": 0.05,
        "qv": 1e-9,
        "qc": 1e-9,
        "Nc": max(1.0, 1e-6 * aerosol_N),
        "S": 1e-7,
    }

    errors = []

    for name, atol in tolerances.items():

        x0 = getattr(initial, name)
        x1 = getattr(coarse, name)
        x2 = getattr(fine, name)

        if name in ("T", "p") or (
            name == "qv" and qv_error_scale == "increment"
        ):
            magnitude = max(abs(x1 - x0), abs(x2 - x0))
        else:
            magnitude = max(abs(x1), abs(x2))

        scale = atol + rtol * magnitude
        errors.append(abs(x2 - x1) / scale)

    return max(errors)


def trial_step_pair(
    state, config, aerosol, step, t0, t1,
    *, rtol=1e-3, T_min=273.15,
    qv_error_scale="increment",
    copy_strategy="deepcopy",
):

    if not math.isfinite(rtol) or rtol <= 0.0:
        raise ValueError("rtol must be finite and positive")

    tm = t0 + 0.5 * (t1 - t0)

    if not t0 < tm < t1:
        raise ValueError("Invalid trial interval")

    cs, cc, ca = clone_bundle((state, config, aerosol), copy_strategy)
    step(cs, cc, ca, t1 - t0)

    ms, mc, ma = clone_bundle((state, config, aerosol), copy_strategy)
    md = step(ms, mc, ma, tm - t0)

    midpoint = StepSnapshot(tm, ms, mc, ma, md)

    fs, fc, fa = clone_bundle((ms, mc, ma), copy_strategy)
    fd = step(fs, fc, fa, t1 - tm)

    endpoint = StepSnapshot(t1, fs, fc, fa, fd)

    N = config.aerosol_N

    if all(valid_state(s, N, T_min) for s in (cs, ms, fs)):
        error = scaled_error(
            state, cs, fs, N, rtol,
            qv_error_scale=qv_error_scale,
        )
    else:
        error = math.inf

    return StepTrial(error, midpoint, endpoint)
