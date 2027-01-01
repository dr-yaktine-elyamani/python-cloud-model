"""Conservative semi-implicit warm-cloud condensation solver."""

import math

from scipy.optimize import brentq

from parcel_model.two_moment_warm import (
    condensation_tendency,
    liquid_supersaturation,
)


def semi_implicit_condensation_increment(
    state,
    config,
    activation_delta_qc=0.0,
    Lv=2.5e6,
    cp=1004.0,
):
    """
    Solve the condensation increment with coupled
    vapour depletion and latent-heating feedback.

    The growth coefficient and droplet radius are
    frozen during the root solve.

    Returns delta_qc [kg/kg] without modifying state.
    """

    if config.dt <= 0.0:
        raise ValueError("dt must be positive")

    if state.qv < 0.0 or state.qc < 0.0:
        raise ValueError("Water amounts must be nonnegative")

    if state.T <= 0.0 or state.p <= 0.0 or cp <= 0.0:
        raise ValueError("Invalid thermodynamic state")

    if state.Nc <= 0.0 or state.qc <= 0.0:
        return 0.0

    K = condensation_tendency(
        Nc=state.Nc,
        qc=state.qc,
        S=1.0,
        G_liquid=config.G_liquid,
        rho_air=config.rho_air,
        rho_water=config.rho_water,
    )

    if not math.isfinite(K) or K < 0.0:
        raise ValueError("Invalid condensation coefficient")

    if K == 0.0:
        return 0.0

    heating = Lv / cp

    T_base = state.T + heating * activation_delta_qc

    S_base = liquid_supersaturation(
        state.qv,
        T_base,
        state.p,
    )

    if S_base > 0.0:
        lower = 0.0
        upper = state.qv

    elif S_base < 0.0:
        lower = -state.qc
        upper = 0.0

    else:
        return 0.0

    def residual(delta_qc):

        qv_trial = state.qv - delta_qc

        T_trial = T_base + heating * delta_qc

        S_trial = liquid_supersaturation(
            qv_trial,
            T_trial,
            state.p,
        )

        return delta_qc - config.dt * K * S_trial

    if residual(lower) >= 0.0:
        return lower

    if residual(upper) <= 0.0:
        return upper

    return brentq(
        residual,
        lower,
        upper,
        xtol=1.0e-30,
        rtol=1.0e-12,
    )
