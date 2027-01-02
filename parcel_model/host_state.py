"""Explicit state and unit conventions for host-model coupling."""

import math
from dataclasses import dataclass

RD = 287.05
EPSILON = 0.622
RHO_WATER = 1000.0


def dry_air_density(T_K, p_Pa, qv):

    if not all(math.isfinite(v) for v in (T_K, p_Pa, qv)):
        raise ValueError("Nonfinite thermodynamic state")

    if T_K <= 0 or p_Pa <= 0 or qv < 0:
        raise ValueError("Invalid thermodynamic state")

    e = p_Pa*qv/(EPSILON+qv)

    return (p_Pa-e)/(RD*T_K)


class HostStateError(ValueError):
    """Invalid or out-of-domain host state."""


@dataclass(frozen=True)
class HostState:
    """
    Thermodynamic and warm-cloud prognostic variables.

    qv, qc: kg/kg dry air
    Nc_kg: cloud droplets per kg dry air
    N_total_kg: total aerosol sites per kg dry air,
                including activated sites.
    """

    T_K: float
    p_Pa: float
    qv: float
    qc: float
    Nc_kg: float
    N_total_kg: float

    def __post_init__(self):

        values = (
            self.T_K, self.p_Pa,
            self.qv, self.qc,
            self.Nc_kg, self.N_total_kg,
        )

        if not all(math.isfinite(v) for v in values):
            raise HostStateError("Nonfinite host state")

        if self.T_K < 273.15 or self.p_Pa <= 0:
            raise HostStateError("Outside warm-cloud domain")

        if min(self.qv, self.qc,
               self.Nc_kg, self.N_total_kg) < 0:
            raise HostStateError("Negative water or particle number")

        if self.Nc_kg > self.N_total_kg*(1+1e-12):
            raise HostStateError("Droplet number exceeds aerosol sites")

        if (self.qc == 0) != (self.Nc_kg == 0):
            raise HostStateError("Inconsistent cloud moments")

    @property
    def rho_d(self):
        return dry_air_density(self.T_K, self.p_Pa, self.qv)

    @property
    def Nc_m3(self):
        return self.Nc_kg*self.rho_d

    @property
    def N_total_m3(self):
        return self.N_total_kg*self.rho_d

    @property
    def total_water(self):
        return self.qv+self.qc

    @property
    def mean_radius_m(self):

        if self.Nc_kg == 0:
            return 0.0

        return (
            3*self.qc/
            (4*math.pi*RHO_WATER*self.Nc_kg)
        )**(1/3)

    @classmethod
    def from_concentrations(
        cls, T_K, p_Pa, qv, qc, Nc_m3, N_total_m3
    ):

        rho_d = dry_air_density(T_K, p_Pa, qv)

        return cls(
            T_K=T_K,
            p_Pa=p_Pa,
            qv=qv,
            qc=qc,
            Nc_kg=Nc_m3/rho_d,
            N_total_kg=N_total_m3/rho_d,
        )
