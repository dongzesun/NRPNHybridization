"""Outer SH orbit corrections at fixed zero energy, angular momentum and source clock."""
from functools import lru_cache

import numpy as np
from scipy.special import digamma

from .generated.parabolic_incoming import coefficients


@lru_cache(maxsize=128)
def _cartesian_series(p, nu, peri, tangent, order, second_log, tail_constant):
    """Cartesian coefficients for position, velocity and acceleration and their logs."""
    axes = np.array([peri, tangent])
    count = 8 if order == 3 else 10
    terms = np.array(coefficients(p, nu, second_log, tail_constant)[:count]).reshape(count, 2, 2)
    base = terms[:, :, 0] @ axes
    logs = terms[:, :, 1] @ axes
    powers = np.arange(count)[:, None]
    # ell=ln(R/r0) obeys z d(ell)/dz = -2.
    velocity = (powers-2)*base-2*logs
    velocity_logs = (powers-2)*logs
    acceleration = (powers+1)*velocity-2*velocity_logs
    return ((base, logs), (velocity, velocity_logs),
            (acceleration, (powers+1)*velocity_logs))


def corrected_parabola(binary, orbit, duration, position, velocity, include_acceleration):
    gm = binary.G*binary.mass
    rg = gm/binary.c**2
    z = np.cbrt((np.sqrt(2.)/3)*(rg/binary.c)/duration)
    ell = np.log(rg/orbit.harmonic_scale)-2*np.log(z)
    p = np.sqrt(orbit.pericenter_distance/rg)
    # The analytic convolution of the Newtonian radial Q7 with ln(delay c/2r).
    # d ln B(1,14/3)/d(first argument), keeping the time-decay exponent fixed.
    tail_constant = (0.5*np.log(orbit.harmonic_scale/rg) - np.log(3*np.sqrt(2.))
                     + digamma(1.)-digamma(14./3.))
    second_log = np.log(orbit.harmonic_scale/orbit.second_harmonic_scale)
    series = _cartesian_series(p, binary.nu, orbit.pericenter_direction, orbit.transverse_direction,
                               orbit.asymptotic_order, second_log, tail_constant)
    # The relativistic correction starts at z². Keep that factor outside the
    # polynomial so the leading position correction also survives at infinity.
    def evaluate(terms):
        base, logs = terms
        return np.polynomial.polynomial.polyval(z, base[2:]+ell*logs[2:])

    result = (position+rg*evaluate(series[0]),
              velocity+(binary.c/np.sqrt(2.))*z**3*evaluate(series[1]))
    if include_acceleration:
        newtonian = -gm*position/np.linalg.norm(position)**3
        return (*result, newtonian+(binary.c**2/(2*rg))*z**6*evaluate(series[2]))
    return result
