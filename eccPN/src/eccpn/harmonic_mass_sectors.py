"""Absolute log-free 5.5PN coefficients fixed by the standard-harmonic CM boost."""
import numpy as np

from .generated import harmonic_mass_rr


def harmonic_mass_sectors_5p5pn(binary, position, velocity, *, include_g6_balance=False):
    """Return the directly matched higher-mass terms of the SH relative force.

    The 46 rows cover ν² at G³, ν³ at G³–G⁵ and ν⁴ at G³–G⁶.
    include_g6_balance adds both exactly implied ν³ G⁶ rows.
    The separate complete G² sector and hereditary fields are excluded.
    Cartesian vectors may have arbitrary matching leading batch dimensions.
    """
    r, n, v, u, s, w = _geometry(binary, position, velocity)
    a = harmonic_mass_rr.normal(u, s, w, binary.nu)
    b = harmonic_mass_rr.along_velocity(u, s, w, binary.nu)
    if include_g6_balance:
        da, db = harmonic_mass_rr.g6_balance(u, s, binary.nu)
        a, b = a+da, b+db
    return (a*n + b*v)/(r*binary.c**11)


def harmonic_3pm_5p5pn(binary, position, velocity, *, linear_only=False):
    """The complete G³ slice in the SH centre of mass. linear_only isolates its ν term."""
    r, n, v, u, s, w = _geometry(binary, position, velocity)
    a = harmonic_mass_rr.three_pm_normal(s, w, binary.nu, linear_only=linear_only)
    b = harmonic_mass_rr.three_pm_along_velocity(s, w, binary.nu, linear_only=linear_only)
    return u**3*(a*n+b*v)/(r*binary.c**11)


def _geometry(binary, position, velocity):
    x, v = np.asarray(position, dtype=float), np.asarray(velocity, dtype=float)
    if x.shape != v.shape or x.shape[-1:] != (3,):
        raise ValueError("Matching Cartesian positions and velocities are required.")
    r = np.linalg.norm(x, axis=-1, keepdims=True)
    if not (np.all(np.isfinite(r) & (r > 0)) and np.all(np.isfinite(v))):
        raise ValueError("Provide a finite state with a positive separation.")
    n = x/r
    u = binary.G*binary.mass/r
    s = np.sum(n*v, axis=-1, keepdims=True)
    w = np.sum(v*v, axis=-1, keepdims=True)
    return r, n, v, u, s, w
