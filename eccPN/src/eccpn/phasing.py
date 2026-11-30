"""Source-time radial motion, orbital azimuth and apsidal events of a direct trajectory."""

from dataclasses import dataclass
from math import comb

import numpy as np
from scipy.optimize import brentq


@dataclass(frozen=True)
class OrbitalPhasing:
    time: np.ndarray
    radius: np.ndarray
    radial_velocity: np.ndarray
    azimuth: np.ndarray
    periastron_time: np.ndarray
    periastron_radius: np.ndarray
    periastron_azimuth: np.ndarray
    periastron_radial_phase: np.ndarray
    apastron_time: np.ndarray
    apastron_radius: np.ndarray
    apastron_azimuth: np.ndarray
    azimuthal_velocity: np.ndarray

    @property
    def radial_period(self):
        """Source-time interval between consecutive interior periastra."""
        return np.diff(self.periastron_time)

    @property
    def radial_frequency(self):
        """Measured cycle angular frequency, 2π/T_r."""
        return 2*np.pi/self.radial_period

    @property
    def mean_azimuthal_frequency(self):
        """Measured cycle angular frequency, Δφ/T_r."""
        return np.diff(self.periastron_azimuth)/self.radial_period


def _dense_panels(trajectory):
    """Convert both supported dense solution representations to panel power coefficients."""
    solution = trajectory._solution
    if hasattr(solution, "dense"):
        return solution.boundaries, solution.dense[:, :, :6]
    panels = []
    for interpolant in solution.interpolants:
        # DOP853's dense formula alternates multiplication by u and by (1-u).
        coeff = np.zeros((1, 6))
        for i, row in enumerate(reversed(interpolant.F)):
            coeff[0] += row[:6]
            shifted = np.vstack((np.zeros(6), coeff))
            coeff = np.vstack((coeff, np.zeros(6))) - shifted if i % 2 else shifted
        coeff[0] += interpolant.y_old[:6]
        panels.append(coeff)
    return solution.ts, np.array(panels)


def _bernstein_matrix(degree):
    return np.array([[comb(i, j) / comb(degree, j) if j <= i else 0.
                      for j in range(degree + 1)] for i in range(degree + 1)])


def _phase_subdivide(left, right, controls, times):
    # The Bézier convex hull lies in an open half-plane. Any two samples
    # inside it have an unambiguous angular difference of less than pi.
    if (controls @ controls[0] > 0.).all():
        return
    middle = left + (right - left) / 2
    if middle == left or middle == right:
        raise ValueError("The projected azimuth is singular on an accepted orbit panel.")
    layers = [controls]
    while len(layers[-1]) > 1:
        current = layers[-1]
        layers.append((current[1:] + current[:-1]) / 2)
    times.append(middle)
    _phase_subdivide(left, middle, np.array([layer[0] for layer in layers]), times)
    _phase_subdivide(middle, right, np.array([layer[-1] for layer in reversed(layers)]), times)


def _radial_events(trajectory, times):
    x, v = trajectory.state(times)
    product = np.einsum("ij,ij->i", x, v)
    nonzero = np.flatnonzero(product)
    periastra, apastra = [], []
    for left, right in zip(nonzero[:-1], nonzero[1:]):
        if np.signbit(product[left]) == np.signbit(product[right]):
            continue
        if right == left + 1:
            root = brentq(lambda t: np.dot(*trajectory.state(t)), times[left], times[right],
                          xtol=np.finfo(float).tiny)
        elif right == left + 2:
            root = times[left + 1]
        else:
            # A finite interval at constant radius has no isolated turning time.
            continue
        (periastra if product[left] < 0 else apastra).append(root)
    return np.array(periastra), np.array(apastra)


def orbital_phasing(trajectory, times=None, *, azimuth_reference=None):
    """Measure the planar orbital motion using its accepted source-time interpolant.

    The increasing azimuth is oriented by the initial angular momentum. Its
    reference direction defaults to the initial separation. The reference can
    be any finite vector with a nonzero in-plane projection. Output times may
    be sparse or unordered. Radial turning points cover the entire trajectory
    interior. The first measured periastron has radial phase zero.
    """
    boundary, dense = _dense_panels(trajectory)
    requested = boundary if times is None else np.asarray(times, dtype=float)
    if (requested.ndim != 1 or requested.size == 0 or not np.isfinite(requested).all()
            or np.any(requested < boundary[0]) or np.any(requested > boundary[-1])):
        raise ValueError("Supply a nonempty vector of times within the covered interval.")
    first_x, first_v = trajectory.state(boundary[0])
    normal = np.cross(first_x, first_v)
    magnitude = np.linalg.norm(normal)
    if magnitude == 0:
        raise ValueError("An orbital azimuth requires a non-radial trajectory.")
    normal /= magnitude
    reference = first_x if azimuth_reference is None else np.asarray(azimuth_reference, dtype=float)
    if reference.shape != (3,) or not np.isfinite(reference).all():
        raise ValueError("The azimuth reference must be a finite three-vector.")
    axis = reference - np.dot(reference, normal) * normal
    if np.linalg.norm(axis) <= 8 * np.finfo(float).eps * np.linalg.norm(reference):
        raise ValueError("The azimuth reference must have a resolved in-plane projection.")
    axis /= np.linalg.norm(axis)
    plane = np.array([axis, np.cross(normal, axis)])
    degree = dense.shape[1] - 1
    controls = _bernstein_matrix(degree) @ (dense[:, :, :3] @ plane.T)
    angular_knots = list(boundary)
    for i in np.flatnonzero(np.min(np.einsum("pki,pi->pk", controls, controls[:, 0]), axis=1) <= 0):
        _phase_subdivide(boundary[i], boundary[i + 1], controls[i], angular_knots)

    # Isolate monotone intervals of x.v where a turning point can lie.
    product = np.zeros((len(dense), 2 * degree + 1))
    for j in range(degree + 1):
        product[:, j:j + degree + 1] += np.einsum("pi,pki->pk", dense[:, j, :3], dense[:, :, 3:])
    radial_controls = product @ _bernstein_matrix(2 * degree).T
    candidates = np.flatnonzero((radial_controls.min(axis=1) < 0)
                                & (radial_controls.max(axis=1) > 0))
    radial_knots = list(boundary)
    for i in candidates:
        derivative = np.polynomial.polynomial.polyder(product[i])
        critical = np.polynomial.polynomial.polyroots(derivative)
        interior = critical.real[(critical.imag == 0) & (critical.real > 0) & (critical.real < 1)]
        radial_knots.extend(boundary[i] + (boundary[i + 1] - boundary[i]) * interior)
    periastra, apastra = _radial_events(trajectory, np.unique(radial_knots))
    grid = np.unique(np.concatenate((angular_knots, requested, periastra, apastra)))
    x, v = trajectory.state(grid)
    projected = x @ plane.T
    azimuth = np.unwrap(np.arctan2(projected[:, 1], projected[:, 0]))
    radius = np.linalg.norm(x, axis=1)
    selected = np.searchsorted(grid, requested)
    peri = np.searchsorted(grid, periastra)
    apo = np.searchsorted(grid, apastra)
    plane_v = v[selected] @ plane.T
    px, py = projected[selected].T
    angular = (px*plane_v[:,1] - py*plane_v[:,0])/(px*px + py*py)
    radial = np.einsum("ij,ij->i", x[selected], v[selected]) / radius[selected]
    return OrbitalPhasing(requested.copy(), radius[selected], radial, azimuth[selected],
                         periastra, radius[peri], azimuth[peri],
                         2 * np.pi * np.arange(len(peri)), apastra, radius[apo], azimuth[apo], angular)
