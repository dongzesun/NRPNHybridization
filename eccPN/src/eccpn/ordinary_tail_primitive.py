"""Causal, derivative-consistent completion of the 5PN ordinary mass-quadrupole source."""

import numpy as np
from numpy.polynomial.legendre import leggauss

from .ordinary_tail import quadrupole_primitive_rate, quadrupole_tail_jet


def _grid(order):
    z, w = leggauss(order)
    return (1+z)/2, w/2


def _primitive(binary, x, v):
    jets = quadrupole_tail_jet(binary, x, v, 6)
    return np.stack((jets[0], jets[2]), axis=-3)


def _incoming_log(binary, orbit, time, scale, order):
    """Integrate dP log to the physical join. Subtract the endpoint even at t=cutoff."""
    z, w = _grid(order)
    width = orbit.time_origin - orbit.cutoff
    time_since = time-orbit.cutoff
    distances = np.r_[width*z, width/(1-z)]
    abscissas = orbit.cutoff - distances
    states = [orbit.state_at(binary, t) for t in abscissas]
    x, v = (np.stack(series) for series in zip(*states))
    values = _primitive(binary, x, v)
    endpoint = _primitive(binary, *orbit.state_at(binary, orbit.cutoff))
    result = endpoint*np.log((time_since+width)/scale)
    values[:order] -= endpoint
    weights = np.r_[width*w, width*w/(1-z)**2]/(time_since+distances)
    return result+np.tensordot(weights, values, axes=1), endpoint


def _state_and_rate(solution, times):
    """Differentiate the accepted cubic on its own panel, including any interpolation defect."""
    cuts = solution.boundaries
    i = np.clip(np.searchsorted(cuts, times, side="right")-1, 0, len(cuts)-2)
    width = (cuts[i+1]-cuts[i])[:, None]
    z = (times-cuts[i])[:, None]/width
    c = solution.dense[i]
    y = solution(times)
    dy = (c[:, 1] + z*(2*c[:, 2] + 3*z*c[:, 3]))/width
    return y[:3].T, y[3:6].T, dy[:, :3], dy[:, 3:6]


def _segment(binary, solution, time, scale, left, right, order, near):
    if right <= left:
        return np.zeros((2,3,3))
    t = solution.boundaries
    cuts = np.r_[left, t[(t > left) & (t < right)], right]
    if near:
        # A dense-output cut can lie arbitrarily close to a prior accepted end.
        # Geometrically resolve that earlier panel's nearby exterior log singularity.
        additional = []
        for a, b in zip(cuts[:-2], cuts[1:-1]):
            delay = time-b
            while 2*delay < time-a:
                delay *= 2
                additional.append(time-delay)
        if additional:
            cuts = np.unique(np.r_[cuts, additional])
    starts, widths = cuts[:-1], np.diff(cuts)
    z, w = _grid(order)
    def add(sample, weights):
        if near:
            jets = quadrupole_primitive_rate(binary, *_state_and_rate(solution, sample))
            values = np.stack((jets[0], jets[2]), axis=-3)
        else:
            y = solution(sample)
            values = _primitive(binary, y[:3].T, y[3:6].T)
        return np.tensordot(weights, values, axes=1)
    result = np.zeros((2,3,3))
    if near:
        # A lag^1/4 coordinate regularizes the present log endpoint. Evaluating
        # log with the exact delay also avoids late-time floating point loss.
        zl, wl = _grid(4*order)
        delay = widths[-1]*zl**4
        result += add(time-delay, 4*widths[-1]*wl*zl**3*np.log(delay/scale))
        starts, widths = starts[:-1], widths[:-1]
    if len(starts):
        offsets = widths[:,None]*z
        delay = ((time-starts)[:,None]-offsets).ravel()
        weight = np.log(delay/scale) if near else 1/delay
        result += add((starts[:,None]+offsets).ravel(), (widths[:,None]*w).ravel()*weight)
    return result


def on_path_quadrupole_log(binary, solution, time, scale, lag, *, order=8, incoming_order=64):
    """Return the log convolution of d(I6_N + I6_1PN)/dt along the saved dense trajectory.

    Integrate the actual directional derivative in the recent past and use one
    exact integration by parts in the earlier past. The time split affects
    quadrature only. Return both primitive components; their sum supplies the
    ordinary quadrupole source through 1PN. Individually they include the
    implicit higher-order dynamics of the accepted trajectory. A finite start
    initializes the integral of the regular derivative to zero at that cut.
    """
    if (not np.isfinite([time, scale, lag]).all() or min(scale,lag) <= 0
            or any(not isinstance(n, (int,np.integer)) or n < 2 for n in (order,incoming_order))):
        raise ValueError("Use a finite cut, positive scale and lag, and quadrature orders of at least two.")
    start = solution.boundaries[0]
    if not start <= time <= solution.boundaries[-1]:
        raise ValueError("The accepted trajectory must cover the observation cut.")
    history = solution.checkpoint.history
    incoming = history.incoming
    if incoming is not None:
        orbit = getattr(incoming, "orbit", None)
        if orbit is None or orbit.cutoff != start:
            raise ValueError("The saved physical incoming orbit must meet the trajectory at its first cut.")
        value, endpoint = _incoming_log(binary, orbit, time, scale, incoming_order)
    else:
        value, endpoint = np.zeros((2,3,3)), None
    def at(t):
        y = solution(np.array([t]))
        return _primitive(binary, y[:3,0], y[3:6,0])
    if endpoint is not None:
        jump = at(start)-endpoint
        if np.any(jump):
            if time == start:
                raise ValueError("The derivative of a jumping source diverges at its join.")
            value += jump*np.log((time-start)/scale)
    split = max(time-lag, start)
    if split > start:
        value += at(split)*np.log((time-split)/scale) - at(start)*np.log((time-start)/scale)
        value += _segment(binary, solution, time, scale, start, split, order, near=False)
    value += _segment(binary, solution, time, scale, split, time, order, near=True)
    return {0: value[0], 2: value[1]}
