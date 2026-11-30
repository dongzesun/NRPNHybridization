"""The fixed-scale, retarded logarithmic 5.5PN near-zone harmonic tail-of-tail field."""
from dataclasses import dataclass
from functools import cached_property

import numpy as np

from .generated.tail_of_tail_source import eighth_coefficients
from .tails import _force_sources, _sixth_source, _tail_basis


def augmented_tail_source(binary, uses_parts, state):
    """Maintain the previous tail channels and append pointwise I2,I6,I7,I8."""
    geometry = _tail_basis(binary, state[:6])
    radius, radial, speed2, u, basis = geometry
    ordinary = _force_sources(binary, geometry)
    sixth = _sixth_source(binary, geometry)
    eighth = binary.mu / radius**6 * np.tensordot(eighth_coefficients(u, radial, speed2), basis, axes=1)
    second = 2 * binary.mu * (basis[2] - u*basis[0])
    extra = [second, sixth, ordinary[2], eighth]
    if uses_parts:
        from .tail_parts import _third_quadrupole
        return np.stack([*ordinary, _third_quadrupole(binary, state[:6]), sixth, *extra])
    return np.stack([*ordinary, *extra])


def quadrupole_tail_of_tail_sources(binary, state):
    """Newtonian STF I^(6), I^(7), I^(8), evaluated on the given Cartesian state."""
    return augmented_tail_source(binary, False, state)[-3:]


def tail_of_tail_homogeneous_acceleration(binary, position, velocity):
    """Finite regular M² × I₂ contribution in the original harmonic coordinates.

    The homogeneous exterior field and its Newtonian superpotential are taken
    at subtraction time s = 2 r0 / c. This standalone piece uses a Newtonian
    source quadrupole. Additional finite matching is needed for the total force.
    """
    return _finite_cut_acceleration(binary, position, velocity, 25719/6125 + 8*np.pi**2/15)


def tail_of_tail_compact_cut_acceleration(binary, position, velocity, *, include_contact=True):
    """Matched compact finite cut at s=2r₀/c with the ordinary-tail square counted once.

    Uses the original harmonic homogeneous Jacobi displacement in the
    point-particle velocities by default. The field-matched local SH force
    already includes that contact and needs only the outgoing compact cut.
    """
    return _finite_cut_acceleration(binary, position, velocity, -116761/36750 + 8*np.pi**2/15,
                                    include_contact=include_contact)


def _finite_cut_acceleration(binary, position, velocity, compact, *, include_contact=True):
    position = np.asarray(position)
    velocity = np.asarray(velocity)
    geometry = _tail_basis(binary, np.concatenate((position, velocity)))
    radius = geometry[0]
    normal = position / radius
    _, fifth, seventh = _force_sources(binary, geometry)
    coefficient = binary.G**3 * binary.mass**2 / binary.c**11
    if not include_contact:
        return coefficient * compact * (seventh @ position)
    sixth = _sixth_source(binary, geometry)
    gm = binary.G * binary.mass
    shift = fifth @ position
    newtonian_tide = gm / radius**3 * (3 * normal * (normal @ shift) - shift)
    jacobi = (seventh @ position + 2 * sixth @ velocity
              - fifth @ (gm * normal / radius**2) - newtonian_tide)
    transport = -76 / 35 - 4 * np.pi**2 / 3
    return coefficient * (
        compact * (seventh @ position) + transport * jacobi)


def tail_of_tail_log_acceleration(binary, position, velocity, log_integrals, *, boundary_rates=None):
    """Relative SH acceleration from the BFW retarded log metric at a fixed scale.

    log_integrals are the three integrals of ln[(t-u)/s] I^(p)(u), p=6,7,8.
    boundary_rates are dL6/dt-L7 and dL7/dt-L8 for a truncated past.
    The finite local 5.5PN matching terms are separate.
    """
    l6, l7, l8 = log_integrals
    radius = np.linalg.norm(position)
    normal = position / radius
    accel = (-1804 / 525 * (l8 @ position) - 152 / 15 * (l7 @ velocity)
             + 76 / 5 * (binary.G * binary.mass / radius**2) * normal * (normal @ l6 @ normal))
    if boundary_rates is not None:
        b6, b7 = boundary_rates
        accel -= 832 / 225 * (b7 @ position) + 152 / 15 * (b6 @ velocity)
    return binary.G**3 * binary.mass**2 / binary.c**11 * accel


@dataclass(frozen=True)
class TailOfTailIncoming:
    """Source the new channels from the same infinite-past orbit as the original tail."""
    base: object
    orbit: object
    binary: object
    nodes: int

    @property
    def source_shape(self):
        return (getattr(self.base, 'source_shape', (3, 3, 3))[0] + 4, 3, 3)

    @property
    def cutoff(self):
        return self.orbit.cutoff

    def _new_at(self, time):
        state = np.concatenate(self.orbit.state_at(self.binary, time))
        return augmented_tail_source(self.binary, False, state)[-4:]

    def at_cutoff(self):
        return np.concatenate([self.base.at_cutoff(), self._new_at(self.cutoff)])

    @cached_property
    def _remote_quadrature(self):
        # At the join there is an integrable log singularity. A fourth-power map
        # damps it without introducing a lower-lag cutoff. The second interval
        # maps the remaining half-line to [0,1] and retains the infinite past.
        z, weights = np.polynomial.legendre.leggauss(self.nodes)
        z, weights = (z + 1) / 2, weights / 2
        distance = self.orbit.time_origin - self.cutoff
        lag = np.r_[distance*z**4, distance/(1-z)]
        jacobian = np.r_[4*distance*z**3*weights, distance*weights/(1-z)**2]
        sources = np.stack([self._new_at(self.cutoff - delay)[-3:] for delay in lag])
        return lag, jacobian[:, None, None, None] * sources

    @cached_property
    def lower_quadrature(self):
        from .tail_parts import _grid
        z, weights = _grid(self.nodes)
        distance = self.orbit.time_origin-self.cutoff
        lag = distance*z/(1-z)
        values = np.stack([_remote_lower(self, self.cutoff-d) for d in lag])
        return lag, values*(weights*distance/(1-z)**2)[:,None,None,None]

    def integral(self, time, scale, power=1):
        previous = self.base.integral(time, scale, power)
        lag, source = self._remote_quadrature
        weights = np.log(((time-self.cutoff) + lag)/scale)**power
        # I2 is an auxiliary primitive for the split diagnostic. In particular,
        # I2 tends to a nonzero constant on a hyperbola; its unweighted past
        # integral is undefined and is never an input to either force.
        return np.concatenate([previous, np.zeros((1,3,3)), np.tensordot(weights, source, axes=1)])

    # The 4PN split backend uses these auxiliary functions on the incoming side.
    def value(self, time):
        return np.concatenate([self.base.value(time), self._new_at(time)])

    def inverse_four(self, time, stop):
        return self.base.inverse_four(time, stop)

    def inverse_power(self, time, stop, power):
        return self.base.inverse_power(time, stop, power)

    def near_moments(self, time, start):
        return self.base.near_moments(time, start)


def augment_tail_history(binary, history, orbital_prefix, incoming, nodes, initial):
    """Build the added sources from the actual remote branch or finite prefix."""
    from .hereditary import _interpolate
    from .history import PanelHistory, SourcePanel

    shape = (history.source_shape[0] + 4, 3, 3)
    if incoming is not None:
        if not np.array_equal(np.concatenate(incoming.state_at(binary,history.start)),initial[:6]):
            raise ValueError('The tail-of-tail must share the physical incoming phase-space join.')
        remote = TailOfTailIncoming(history.incoming, incoming, binary, nodes)
        return PanelHistory(history.start, shape, history.identity, incoming=remote)
    if (orbital_prefix is None or orbital_prefix.identity != history.identity
            or orbital_prefix.boundaries[0] != history.start or orbital_prefix.boundaries[-1] != history.end):
        raise ValueError('The 5.5PN log force needs the corresponding phase-space prefix for its remote sources.')
    if not np.allclose(np.concatenate(orbital_prefix.state(history.end)),initial[:6],rtol=1e-12,atol=1e-14):
        raise ValueError('The finite phase-space prefix and tail-of-tail initial state must match.')
    panels = []
    for panel in history.panels:
        cuts = (panel.start, (panel.start+panel.end)/2, panel.end)
        jets = _interpolate([augmented_tail_source(binary, False, np.concatenate(orbital_prefix.state(t)))[-4:]
                             for t in cuts])
        coeff = np.zeros((max(len(jets), len(panel.coefficients)), *shape))
        coeff[:len(panel.coefficients), :-4] = panel.coefficients
        coeff[:len(jets), -4:] = jets
        panels.append(SourcePanel(panel.start, panel.end, coeff))
    return PanelHistory(history.start, shape, history.identity, tuple(panels))


def history_tail_of_tail_log(binary, time, state, history, trial, scale):
    # Each source is the order-reduced tensor on the *actual* history. Its
    # convolution is independent of the interpolation chosen for the 4PN force.
    key = ('5.5PN direct log', time, scale)
    if key not in history._parts_cache:
        history._parts_cache[key] = history._committed_integral(time,scale,1)[-3:].copy()
    integrals = history._parts_cache[key]
    if trial is not None and trial.start < time:
        integrals = integrals + trial.integral(time,scale,1)[-3:]
    rates = None
    if history.incoming is None:
        # The force RHS is evaluated after an explicitly prescribed finite prefix.
        rates = np.log((time-history.start)/scale) * history.value(history.start)[-3:-1]
    return tail_of_tail_log_acceleration(binary, state[:3], state[3:6], integrals, boundary_rates=rates)


def _near_log(panel, time, start, scale):
    from .history import integrate_log_panel

    a, b = max(start, panel.start), min(time, panel.end)
    if b <= a:
        return np.zeros((3,3,3))
    width = panel.end - panel.start
    offset, fraction = (a-panel.start)/width, (b-a)/width
    coeff = np.zeros((3,3,3,3))
    coeff[:len(panel.coefficients)] = panel.coefficients[:, -3:]
    c0, c1, c2 = coeff
    local = np.stack([c0 + offset*(c1 + offset*c2), fraction*(c1 + 2*offset*c2), fraction**2*c2])
    return integrate_log_panel(a, b, local, time, scale)


def _remote_lower(remote, time):
    # Evaluated only for the split backend. Channels are I2,I3,I4.
    from .tail_parts import _third_quadrupole
    state = np.concatenate(remote.orbit.state_at(remote.binary, time))
    geom = _tail_basis(remote.binary, state)
    _, _, _, u, basis = geom
    return np.stack([2*remote.binary.mu*(basis[2]-u*basis[0]),
                     _third_quadrupole(remote.binary,state), _force_sources(remote.binary,geom)[0]])


def _remote_parts(remote, time, split, scale):
    from .tail_parts import _grid

    z, weights = _grid(remote.nodes)
    stop = min(split, remote.cutoff)
    delay = time-stop
    distance = remote.orbit.time_origin-stop
    # Resolve the source near stop and its asymptotics for arbitrarily large delay.
    # Under the inverse-delay substitution u = t-delay/z, z^2 is the quartic weight.
    if delay < distance/4:
        values = np.stack([_remote_lower(remote, time-delay/node) for node in z])
        far = np.tensordot(weights*z**2/delay**3, values, axes=1)
    else:
        if stop == remote.cutoff:
            lag, weighted = remote.lower_quadrature
        else:
            lag = distance*z/(1-z)
            values = np.stack([_remote_lower(remote, stop-d) for d in lag])
            weighted = values*(weights*distance/(1-z)**2)[:,None,None,None]
        far = np.tensordot((delay+lag)**-4, weighted, axes=1)
    result = -6*far
    if split < remote.cutoff:
        width = remote.cutoff-split
        lags = width*z**4
        values = np.stack([remote._new_at(remote.cutoff-d)[-3:] for d in lags])
        result += np.tensordot(4*width*weights*z**3*np.log(((time-remote.cutoff)+lags)/scale),values,axes=1)
    return result


def _split_committed(history, time, scale, lag, trial):
    from .tail_parts import inverse_four_panel

    split = time-lag
    remote = history.incoming
    if split < remote.cutoff:
        boundary = remote.value(split)
    elif trial is not None and split > trial.start:
        fraction = (split-trial.start)/(trial.end-trial.start)
        boundary = np.polynomial.polynomial.polyval(fraction, trial.coefficients)
    elif history.end > history.start:
        boundary = history.value(split)
    else:
        boundary = remote.at_cutoff()
    # Four integrations by parts give K Q^(p-1) + Q^(p-2)/lag
    # - Q^(p-3)/lag² + 2 Q^(p-4)/lag³ - 6 integral(Q^(p-4)/delay^4).
    i2,i3,i4,i5,i6,i7 = -4,3,0,1,-3,-2
    lower = (i2,i3,i4)
    result = (np.log(lag/scale)*boundary[[i5,i6,i7]] + boundary[[i4,i5,i6]]/lag
              - boundary[[i3,i4,i5]]/lag**2 + 2*boundary[list(lower)]/lag**3)
    result += _remote_parts(remote, time, split, scale)
    if hasattr(history, 'inverse_four'):
        for i, source_index in enumerate(lower):
            result[i] -= 6*history.inverse_four(time, split, source_index, inverse_four_panel)
        recent = history.intersecting(split, time)
    else:
        for panel in history.panels:
            if panel.start >= split:
                break
            for i, source_index in enumerate(lower):
                result[i] -= 6*inverse_four_panel(panel, time, split, source_index)
        recent = (panel for panel in history.panels if panel.end>split and panel.start<time)
    for panel in recent:
        result += _near_log(panel,time,split,scale)
    if trial is not None and trial.start < split:
        for i, source_index in enumerate(lower):
            result[i] -= 6*inverse_four_panel(trial, time, split, source_index)
    return result


def split_tail_of_tail_integrals(history, time, scale, lag, trial=None):
    """Direct logarithm in the recent past and an inverse-fourth-power kernel in the remote past."""
    if time-lag > history.end:
        committed = _split_committed(history,time,scale,lag,trial)
    else:
        key = ('5.5PN log tail',time,lag,scale)
        if key not in history._parts_cache:
            history._parts_cache[key] = _split_committed(history,time,scale,lag,None)
        committed = history._parts_cache[key]
    return committed if trial is None else committed + _near_log(trial,time,time-lag,scale)
