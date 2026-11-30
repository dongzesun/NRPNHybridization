"""First-order Volterra formulation of the fixed-scale SH 5.5PN logarithmic sector.

The source is the Newtonian-reduced sixth mass quadrupole on the auxiliary
trajectory. This is a particular PN continuation. Finite matching and its
range of long-time accuracy are separate from these identities.
"""
from dataclasses import dataclass
from functools import cached_property

import numpy as np

from .history import batched_log_weights, integrate_log_panel
from .tail_parts import _grid
from .tails import sixth_quadrupole


A = -1804 / 525
B = -152 / 15
D = 76 / 5


def normalization(binary):
    return binary.G**3 * binary.mass**2 / binary.c**11


def log_field_drift(binary, position, momentum, field):
    """Add to (ydot,wdot) with x_SH=y+C A K y, using K alone in the RHS."""
    radius = np.linalg.norm(position)
    normal = position / radius
    gm = binary.G * binary.mass
    newtonian = -gm / radius**2 * normal
    displacement = field @ position
    newtonian_variation = gm / radius**3 * (3 * normal * (normal @ displacement) - displacement)
    velocity_change = (B - 2*A) * (field @ momentum)
    acceleration_change = (A * newtonian_variation - (B-A) * (field @ newtonian)
                           + D * gm/radius**2 * normal * (normal @ field @ normal))
    coefficient = normalization(binary)
    return coefficient * velocity_change, coefficient * acceleration_change


def source_coordinates(binary, position, momentum, field, field_rate):
    """SH position and its exact time derivative in this truncated evolution."""
    coefficient = normalization(binary)
    position_rate = momentum + coefficient * (B - 2*A) * (field @ momentum)
    x = position + coefficient * A * (field @ position)
    v = position_rate + coefficient * A * (field_rate @ position + field @ position_rate)
    return x, v


@dataclass(frozen=True)
class IncomingSixth:
    """Remote K and the remote contribution to log*F', including its true endpoint."""
    binary: object
    orbit: object
    nodes: int = 64

    @cached_property
    def samples(self):
        z, weights = _grid(self.nodes)
        distance = self.orbit.time_origin - self.orbit.cutoff
        offsets = np.r_[distance*z**4, distance/(1-z)]
        measure = np.r_[4*distance*z**3*weights, distance*weights/(1-z)**2]
        def at(delay):
            state = np.concatenate(self.orbit.state_at(self.binary, self.orbit.cutoff-delay))
            return sixth_quadrupole(self.binary, state)
        values = np.stack([at(d) for d in offsets])
        return offsets, measure, values, at(0), distance

    def field(self, time, scale):
        offsets, measure, values, _, _ = self.samples
        delay = time-self.orbit.cutoff
        if delay < 0 or scale <= 0:
            raise ValueError("Observation must follow the remote cut and scale must be positive.")
        return np.tensordot(measure*np.log((delay+offsets)/scale), values, axes=1)

    def rate_part(self, time, scale):
        """Compute the incoming log*F' without subtracting logarithmic infinities."""
        offsets, measure, values, at_cut, distance = self.samples
        delay = time-self.orbit.cutoff
        if delay < 0 or scale <= 0:
            raise ValueError("Observation must follow the remote cut and scale must be positive.")
        differences = values.copy()
        differences[:self.nodes] -= at_cut
        return (at_cut*np.log((delay+distance)/scale)
                + np.tensordot(measure/(delay+offsets), differences, axes=1))


def field_on_trial(remote, time, scale, history, trial=None):
    """K from the existing parts_jet Q6 channel and its matching infinite past."""
    key = ("single Q6 logarithmic field", time, scale)
    if key not in history._parts_cache:
        # PartsIncomingTail's Q6 auxiliary integral is zero by construction.
        if getattr(history.incoming, "source_shape", None) != (5,3,3):
            raise ValueError("The single Q6 field needs the five-channel parts history.")
        history._parts_cache[key] = remote.field(time, scale) + history._committed_integral(time, scale, 1)[4]
    value = history._parts_cache[key]
    if trial is not None and trial.start < time:
        value = value + integrate_log_panel(trial.start, trial.end, trial.coefficients[:,4], time, scale)
    return value


def field_rate(remote, time, scale, history, *, channel=4):
    """K' for a continuous piecewise-quadratic Q6, including observations at joins."""
    result = remote.rate_part(time, scale)
    panels = history.panels
    count = np.searchsorted([panel.start for panel in panels], time, side="left")
    if count:
        selected = panels[:count]
        starts = np.array([p.start for p in selected])
        ends = np.array([p.end for p in selected])
        rates = np.stack([p.coefficients[1:,channel] for p in selected])
        if isinstance(channel, slice):
            rates = rates.sum(axis=2)
        rates *= (np.array([1., 2.])[None,:]/(ends-starts)[:,None])[:,:,None,None]
        weights = batched_log_weights(starts, ends, time, scale, 1, 2)
        result += np.einsum("pq,pqij->ij", weights, rates)
    return result

def fifth_and_rate(binary, states, rates):
    """I_N^(5) and its material derivative on the supplied, common phase flow."""
    from .tail_of_tail_primitive import _q5_jet

    state = np.asarray(states)[..., :6]
    rate = np.asarray(rates)[..., :6]
    return _q5_jet(binary, np.stack([state, rate]), 1)


@dataclass(frozen=True)
class MaterialSourcePanels:
    """Continuous F panels with integral equal to the actual change in I_N^(5)."""
    binary: object

    def with_stage_rates(self, source, states, width, rates, history):
        from .tails import primitive_tail_panel

        values, derivs = fifth_and_rate(self.binary, states, rates)
        original = primitive_tail_panel(self.binary, source, states, width)
        if history.end > history.start:
            previous = history.covering_panel(history.end) if hasattr(history,"covering_panel") else history.panels[-1]
            left = previous.coefficients[:,-1].sum(axis=0)
        else:
            left = history.incoming.at_cutoff()[-1]
        right = derivs[-1]
        secant = (values[-1]-values[0])/width
        original[0,-1] = left
        original[1,-1] = 6*secant-4*left-2*right
        original[2,-1] = 3*(left+right)-6*secant
        return original

    def converged(self, old, new, rtol, states, width):
        change = np.max(np.abs(new[:,-1]-old[:,-1]))
        # The primitive subtraction in the secant can lose absolute precision.
        # Its roundoff, with the actual interval width, bounds this comparison.
        from .tails import quadrupole_tail_sources
        p = quadrupole_tail_sources(self.binary, states[0])[1]
        rounding = 64*np.finfo(float).eps*np.max(np.abs(p))/width
        return change <= rtol*np.max(np.abs(new[:,-1])) + rounding
