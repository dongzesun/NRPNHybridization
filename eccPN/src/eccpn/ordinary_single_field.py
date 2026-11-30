"""Direct integration of the harmonic orbit and its causal tail fields.

The lower hereditary fields and the spatially transformed coordinate are
Lobatto state variables. The residual quadrupole and clock shifts are recovered
algebraically from the same history. The direct chart supports parabolic,
hyperbolic and explicitly finite pasts at fixed ordinary subtraction time.
The local coordinate convention is selected independently of the history.
"""
from dataclasses import dataclass
from functools import cached_property, partial

import numpy as np

from . import causal_known_sectors as known
from .causal_ordinary_field import Outer, Panels, get_field, sources
from .compact_moments import pack_stf, unpack_stf
from .compressed_history import CompressedPanelHistory
from .generated import gauge_moments as gauge_jets
from .multipoles import _stf
from .hereditary import AcceptedHistory, integrate_hereditary
from .history import PanelHistory, batched_log_weights
from .incoming import IncomingOrbit, ParabolicOrbit
from .ordinary_clock_jet import WeakClockOuter, WeakClockPanels, trace4
from .ordinary_lower_jet import lower_primitive


def clock_primitives(b, state):
    """W_N^(2), c^-2 W_[2]^(2), W_N^(4), on the Newton/EIH source flow."""
    x, v = state[..., :3], state[..., 3:6]
    radius = np.sqrt(np.sum(x*x, axis=-1))
    jets = gauge_jets.w(b.G*b.mass/radius, np.sum(x*v, axis=-1)/radius,
                             np.sum(v*v, axis=-1), b.nu, 0., 0.)
    return np.stack((b.mu/radius * jets[4][0], b.mu/(radius*b.c**2) * jets[5][0],
                     b.mu/radius**3 * jets[8][0]), axis=-1)


def with_clock_sources(b, state):
    return np.concatenate((sources(b, state, True), clock_primitives(b, state)), axis=-1)


class ClockOuter(Outer):
    source_shape = (30,)

    def moments(self, state):
        return with_clock_sources(self.binary, state)


class ClockPanels(Panels):
    groups = Panels.groups + (slice(27,28),slice(28,29),slice(29,30))

    def moments(self, state):
        return with_clock_sources(self.binary, state)


def scalar_clock_shift(b, y, w, fields, adm_ratio=0.):
    """Fixed generic time relative position from the logarithm of Eq. (2.36).

    x_gen^0 = x_can^0 + zeta^0. The two particles have different r_A^2
    clock terms. At this grade their relative fixed-time shift is -sum_A
    sign_A v_A zeta_A^0/c. The common clock acts on the relative velocity.
    """
    return 16*b.G**2*b.mass/b.c**8 * w * (
        (1+adm_ratio)*fields[0] + fields[1] + (1-3*b.nu)/(6*b.c**2) * (y@y)*fields[2])


def remaining_gauge_primitives(b, state):
    """Newtonian fourth derivatives of W_i, X, Y_i, Y_ij, Z_i in source coordinates."""
    x, v = state[..., :3], state[..., 3:6]
    r = np.sqrt(np.sum(x*x, axis=-1))
    n = x/r[...,None]
    s, u, w = np.sum(n*v, axis=-1), b.G*b.mass/r, np.sum(v*v, axis=-1)
    args = (u, s, w, b.nu, 0., 0.)
    delta = (b.m1-b.m2)/b.mass
    def vector(moment, power):
        a, d = moment(*args)[4]
        return (b.mu*delta*r**(power-4))[...,None]*(a[...,None]*n + d[...,None]*v)
    wi = vector(gauge_jets.w1, 2)
    yi = vector(gauge_jets.y1, 1)
    # Generated X only goes to X^(3)=mu/r*f. Apply the Newtonian material
    # derivative to that polynomial: f=u*s*(A*w+B*s²+C*u).
    A, B, C = (7*b.nu/10-1/15), -b.nu/2, (2-11*b.nu)/15
    f = u*s*(A*w+B*s**2+C*u)
    dx = (-s*f - u*s*s*(A*w+B*s**2+2*C*u)
          +(w-s**2-u)*u*(A*w+3*B*s**2+C*u)-2*u**2*s**2*A)
    scalar = b.mu/r**2*dx
    coeff = gauge_jets.y2(*args)[4]
    yij = pack_stf(sum(value[...,None,None]*tensor for value,tensor in
                       zip(coeff,(_stf(n,n),_stf(n,v),_stf(v,v)))),2)*(b.mu/r**2)[...,None]
    zi = (b.mu/r**2*gauge_jets.z1(*args)[4][0])[...,None]*np.cross(n,v)
    return np.concatenate((wi,scalar[...,None],yi,yij,zi),axis=-1)


class GaugeOuter(ClockOuter):
    source_shape = (45,)

    def moments(self, state):
        return np.concatenate((super().moments(state),remaining_gauge_primitives(self.binary,state)),axis=-1)


class GaugePanels(ClockPanels):
    groups = ClockPanels.groups + (slice(30,33),slice(33,34),slice(34,37),slice(37,42),slice(42,45))

    def moments(self, state):
        return np.concatenate((super().moments(state),remaining_gauge_primitives(self.binary,state)),axis=-1)


class TraceClockOuter(WeakClockOuter,ClockOuter):
    source_shape = (31,)


class TraceGaugeOuter(WeakClockOuter,GaugeOuter):
    source_shape = (46,)


class TraceClockPanels(WeakClockPanels,ClockPanels):
    pass


class TraceGaugePanels(WeakClockPanels,GaugePanels):
    pass


class LowerFields:
    @property
    def lower_source_index(self):
        return 45 if self.with_gauge else 30 if self.with_clock else 27

    @property
    def weak_count(self):
        return 22+int(self.weak_scattering)

    @property
    def scalar_source_index(self):
        return -1 if self.weak_scattering else 29

    @property
    def source_shape(self):
        return (self.lower_source_index+self.weak_count,)

    @property
    def groups(self):
        return GaugePanels.groups if self.with_gauge else ClockPanels.groups if self.with_clock else Panels.groups

    def base_moments(self,state):
        if self.with_clock:
            base=with_clock_sources(self.binary,state)
            if self.with_gauge:
                base=np.concatenate((base,remaining_gauge_primitives(self.binary,state)),axis=-1)
            return base
        return sources(self.binary,state,True)

    def primitive(self,state):
        lower=lower_primitive(self.binary,state)
        # The constant ADM mass correction multiplies only the leading quadrupole.
        lower[...,5:10]+=self.adm_ratio*lower[...,:5]
        if self.weak_scattering:
            return np.concatenate((lower,trace4(self.binary,state)[...,None]),axis=-1)
        return lower


@dataclass(frozen=True)
class LowerOuter(LowerFields,WeakClockOuter,Outer):
    with_clock: bool = False
    with_gauge: bool = False
    weak_scattering: bool = False


@dataclass(frozen=True)
class LowerPanels(LowerFields,WeakClockPanels,Panels):
    with_clock: bool = False
    with_gauge: bool = False
    weak_scattering: bool = False
    adm_ratio: float = 0.


def low_field(k,outer):
    start=getattr(outer,'lower_source_index',None)
    return lower_channels(k) if start is None else k[start:start+22]


def remaining_gauge_shift(b, y, w, k):
    """Relative log shift from the mass scattering of the other gauge moments at 5PN."""
    wi, scalar, yi, yij, zi = k[:3], k[3], k[4:7], unpack_stf(k[7:12],2), k[12:15]
    delta = (b.m1-b.m2)/b.mass
    return 16*b.G**2*b.mass/(3*b.c**10)*(
        delta*w*(y@wi) + scalar*y + delta/2*(y@y)*yi + (yij@y)/2 - np.cross(y,zi)/2)


def lower_channels(values):
    """Q_N, Q_[2] (already divided by c²), mass octupole, current quadrupole."""
    return np.concatenate((values[..., :10], values[..., 15:27]), axis=-1)


def incoming_primitives(outer, t, scale):
    """Retarded integral of the primitive, through the remote cutoff only."""
    offsets, weights, residual, endpoint, _, _ = outer.source
    samples = residual.copy()
    samples[:outer.nodes] += endpoint
    return (weights * np.log((t - outer.cutoff + offsets) / scale)) @ samples


def incoming_lower(outer, t, scale):
    return lower_channels(incoming_primitives(outer, t, scale))


def low_shift(b, x, field):
    """4PN and 5PN emitter and unequal-mass spatial displacement."""
    quad = unpack_stf(field[:5] + field[5:10], 2)
    octupole = unpack_stf(field[10:17], 3)
    current = unpack_stf(field[17:22], 2)
    delta = (b.m1 - b.m2) / b.mass
    factor = b.G**2 * b.mass / b.c**8
    return factor * (4 * (quad @ x) + delta / b.c**2 * (
        2/9 * np.einsum("ijk,j,k->i", octupole, x, x)
        - 16/9 * np.cross(x, current @ x)))


def low_jacobian(b, x, field):
    quad = unpack_stf(field[:5] + field[5:10], 2)
    octupole = unpack_stf(field[10:17], 3)
    current = unpack_stf(field[17:22], 2)
    eye = np.eye(3)
    current_derivative = (np.cross(eye, current @ x) + np.cross(x, current.T)).T
    delta = (b.m1 - b.m2) / b.mass
    return eye + b.G**2 * b.mass / b.c**8 * (
        4 * quad + delta / b.c**2 * (4/9 * (octupole @ x) - 16/9 * current_derivative))


def reduced_state(b, state):
    """Invert z = y + low_shift(y, L) at the same source time."""
    z, lower = state[:3], state[15:37]
    if state.size == 38:
        z = z - state[37]*state[3:6]
    y = z - low_shift(b, z, lower)
    for _ in range(12):
        delta = np.linalg.solve(low_jacobian(b, y, lower), (y - z) + low_shift(b, y, lower))
        y -= delta
        if np.max(np.abs(delta)) <= 8 * np.finfo(float).eps * max(1., np.max(np.abs(y))):
            return np.r_[y, state[3:15]]
    raise ArithmeticError("The single-field spatial coordinate inversion failed to converge.")


def reduced_moment_contact(b, y, w, k6, k7):
    """Fixed-time contact from varying the unreduced 1PN source quadrupole.

    Arguments match high_shift. Only K7 occurs in this displacement.
    """
    return 4*b.G**2*b.mass*(1-3*b.nu)/(105*b.c**10) * (
        -11*(y@y)*(k7@y) + 17*y*(y@k7@y))


def high_shift(b, y, w, k6, k7):
    """Combined raw-receiver contact, spatial cubic terms and fixed-time clock."""
    return b.G**2 * b.mass * (1 - 3*b.nu) / b.c**10 * (
        26/105 * (y @ y) * (k7 @ y) - 2/105 * y * (y @ k7 @ y)
        - 2/3 * w * (y @ k6 @ y))


def chart_rhs(b, scale, tt_on, match_running, tt_scale, retained, clock_factor, t, state, hist, trial):
    reduced = reduced_state(b, state)
    rate = known.coupled_rhs(b, scale, tt_on, t, reduced, hist, trial, lower_oct=True,
                             match_running=match_running, tt_scale=tt_scale, **retained)
    # D K_p = K_(p+1) on the joined, decaying complete history. Both the
    # committed and trial pieces enter before any Lobatto stage is accepted.
    lower_rate = low_field(get_field(t, hist, trial, scale),hist.incoming)
    dz = low_jacobian(b, reduced[:3], state[15:]) @ rate[:3] + low_shift(b, reduced[:3], lower_rate)
    if clock_factor is not None:
        # State 37 is the time shift (88/9)*C*h4 on this same trial.
        df = clock_factor * get_field(t, hist, trial, tt_scale)[getattr(hist.incoming,'scalar_source_index',29)]
        dz += df * state[3:6] + state[37]*rate[3:6]
        return np.r_[dz, rate[3:], lower_rate, df]
    return np.r_[dz, rate[3:], lower_rate]


@dataclass(frozen=True)
class ChartPanels:
    binary: object
    base: Panels

    def with_stage_rates(self, source, states, width, rates, hist):
        reduced = np.array([reduced_state(self.binary, state) for state in states])
        reduced_rates = rates[:, :15].copy()
        for state, r, base, slope in zip(states, rates, reduced, reduced_rates):
            dz = r[:3] - low_shift(self.binary, base[:3], r[15:37])
            if state.size == 38:
                dz -= r[37]*state[3:6] + state[37]*r[3:6]
            slope[:3] = np.linalg.solve(low_jacobian(self.binary, base[:3], state[15:37]), dz)
        return self.base.with_stage_rates(source, reduced, width, reduced_rates, hist)

    def converged(self, old, new, rtol, states, width):
        return self.base.converged(old, new, rtol,
                                                    np.array([reduced_state(self.binary, states[0])]), width)


def source_at(b, panels, state):
    return panels.moments(reduced_state(b, state))


def field_rates(t, scale, hist):
    """Time derivatives of the K6 and K7 fields for a C0-joined source."""
    delta = t - hist.start
    first, subtracted = hist.incoming.rate_source
    receiver_count=getattr(hist.incoming,'lower_source_index',None) or len(first)
    indices = [0,1,2,3,4,10,11,12,13,14] + list(range(27,min(45,receiver_count)))
    if hasattr(hist.incoming,'ordinary_remote'):
        remote=hist.incoming.ordinary_remote(t,scale,1)[indices]
    else:
        offsets, weights, _, _, duration, _ = hist.incoming.source
        remote = (first[indices] * np.log((delta + duration)/scale)
                  + (weights/(delta + offsets)) @ subtracted[:, indices])
    selected = [panel for panel in hist.panels if panel.start < t]
    if selected:
        starts = np.array([p.start for p in selected])
        ends = np.array([p.end for p in selected])
        coefficients = np.array([p.coefficients[1:][:,indices] for p in selected])
        rates = coefficients * np.array([1.,2.])[None,:,None] / (ends-starts)[:,None,None]
        quadrature = batched_log_weights(starts, ends, t, scale, 1, 2)
        remote += np.einsum("nk,nki->i", quadrature, rates)
    return unpack_stf(remote[:5], 2), unpack_stf(remote[5:10], 2), remote[10:]


@dataclass(frozen=True)
class OneFieldTrajectory:
    binary: object
    orbit: object
    scale: float
    tail_of_tail: bool
    match_running: bool
    tt_scale: float
    scalar_clock: bool
    gauge_multipoles: bool
    matched_mass_terms: bool
    finite_homogeneous_tail: bool
    complete_3pm: bool
    _solution: object
    scattering_clock_factor: float | None = None
    local_chart: object = None

    @property
    def boundaries(self):
        return self._solution.boundaries.copy()

    @property
    def time_span(self):
        return self._solution.boundaries[0],self._solution.boundaries[-1]

    @property
    def history(self):
        return self._solution.checkpoint.history

    def recoil(self,times):
        times=np.asarray(times,dtype=float)
        values=self._solution(times.ravel()).T.reshape(times.shape+(-1,))
        return values[...,6:9],values[...,9:12],values[...,12:15]

    @property
    def weak_lower_source(self):
        return getattr(self._solution.checkpoint.history.incoming,'lower_source_index',None) is not None

    @property
    def scalar_scattering(self):
        return self.scattering_clock_factor is not None

    @cached_property
    def _joined_quadrupole(self):
        from .ordinary_high_jet import JoinedQuadrupole
        return JoinedQuadrupole(self)

    @cached_property
    def _coordinate_primitives(self):
        from .ordinary_clock_jet import RetardedCoordinatePrimitives
        return RetardedCoordinatePrimitives(self)

    def _event(self, t, state, *, include_scattering_clock=True, consistent_high_source=False, direct_primitives=False):
        b = self.binary
        h = self._solution.checkpoint.history
        reduced = reduced_state(b, state)
        y, w = reduced[:3], reduced[3:6]
        k = get_field(t, h, None, self.scale)
        k6, k7 = unpack_stf(k[:5], 2), unpack_stf(k[10:15], 2)
        ordinary=self.local_chart is None or self.local_chart.ordinary_tail
        x, v = known.physical(b, t, reduced, h, self.scale, self.tail_of_tail, lower_oct=True,
                              match_running=self.match_running, tt_scale=self.tt_scale,ordinary=ordinary)
        rate = known.coupled_rhs(b, self.scale, self.tail_of_tail, t, reduced, h, None, lower_oct=True,
                                 match_running=self.match_running, tt_scale=self.tt_scale,
                                 matched_mass_terms=self.matched_mass_terms,
                                 finite_homogeneous_tail=self.finite_homogeneous_tail,
                                 complete_3pm=self.complete_3pm,local_chart=self.local_chart)
        dk6, dk7, dclock = field_rates(t, self.scale, h)
        if consistent_high_source:
            jet=self._joined_quadrupole.fields(t)
            k6,k7,dk7=(unpack_stf(q,2) for q in jet)
            dk6=k7
            if hasattr(h.incoming,'onset_jets'):
                # K7 is the regular emitter integral. The receiver differentiates
                # K6 including its lower-limit term, and K7 with its own term.
                q6_start=unpack_stf(h.incoming.onset_jets[0][:5],2)
                age=t-h.incoming.orbit.boundaries[0]
                k7=k7-q6_start*np.log(age/self.scale)
                dk7=dk7-q6_start/age
        eps = 1.e-25
        # The BBFM harmonic equations and source multipoles already use the
        # coordinate shift in Larrouturou et al. (arXiv:2110.02240), Eq. (7).
        # Reconstructing the original unshifted metric's worldline would undo
        # their 4PN tail and the same-radius, same-clock 1PN continuation.
        published_tail_chart = self.local_chart is not None and self.local_chart.uses_matched_tail_map
        high = reduced_moment_contact if published_tail_chart else high_shift
        high_rate = high(b, y+1j*eps*rate[:3], w+1j*eps*rate[3:6],
                               k6+1j*eps*dk6, k7+1j*eps*dk7).imag / eps
        lower=state[15:37]
        dlower=low_field(k,h.incoming)
        if direct_primitives:
            readback=self._coordinate_primitives.fields(t,self.scale)
            lower,dlower=readback[:,:22]
        if not published_tail_chart:
            x = x + low_shift(b, y, lower)
            v = v + (low_jacobian(b, y, lower) - np.eye(3)) @ rate[:3] + low_shift(b, y, dlower)
        if self.scalar_clock and not published_tail_chart:
            x = x + scalar_clock_shift(b, y, w, k[27:], h.incoming.adm_ratio)
            v = v + scalar_clock_shift(b, y+1j*eps*rate[:3], w+1j*eps*rate[3:6],
                                       k[27:30]+1j*eps*dclock[:3],h.incoming.adm_ratio).imag/eps
        if self.gauge_multipoles and not published_tail_chart:
            x = x + remaining_gauge_shift(b, y, w, k[30:])
            v = v + remaining_gauge_shift(b, y+1j*eps*rate[:3], w+1j*eps*rate[3:6],
                                          k[30:45]+1j*eps*dclock[3:18]).imag/eps
        if include_scattering_clock and self.scattering_clock_factor is not None:
            df = self.scattering_clock_factor * get_field(t, h, None, self.tt_scale)[getattr(h.incoming,'scalar_source_index',29)]
            f=state[37]
            if direct_primitives and h.incoming.weak_scattering:
                clocks=readback if self.tt_scale==self.scale else self._coordinate_primitives.fields(t,self.tt_scale)
                f,df=self.scattering_clock_factor*clocks[:,-1]
            x = x + f*w
            v = v + df*w + f*rate[3:6]
        if ordinary:
            return x + high(b, y, w, k6, k7), v + high_rate
        return x, v

    def state_in_reduced_chart(self, times):
        """Evaluate the same orbit in the reference model's source coordinates."""
        return self._states(times, self._reduced_event)

    def _reduced_event(self, t, state):
        return known.physical(self.binary, t, reduced_state(self.binary, state),
                              self._solution.checkpoint.history, self.scale, self.tail_of_tail,
                              lower_oct=True, match_running=self.match_running, tt_scale=self.tt_scale,
                              ordinary=self.local_chart is None or self.local_chart.ordinary_tail)

    def state(self, times, *, consistent_high_source=None):
        """Original-chart state at source times.

        With consistent_high_source=True a single retarded STF emitter yields
        K6, K7 and their velocity tangents. This is an algebraic receiver on
        the accepted orbit and leaves its reduced phase-space source intact.
        """
        if consistent_high_source is None and self.local_chart is not None:
            return self.state_from_history(times)
        return self._states(times,partial(self._event,consistent_high_source=bool(consistent_high_source)))

    def phasing(self,times=None,*,azimuth_reference=None):
        """Measure the unwrapped source-time orbital azimuth and the radial turning events."""
        from .phasing import orbital_phasing
        return orbital_phasing(self,times,azimuth_reference=azimuth_reference)

    def state_from_history(self,times):
        """Unprimed position and velocity from the archived C1 coordinate sources.

        Directly evaluates the low regular field and its clock on the entire
        causal prefix, and uses a single STF emitter for the high receiver.
        The underlying auxiliary orbit always uses its own integrated chart.
        """
        if not self.weak_lower_source:
            raise ValueError('state_from_history needs an orbit with weak_lower_source=True.')
        return self._states(times,partial(self._event,consistent_high_source=True,direct_primitives=True))

    def _states(self, times, event):
        times = np.asarray(times, dtype=float)
        if not times.size or not np.isfinite(times).all():
            raise ValueError("At least one finite source time is required.")
        states = self._solution(times.ravel()).T
        x, v = zip(*(event(t, state) for t, state in zip(times.ravel(), states)))
        shape = (*times.shape, 3)
        return np.asarray(x).reshape(shape), np.asarray(v).reshape(shape)


def evolve_ordinary_single_field(binary, orbit, stop, *, scale=None, tail_of_tail=True,
                                 rtol=3e-10, atol=None, max_step=None, remote_nodes=32,
                                 match_log_running=True, tail_of_tail_scale=None, scalar_clock=False,
                                 gauge_multipoles=False, matched_mass_terms=False,
                                 finite_homogeneous_tail=False, complete_3pm=False, scalar_scattering=False, weak_clock_source=True, weak_lower_source=True,
                                 local_chart=None,parallel_orbit=False):
    """Evolve the known-sector orbit in the unprimed one-field log receiver representation.

    No averaging or post-adiabatic expansion. Initial data refer to the same
    reduced-chart incoming binary as evolve_known_sectors. The change includes
    the 4PN displacement and its 1PN transport. The finite subtraction stays
    as in that reference experiment. scalar_clock adds the log of the M×W
    generic-minus-canonical time shift from arXiv:2304.11186 Eq. (2.36)
    through j=1, using the same trial/committed source history. Other gauge
    multipoles entering this mass-scattering logarithm at 5PN are included
    with gauge_multipoles=True (implies scalar_clock). The finite local parts
    and other interactions need separate matching. scalar_scattering=True
    advances the additional 5.5PN M²×W temporal log at the fixed
    tail_of_tail_scale=2*r0/c. A C1 Hermite primitive R4_N uses the actual
    source flow. weak_clock_source=False selects the historical explicit R5_N
    prescription, equivalent at this grade. weak_lower_source similarly
    retains C1 transport of the combined quadrupole through 1PN and the
    Newtonian octupole/current terms in the low spatial displacement.
    """
    from .finite_phasing import FinitePhasingPast,finite_outer
    finite=isinstance(orbit,FinitePhasingPast)
    matched_incoming = not finite and getattr(local_chart, "uses_matched_tail_map", False)
    if not isinstance(orbit, ParabolicOrbit) and not ((finite or isinstance(orbit,IncomingOrbit)) and local_chart is not None):
        raise TypeError("Use a parabolic incoming orbit or select a local chart for a hyperbolic incoming orbit.")
    if not isinstance(orbit,ParabolicOrbit) and not all((gauge_multipoles,scalar_scattering,weak_clock_source,weak_lower_source)):
        raise ValueError("A nonparabolic direct chart uses the ADM-corrected C1 emitter, gauge and clock histories.")
    unit = binary.G * binary.mass / binary.c**3
    scale = unit if scale is None else scale
    tt_scale = scale if tail_of_tail_scale is None else tail_of_tail_scale
    max_step = 1.e5*unit if max_step is None else max_step
    atol = rtol/100 if atol is None else atol
    if (not np.isfinite([stop, scale, tt_scale, rtol, atol, max_step]).all()
            or stop <= orbit.cutoff or min(scale, tt_scale, rtol, atol, max_step) <= 0):
        raise ValueError("A later finite stop and positive finite time scales and tolerances are required.")
    if isinstance(remote_nodes, bool) or not isinstance(remote_nodes, (int, np.integer)) or remote_nodes < 2:
        raise ValueError("The incoming quadrature needs an integer node count of at least two.")
    if local_chart is not None:
        from .local_reaction_chart import LocalReactionChart
        if not isinstance(local_chart,LocalReactionChart):
            raise TypeError("Supply a LocalReactionChart.")
        if ((matched_incoming and not (weak_lower_source and weak_clock_source and scalar_scattering and gauge_multipoles))
                or tail_of_tail!=local_chart.cubic_tail or match_log_running or matched_mass_terms or finite_homogeneous_tail or complete_3pm
                or orbit.harmonic_scale!=orbit.second_harmonic_scale
                or not np.isclose(tt_scale,2*orbit.harmonic_scale/binary.c,rtol=4e-15,atol=0)):
            raise ValueError("The grade-11 chart uses equal SH/IR lengths, its fixed compact cut, and one local force.")
    if not finite:
        _, prefix = orbit.prepare(binary,center_through_1pn=local_chart is not None)
        identity,recoil=prefix.quadrupole.identity,prefix.recoil_state()
    scalar_clock = scalar_clock or gauge_multipoles
    has_clock_source = scalar_clock or scalar_scattering
    envelope=GaugeOuter if gauge_multipoles else ClockOuter if has_clock_source else Outer
    emitter=GaugePanels if gauge_multipoles else ClockPanels if has_clock_source else Panels
    if scalar_scattering and weak_clock_source:
        envelope=TraceGaugeOuter if gauge_multipoles else TraceClockOuter
        emitter=TraceGaugePanels if gauge_multipoles else TraceClockPanels
    outer=envelope(binary,orbit,remote_nodes,scale,True,True,True)
    panels=emitter(binary,True)
    if weak_lower_source:
        weak=scalar_scattering and weak_clock_source
        outer=LowerOuter(binary,orbit,remote_nodes,scale,local_chart is None or local_chart.ordinary_tail,
                         True,True,has_clock_source,gauge_multipoles,weak)
        if finite:
            _,outer=finite_outer(binary,orbit,remote_nodes,scale)
            identity,recoil=orbit.identity,outer.recoil()
        elif matched_incoming:
            from .matched_incoming import make_matched_outer
            outer=make_matched_outer(binary,orbit,remote_nodes,scale,local_chart)
        panels=LowerPanels(binary,True,has_clock_source,gauge_multipoles,weak,outer.adm_ratio)
    history = CompressedPanelHistory.from_history(PanelHistory(orbit.cutoff, outer.source_shape, identity,
                                                                incoming=outer))
    lower = outer.initial_weak(scale)[:22] if weak_lower_source else incoming_lower(outer,orbit.cutoff,scale)
    y, w = np.split(outer.source[-1], 2)
    state = np.r_[y + low_shift(binary, y, lower), w, recoil, lower]
    clock_factor = None
    if scalar_scattering:
        from .scalar_clock_scattering import clock_coefficient
        # W_N = mu*D(x.x)/6. The factor converts W_N^(4) to -R^(5).
        clock_factor = -6*clock_coefficient(binary)/binary.mu
        if weak_clock_source:
            clock_factor=-clock_coefficient(binary) if local_chart is None or local_chart.cubic_tail else 0.
            time_shift=clock_factor*outer.initial_clock(tt_scale)
        else:
            time_shift=clock_factor*incoming_primitives(outer,orbit.cutoff,tt_scale)[29]
        state[:3] += time_shift*w
        state = np.r_[state,time_shift]
    if matched_incoming:
        from .matched_incoming import match_initial_state
        state=match_initial_state(binary,orbit,state,history,local_chart,scale,tt_scale,clock_factor)
    checkpoint = AcceptedHistory(state, history, min(max_step, 1.e4*unit))
    retained = dict(matched_mass_terms=matched_mass_terms, finite_homogeneous_tail=finite_homogeneous_tail,
                    complete_3pm=complete_3pm,local_chart=local_chart)
    sol = integrate_hereditary(partial(chart_rhs, binary, scale, tail_of_tail, match_log_running, tt_scale, retained, clock_factor),
                               partial(source_at, binary, panels), checkpoint, stop, rtol, atol, max_step,
                               interpolate_source=ChartPanels(binary, panels),parallel_orbit=parallel_orbit)
    return OneFieldTrajectory(binary, orbit, scale, tail_of_tail, match_log_running, tt_scale, scalar_clock, gauge_multipoles,
                              matched_mass_terms, finite_homogeneous_tail, complete_3pm, sol, clock_factor,local_chart)


def evolve_3pn_phasing(binary, orbit, stop, *, chart, rtol=3e-10, atol=None, max_step=None,
                       remote_nodes=32, ordinary_scale=None, parallel_orbit=False):
    """Evolve a parabolic, hyperbolic or explicit finite past in a specified 5.5PN radiation chart.

    FinitePhasingPast supplies both emitter phase-space vectors and the finite
    convolution origin. The two body harmonic lengths and the multipolar IR length share one
    value. The incoming, accepted, and implicit trial history feed the
    ordinary and cubic tails, both momentum fluxes, and the C1 coordinate
    fields. state_from_history evaluates the original-chart position and
    velocity at source time. The chosen chart fixes the local finite terms.
    """
    from .local_reaction_chart import LocalReactionChart
    if not isinstance(chart,LocalReactionChart):
        raise TypeError("Evolve with an explicitly specified LocalReactionChart.")
    return evolve_ordinary_single_field(binary,orbit,stop,scale=ordinary_scale,tail_of_tail=chart.cubic_tail,
             tail_of_tail_scale=2*orbit.harmonic_scale/binary.c,match_log_running=False,
             gauge_multipoles=True,scalar_scattering=True,weak_clock_source=True,weak_lower_source=True,
             local_chart=chart,rtol=rtol,atol=atol,max_step=max_step,remote_nodes=remote_nodes,parallel_orbit=parallel_orbit)

def evolve_requested_phasing(binary,initial_state,prehistory,time_span,accuracy,parallel_orbit):
    """Validate the join on eccpn.evolve, using the initial coordinates of the selected past."""
    from .finite_phasing import FinitePhasingPast
    from .phasing_restart import resume_3pn_phasing
    start,stop=map(float,time_span)
    if isinstance(prehistory,OneFieldTrajectory):
        if (prehistory.binary!=binary or prehistory.local_chart!=accuracy.chart or prehistory.time_span[1]!=start or prehistory.history.incoming.nodes!=accuracy.remote_nodes
                or (accuracy.ordinary_scale is not None and accuracy.ordinary_scale!=prehistory.scale)):
            raise ValueError("Restart at the accepted cut with its original binary, chart and subtraction.")
        expected=prehistory.state_from_history(start)
    else:
        if not isinstance(prehistory,(ParabolicOrbit,IncomingOrbit,FinitePhasingPast)) or prehistory.cutoff!=start:
            raise ValueError("Supply an incoming or explicitly finite orbit ending at the requested initial time.")
        expected=(prehistory.state(start) if isinstance(prehistory,FinitePhasingPast)
                  else prehistory.state_at(binary,start))
    if initial_state is not None:
        actual=np.array([initial_state.position,initial_state.velocity],dtype=float)
        if actual.shape!=(2,3) or not np.allclose(actual,expected,rtol=3e-14,atol=1e-15):
            raise ValueError("The initial coordinates must agree with the declared source history at the join.")
    if isinstance(prehistory,OneFieldTrajectory):
        return resume_3pn_phasing(prehistory,stop,rtol=accuracy.rtol,atol=accuracy.atol,
                                  max_step=accuracy.max_step,parallel_orbit=parallel_orbit)
    return evolve_3pn_phasing(binary,prehistory,stop,chart=accuracy.chart,rtol=accuracy.rtol,atol=accuracy.atol,
                              max_step=accuracy.max_step,remote_nodes=accuracy.remote_nodes,
                              ordinary_scale=accuracy.ordinary_scale,parallel_orbit=parallel_orbit)
