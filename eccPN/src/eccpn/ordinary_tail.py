"""Causal radiative-root building blocks for the next-to-leading ordinary mass tail.

The response is the universal logarithm at a fixed subtraction time. Local
matching terms and the monopole-root response are separate parts of the action.
The native SH evolution uses its calibrated force in dynamics.py.
"""

from dataclasses import dataclass

import numpy as np

from .generated import ordinary_tail_quadrupole as generated
from .multipoles import _state_quantities, _stf
from .newtonian_moments import newtonian_source_jets


def _coefficients(binary, x, v, derivative, evaluator, grades):
    radius, n, s, w, u, v = _state_quantities(binary, x, v)
    return _evaluate_coefficients(binary, derivative, evaluator, grades, radius, n, s, w, u, v)


def _evaluate_coefficients(binary, derivative, evaluator, grades, radius, n, s, w, u, v):
    basis = (_stf(n, n), _stf(n, v), _stf(v, v))
    values = evaluator(u, s, w, binary.nu, 0., 0.)
    norm = binary.mu * radius[..., None, None] ** (2 - derivative)
    return {
        grade: norm / binary.c**grade * sum(np.asarray(coef)[..., None, None] * tensor
                                             for coef, tensor in zip(row, basis))
        for grade, row in zip(grades, values)
    }


def quadrupole_tail_jet(binary, x, v, derivative):
    """Return the Newtonian and 1PN grades of the sixth or seventh source derivative."""
    if derivative not in (6, 7):
        raise ValueError("The ordinary-tail quadrupole jet supports derivatives six and seven.")
    evaluator = generated.derivative_6 if derivative == 6 else generated.derivative_7
    return _coefficients(binary, x, v, derivative, evaluator, (0, 2))


def quadrupole_primitive_rate(binary, x, v, position_rate, velocity_rate):
    """Differentiate both primitive grades along the actual phase-space tangent.

    Their sum recovers the 1PN pointwise seventh derivative when the same 1PN
    equations are used and re-expanded. The motion used here can have higher
    PN terms and can be the interpolated accepted orbit.
    """
    _state_quantities(binary, x, v)
    dx, dv = np.asarray(position_rate), np.asarray(velocity_rate)
    if dx.shape != np.shape(x) or dv.shape != np.shape(v) or not (np.isfinite(dx).all() and np.isfinite(dv).all()):
        raise ValueError("The phase-space tangent must have matching finite Cartesian components.")
    step = 1.e-24
    xc, vc = np.asarray(x) + 1j*step*dx, np.asarray(v) + 1j*step*dv
    # Holomorphic Euclidean products give the directional derivative without subtraction.
    radius = np.sqrt(np.sum(xc*xc, axis=-1))
    n = xc/radius[..., None]
    values = _evaluate_coefficients(binary, 6, generated.derivative_6, (0, 2), radius, n,
                                    np.sum(n*vc, axis=-1), np.sum(vc*vc, axis=-1),
                                    binary.G*binary.mass/radius, vc)
    return {grade: value.imag/step for grade, value in values.items()}


def sixth_derivative_insertion(binary, x, v):
    """Return (a_1PN . partial_v) Q_N^(6) in the dimensions of Q^(7)."""
    return _coefficients(binary, x, v, 7, generated.derivative_6_insertion, (2,))[2]


@dataclass(frozen=True)
class OrdinaryTailKernels:
    """Log convolutions of the specified moments, all at one fixed subtraction time.

    Each rate is the derivative of the convolution itself, including the early
    boundary contribution for a finite past. quadrupole_1pn includes its c^-2.
    """
    quadrupole: np.ndarray
    quadrupole_rate: np.ndarray
    quadrupole_1pn: np.ndarray
    octupole: np.ndarray
    current_quadrupole: np.ndarray
    current_quadrupole_rate: np.ndarray


def ordinary_tail_sources(binary, x, v):
    """Sources of the radiative-root logarithms, in repository STF sign conventions.

    For a finite start, use quadrupole_rate and current_quadrupole_rate as the
    interior derivative sources and add the start terms when forming rates.
    """
    higher = newtonian_source_jets(binary, x, v, highest_derivative=9, highest_rank=3)
    quad = quadrupole_tail_jet(binary, x, v, 7)
    return OrdinaryTailKernels(quad[0], higher["M2"][0][8], quad[2],
                               higher["M3"][0][9], higher["S2"][0][7], higher["S2"][0][8])


def _one_pn_quadrupole_response(binary, x, v, kernel, rate):
    """Euler derivative of the 1PN orbital quadrupole coupled to an external STF kernel."""
    r = np.linalg.norm(x)
    u = binary.G * binary.mass / r
    nu = binary.nu
    a = -u * x / r**2
    s, w = x @ v, v @ v
    kx, kv = kernel @ x, kernel @ v
    dx, dv = rate @ x, rate @ v
    xx, xv, vv = x @ kx, x @ kv, v @ kv
    av, au = 29 * (1 - 3 * nu) / 42, (8 * nu - 5) / 7
    b, c = -4 * (1 - 3 * nu) / 7, 11 * (1 - 3 * nu) / 21
    gradient = (2 * (av * w + au * u) * kx - au * u * xx * x / r**2
                + b * (v * xv + s * kv) + 2 * c * x * vv)
    momentum_rate = (2 * av * (a * xx + v * (2*xv + x @ dx))
                     + b * (v*xv + x*(vv + a @ kx + x @ dv) + (w + x @ a)*kx + s*(kv + dx))
                     + 2*c*(2*s*kv + r**2 * (kernel @ a + dv)))
    return gradient - momentum_rate


def ordinary_tail_log_response(binary, x, v, kernels, *, adm_mass_correction):
    """Return absolute 4PN and 5PN logarithmic radiative-root accelerations.

    This evaluates a specific far-zone action in relative orbital variables;
    it is useful independently of the finite SH near-zone matching. Supply the
    1PN contribution to ADM mass in mass units including c^-2, fixed by the
    past. The finite EFT constants, monopole root and coordinate matching have
    to accompany this response before it can be used as a complete SH force.
    """
    x, v = np.asarray(x, dtype=float), np.asarray(v, dtype=float)
    r = np.linalg.norm(x)
    if (x.shape != (3,) or v.shape != (3,) or not np.isfinite(np.r_[x, v, adm_mass_correction]).all()
            or r == 0):
        raise ValueError("Supply a finite Cartesian state, nonzero separation and finite ADM correction.")
    n = x / r
    u = binary.G * binary.mass / r
    nu = binary.nu
    delta = (binary.m1 - binary.m2) / binary.mass
    kx = kernels.quadrupole @ x
    # Invert the velocity Hessian of the conservative 1PN relative Lagrangian.
    hessian_kx = ((1-3*nu) / 2 * ((v @ v) * kx + 2*v*(v @ kx))
                  + u * ((3+nu) * kx + nu*n*(n @ kx)))
    root = _one_pn_quadrupole_response(binary, x, v, kernels.quadrupole, kernels.quadrupole_rate)
    prefactor = -4 * binary.G**2 * binary.mass / (5 * binary.c**8)
    q4 = 2 * prefactor * kx
    q5 = prefactor * (2 * kernels.quadrupole_1pn @ x
                      + 2 * (adm_mass_correction / binary.mass) * kx
                      + (root - 2 * hessian_kx) / binary.c**2)
    octupole_root = -3*delta*np.einsum("ijk,j,k->i", kernels.octupole, x, x)
    j, jdot = kernels.current_quadrupole, kernels.current_quadrupole_rate
    current_root = -delta * (j @ np.cross(x, v) + 2*np.cross(v, j @ x)
                             + np.cross(x, jdot @ x + j @ v))
    common = 4 * binary.G**2 * binary.mass / binary.c**10
    return {8: q4, 10: q5 + common*(octupole_root/189 - (16/45)*current_root)}


def _packed_sources(binary, x, v):
    from .compact_moments import pack_stf

    src = ordinary_tail_sources(binary, x, v)
    return np.concatenate((pack_stf(src.quadrupole, 2), pack_stf(src.quadrupole_rate, 2),
                           pack_stf(src.quadrupole_1pn, 2), pack_stf(src.octupole, 3),
                           pack_stf(src.current_quadrupole, 2), pack_stf(src.current_quadrupole_rate, 2)))


@dataclass(frozen=True)
class _IncomingOrdinarySources:
    cutoff: float
    times: np.ndarray
    weights: np.ndarray
    sources: np.ndarray
    endpoint: np.ndarray
    source_shape = (32,)

    def at_cutoff(self):
        return self.endpoint

    def integral(self, time, scale, power):
        return (self.weights*np.log((time-self.times)/scale)**power) @ self.sources


def ordinary_tail_panel(binary, start, end, states):
    """Interpolate the force sources at the two ends and the midpoint of one step."""
    from .hereditary import _interpolate
    from .history import SourcePanel

    if len(states) != 3:
        raise ValueError("Three state pairs at start, midpoint and end are required.")
    return SourcePanel(start, end, _interpolate([_packed_sources(binary, *state) for state in states]))


def build_ordinary_tail_history(binary, cuts, state, *, identity, incoming, nodes=48):
    """Use accepted SH states and a physical incoming orbit or an explicit finite start.

    Passing incoming=None specifies zero radiation before cuts[0]. A supplied
    IncomingOrbit or ParabolicOrbit provides its own past states to minus infinity.
    """
    from .history import PanelHistory
    from .incoming import incoming_grid

    cuts = np.asarray(cuts, dtype=float)
    if cuts.ndim != 1 or not len(cuts) or not np.isfinite(cuts).all() or np.any(np.diff(cuts) <= 0):
        raise ValueError("The source cuts must be finite and increasing.")
    remote = None
    if incoming is not None:
        if incoming.cutoff != cuts[0] or not isinstance(nodes, (int, np.integer)) or nodes < 1:
            raise ValueError("The incoming orbit must end at the first cut and use positive quadrature order.")
        times, weights = incoming_grid(nodes, incoming.cutoff, incoming.time_origin)
        data = np.stack([_packed_sources(binary, *incoming.state_at(binary, t)) for t in times])
        remote = _IncomingOrdinarySources(cuts[0], times, weights, data,
                                          _packed_sources(binary, *incoming.state_at(binary, cuts[0])))
    panels = []
    before = _packed_sources(binary, *state(cuts[0]))
    from .hereditary import _interpolate
    from .history import SourcePanel

    for start, end in zip(cuts[:-1], cuts[1:]):
        middle = _packed_sources(binary, *state((start+end)/2))
        after = _packed_sources(binary, *state(end))
        panels.append(SourcePanel(start, end, _interpolate((before, middle, after))))
        before = after
    return PanelHistory(cuts[0], (32,), identity, tuple(panels), incoming=remote)


def ordinary_tail_kernels_from_history(history, time, scale, *, trial=None):
    """Convolve all radiative-root kernels, including rate boundary terms at a join."""
    from .compact_moments import unpack_stf

    if history.source_shape != (32,):
        raise ValueError("An ordinary-tail source history is required.")
    log = history.integral(time, scale, trial=trial)
    panel = history.panels[0] if history.panels else trial
    if panel is not None:
        jump = panel.coefficients[0].copy()
        if history.incoming is not None:
            jump -= history.incoming.at_cutoff()
        for k, rate in ((0, 5), (22, 27)):
            delta = jump[k:k+5]
            if np.any(delta):
                if time == history.start:
                    raise ValueError("The rate of the log tail at a nonzero initial jump is singular.")
                log[rate:rate+5] += np.log((time-history.start)/scale)*delta
    return OrdinaryTailKernels(unpack_stf(log[:5], 2), unpack_stf(log[5:10], 2),
                               unpack_stf(log[10:15], 2), unpack_stf(log[15:22], 3),
                               unpack_stf(log[22:27], 2), unpack_stf(log[27:32], 2))
