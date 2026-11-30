"""One causal on-path completion for every ordinary-tail radiative-root response kernel."""

import numpy as np

from .compact_moments import pack_stf, unpack_stf
from .generated import linear_rr_source_jets, ordinary_tail_quadrupole
from .multipoles import _stf
from .ordinary_tail import OrdinaryTailKernels, _evaluate_coefficients
from .ordinary_tail_primitive import _grid, _state_and_rate
from .projection import stf_tensor


def _packed_primitives(binary, x, v):
    """P=(I2_N^(6), I2_[2]^(6), I3_N^(8), J2_N^(6)) for real or analytically extended states."""
    r = np.sqrt(np.sum(x*x, axis=-1))
    n = x/r[...,None]
    s, w, u = np.sum(n*v, axis=-1), np.sum(v*v, axis=-1), binary.G*binary.mass/r
    quad = _evaluate_coefficients(binary, 6, ordinary_tail_quadrupole.derivative_6, (0,2), r,n,s,w,u,v)
    args = (u,s,w,binary.nu,0.,0.,0.)
    oct_coefs = linear_rr_source_jets.M3_8(*args)[0]
    current_coefs = linear_rr_source_jets.S2_6(*args)[0]
    orient = (binary.m2-binary.m1)/binary.mass
    oct_raw = 0.
    for k, f in enumerate(oct_coefs):
        legs = [n]*(3-k)+[v]*k
        oct_raw += f[...,None,None,None]*np.einsum("...i,...j,...k->...ijk", *legs)
    octuple = stf_tensor(oct_raw.real, 3)
    if np.iscomplexobj(oct_raw):
        octuple = octuple + 1j*stf_tensor(oct_raw.imag, 3)
    octuple *= (binary.mu*orient/r**5)[...,None,None,None]
    h = np.cross(n,v)
    current = (binary.mu*orient/r**4)[...,None,None]*sum(
        f[...,None,None]*_stf(arg,h) for arg,f in zip((n,v),current_coefs))
    return np.concatenate([pack_stf(quad[0],2), pack_stf(quad[2],2),
                           pack_stf(octuple,3), pack_stf(current,2)], axis=-1)


def _value_and_rate(binary, solution, samples, *, left_limit=False):
    x,v,dx,dv = _state_and_rate(solution, samples)
    if left_limit:
        # The left derivative at an accepted end uses only its causal past.
        i = np.searchsorted(solution.boundaries, samples[0])
        if i and i < len(solution.boundaries) and solution.boundaries[i] == samples[0]:
            c = solution.dense[i-1]
            dy = (c[1]+2*c[2]+3*c[3])/(solution.boundaries[i]-solution.boundaries[i-1])
            dx,dv = dy[None,:3],dy[None,3:6]
    step = 1.e-24
    value = _packed_primitives(binary, x+1j*step*dx, v+1j*step*dv)
    return value.real, value.imag/step


def _remote(binary, orbit, time, order, initial):
    """Integrate the far primitive and its derivative including a possible join jump."""
    z,w = _grid(order)
    past = time-orbit.cutoff
    width = orbit.time_origin-orbit.cutoff
    # Factor the exact constant endpoint before integrating either kernel.
    # A small time since the join produces a narrow, integrable boundary layer.
    cuts = [0.,width]
    edge = past
    while edge < width/2:
        cuts.append(edge)
        edge *= 2
    cuts = np.sort(cuts)
    intervals = np.diff(cuts)
    delay = np.r_[(cuts[:-1,None]+intervals[:,None]*z).ravel(),width/(1-z)]
    weights = np.r_[(intervals[:,None]*w).ravel(),width*w/(1-z)**2]
    data = [orbit.state_at(binary,orbit.cutoff-d) for d in delay]
    x,v = (np.stack(a) for a in zip(*data))
    p = _packed_primitives(binary,x,v)
    endpoint = _packed_primitives(binary,*orbit.state_at(binary,orbit.cutoff))
    p[:-order] -= endpoint
    integrand = weights/(past+delay)
    k = endpoint*np.log1p(width/past) + integrand@p
    dk = (initial-endpoint)/past + endpoint/(past+width) - (integrand/(past+delay))@p
    return k,dk


def on_path_ordinary_tail_kernels(binary, solution, time, scale, lag, *, order=8, incoming_order=64):
    """Evaluate every fixed-scale log on the same accepted trajectory.

    The completion uses dP/dt for each causal source and the distributional
    time derivative of its log for the receiving-side kernel rates. P is given
    by _packed_primitives. Observations are strictly later than the first cut.
    A finite start integrates the regular causal source derivative from that cut.
    A physical incoming branch supplies its full past. The returned two I2
    source components refer to the chosen primitives and are to be added.
    """
    if (not np.isfinite([time,scale,lag]).all() or min(scale,lag) <= 0
            or any(not isinstance(n,(int,np.integer)) or n < 2 for n in (order,incoming_order))):
        raise ValueError("Use a finite cut, positive lag and scale and quadrature orders of at least two.")
    times = solution.boundaries
    start = times[0]
    if not start < time <= times[-1]:
        raise ValueError("The observation must follow the first cut and lie on the accepted trajectory.")
    split = max(time-lag,start)
    delay = time-split
    pt,rt = _value_and_rate(binary,solution,np.array([time]),left_limit=True)
    pt,rt = pt[0],rt[0]
    k, dk = pt*np.log(delay/scale), rt*np.log(delay/scale)
    y0 = solution([start])[:,0]
    p0 = _packed_primitives(binary,y0[:3],y0[3:6])
    incoming = solution.checkpoint.history.incoming
    duration = time-start
    if incoming is None:
        k -= p0*np.log(duration/scale)
    else:
        orbit = getattr(incoming,"orbit",None)
        if orbit is None or orbit.cutoff != start:
            raise ValueError("The same physical orbit must meet the accepted trajectory at its first cut.")
        far,far_rate = _remote(binary,orbit,time,incoming_order,p0)
        k += far
        dk += far_rate
    z,w = _grid(order)
    for a,b,near in ((start,split,False),(split,time,True)):
        if b <= a:
            continue
        base = np.r_[a,times[(times>a) & (times<b)],b]
        more = []
        for lower,upper in zip(base[:-1],base[1:]):
            dist = time-upper
            while dist > 0 and 2*dist < time-lower:
                dist *= 2
                more.append(time-dist)
        cuts = np.unique(np.r_[base,more])
        width = np.diff(cuts)
        # Delays computed from the upper end retain accuracy on long trajectories.
        offset = width[:,None]*z
        tau = ((time-cuts[1:])[:,None]+offset).ravel()
        q,qdot = _value_and_rate(binary,solution,(cuts[1:,None]-offset).ravel())
        if near:
            q -= pt
            qdot -= rt
        weight = (width[:,None]*w).ravel()/tau
        k += weight@q
        dk += weight@qdot
    return OrdinaryTailKernels(unpack_stf(k[:5],2),unpack_stf(dk[:5],2),unpack_stf(k[5:10],2),
                               unpack_stf(k[10:17],3),unpack_stf(k[17:],2),unpack_stf(dk[17:],2))
