"""Pull prescribed asymptotic SH phase space back to the matched dynamical variables."""
from dataclasses import dataclass
from functools import cached_property, lru_cache
from types import SimpleNamespace
import numpy as np

from . import causal_log_field as cubic
from .causal_ordinary_field import offsets_weights, velocity_shift, weak_log
from .compact_moments import unpack_stf
from .ordinary_single_field import LowerOuter, OneFieldTrajectory, low_shift, reduced_moment_contact, reduced_state
from .ordinary_clock_jet import trace4
from .scalar_clock_scattering import clock_coefficient
from .multipoles import _stf


def _fifth_quadrupole(binary, states):
    """The Newtonian emitter P5, extended analytically to complex states."""
    x, v = states[..., :3], states[..., 3:]
    r = np.sqrt(np.sum(x*x, axis=-1))
    n = x/r[..., None]
    s, w = np.sum(n*v, axis=-1), np.sum(v*v, axis=-1)
    u = binary.G*binary.mass/r
    return (binary.mu*binary.G*binary.mass/r**4)[..., None, None]*(
        (210*s**3-90*s*w)[..., None, None]*_stf(n,n)
        + (-240*s*s-16*u+48*w)[..., None, None]*_stf(n,v)
        + (60*s)[..., None, None]*_stf(v,v))


@dataclass(frozen=True)
class MatchedIncoming(LowerOuter):
    ordinary_enabled: bool = True
    cubic_enabled: bool = True

    def _correction(self, time):
        """Invert the position and tangent on the whole prescribed physical past.

        Evaluate correction integrals on the supplied asymptote, whose replacement
        by the auxiliary track in an already first-order radiation field enters
        beyond the retained force grades. The final join uses its committed fields.
        """
        duration = self.orbit.time_origin - time
        offsets, weights = offsets_weights(duration, self.nodes)
        times = time - np.r_[0., offsets]
        b = self.binary
        physical = np.array([self.orbit.state_at(b,t,include_acceleration=True) for t in times])
        states = physical[:,:2].reshape(len(times),6)
        directions = physical[:,1:].reshape(len(times),6)
        y, w, acc = physical[0]
        moments = self.base_moments(states)

        def history(values, cut):
            residual = values[1:].copy()
            residual[:self.nodes] -= values[0]
            return weak_log(0., cut, offsets, weights, residual, values[0], duration)

        scale_cubic = 2*self.orbit.harmonic_scale/b.c
        eps=1.e-25
        rate_state = states+1j*eps*directions
        if self.ordinary_enabled or self.cubic_enabled:
            fifth_rate = _fifth_quadrupole(b,rate_state).imag/eps
        fields = history(moments, self.scale)
        velocity, _ = velocity_shift(b,y,w,fields,moments[0],self.scale,self.ordinary_enabled,True,self.adm_ratio)
        position = np.zeros(3)
        tangent = np.zeros(3)
        if self.ordinary_enabled:
            k7 = history(fifth_rate,self.scale)
            # D^2 P5 along the prescribed orbit. The second derivative uses the
            # same one-sided source stencil as JoinedQuadrupole on a fresh join.
            step = np.finfo(float).eps**(1/6)*(self.orbit.time_origin-times)
            curves = [_fifth_quadrupole(b,states)]
            for j in range(1,6):
                curves.append(_fifth_quadrupole(b,self.states(times-j*step)))
            fifth_second = np.tensordot([45.,-154.,214.,-156.,61.,-10.],curves,axes=1)/(12*step[:,None,None]**2)
            k8 = history(fifth_second,self.scale)
            position = reduced_moment_contact(b,y,w,None,k7)
            tangent = reduced_moment_contact(b,y+1j*eps*w,w+1j*eps*acc,None,k7+1j*eps*k8).imag/eps
        if self.cubic_enabled:
            k6 = unpack_stf(history(moments[:,:5],scale_cubic),2)
            dk6 = history(fifth_rate,scale_cubic)
            c = cubic.normalization(b)
            position = position + c*cubic.A*(k6@y)
            tangent = tangent + c*((cubic.B-cubic.A)*(k6@w)+cubic.A*(dk6@y))
            scalar = trace4(b,rate_state)
            f,df=-clock_coefficient(b)*history(np.stack((scalar.real,scalar.imag/eps),axis=1),scale_cubic)
            position = position + f*w
            tangent = tangent + df*w + f*acc
        return states[0],np.r_[position,velocity+tangent]

    @cached_property
    def _samples(self):
        # The outer emitter and its C1 clock share their exact incoming samples.
        return lru_cache(maxsize=24*self.nodes+32)(self._correction)

    def provisional(self, time):
        physical,correction=self._samples(float(time))
        return physical-correction

    def incoming_tangent(self, time, dt):
        physical,correction=self._samples(float(time))
        samples=np.stack([self._samples(float(time-j*dt))[1] for j in range(5)])
        correction_rate=np.array([25.,-48.,36.,-16.,3.])@samples/(12*dt)
        _,velocity,acceleration=self.orbit.state_at(self.binary,time,include_acceleration=True)
        return physical-correction,np.r_[velocity,acceleration]-correction_rate


def make_matched_outer(binary, orbit, nodes, scale, chart):
    return MatchedIncoming(binary,orbit,nodes,scale,chart.ordinary_tail,True,True,True,True,True,
                           chart.ordinary_tail,chart.cubic_tail)


def match_initial_state(binary,orbit,state,history,chart,scale,tt_scale,clock_factor):
    """Solve for the integrated state giving the supplied SH event at the join."""
    t=orbit.cutoff
    solution=SimpleNamespace(checkpoint=SimpleNamespace(history=history),boundaries=np.array([t]))
    trajectory=OneFieldTrajectory(binary,orbit,scale,chart.cubic_tail,False,tt_scale,True,True,
                                  False,False,False,solution,clock_factor,chart)
    target=np.stack(orbit.state_at(binary,t))
    result=state.copy()
    reduced=reduced_state(binary,result)
    tol=8*np.finfo(float).eps
    for _ in range(12):
        event=np.stack(trajectory._event(t,result,consistent_high_source=True))
        error=target-event
        if np.all(np.max(np.abs(error),axis=1)<=tol*np.maximum(1.,np.max(np.abs(target),axis=1))):
            return result
        reduced[:6]+=error.ravel()
        y,w=reduced[:3],reduced[3:6]
        result[:3]=y+low_shift(binary,y,result[15:37])
        result[3:6]=w
        if result.size==38:
            result[:3]+=result[37]*w
    raise ArithmeticError("The matched asymptotic position and tangent did not converge at the join.")
