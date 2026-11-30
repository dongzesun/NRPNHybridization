"""Assemble the local and hereditary reaction forces on one causal history.

Each term is inserted at its established grade. Cross-products retained by
this particular numerical continuation have no independent PN accuracy.
"""
from dataclasses import dataclass, field
from functools import partial

import numpy as np
from . import causal_log_field as tt
from .compact_moments import unpack_stf
from .conventions import NONLINEAR_5PN_SECTORS
from .history import batched_log_weights
from .local_force import harmonic_2pm_5p5pn
from .nonlinear_force import sh_nonlinear_5pn_terms
from .causal_ordinary_field import get_field,rhs,sources,velocity_shift


def running_field(b,position,field,primitive,scale):
    """Retain the determined local scale derivative at the reference length |x|."""
    length=np.linalg.norm(position)
    lam=np.log(b.c*scale/length)
    return field+lam*primitive,lam


def logarithm_transport(b,y,w,p,q6):
    """Finite product-rule terms in T(lambda P) - lambda T(P) on the Newtonian orbit."""
    radius_squared=y@y
    first=-(y@w)/radius_squared
    second=2*first**2-((w@w)-b.G*b.mass/np.sqrt(radius_squared))/radius_squared
    return tt.normalization(b)*(tt.A*((2*first*q6+second*p)@y)+tt.B*first*(p@w))


def coupled_rhs(b,scale,tail_of_tail,t,state,history,trial,*,lower_oct=False,match_running=False,tt_scale=None,
                matched_mass_terms=False,finite_homogeneous_tail=False,complete_3pm=False,local_chart=None):
    ordinary = local_chart is None or local_chart.ordinary_tail
    result=rhs(b,scale,ordinary,t,state,history,trial,lower_oct=lower_oct,formal_recoil=local_chart is not None)
    y,w=state[:3],state[3:6]
    v=result[:3].copy()
    if local_chart is None:
        result[3:6]+=harmonic_2pm_5p5pn(b,y,v)
    else:
        if matched_mass_terms or complete_3pm or finite_homogeneous_tail or match_running:
            raise ValueError("The grade-11 chart contains the local PM rows and uses a fixed compact cut.")
        from .tail_of_tail import tail_of_tail_compact_cut_acceleration
        length=history.incoming.orbit.harmonic_scale
        if "local_5p5pn" in local_chart.sectors:
            result[3:6]+=local_chart.acceleration(b,y,v,state[6:9],state[9:12],length)
        if local_chart.cubic_tail:
            result[3:6]+=tail_of_tail_compact_cut_acceleration(b,y,v,include_contact=not local_chart.uses_matched_tail_map)
    if hasattr(history.incoming,"onset_force"):
        result[3:6]+=history.incoming.onset_force(b,t,scale,tt_scale,y,ordinary=ordinary,cubic=tail_of_tail)
    if matched_mass_terms:
        from .harmonic_mass_sectors import harmonic_mass_sectors_5p5pn
        result[3:6]+=harmonic_mass_sectors_5p5pn(b,y,v,include_g6_balance=True)
    if complete_3pm:
        from .harmonic_mass_sectors import harmonic_3pm_5p5pn
        result[3:6]+=harmonic_3pm_5p5pn(b,y,v,linear_only=matched_mass_terms)
    if finite_homogeneous_tail:
        from .tail_of_tail import tail_of_tail_homogeneous_acceleration
        result[3:6]+=tail_of_tail_homogeneous_acceleration(b,y,v)
    nonlinear = NONLINEAR_5PN_SECTORS if local_chart is None else tuple(
        k for k in NONLINEAR_5PN_SECTORS if k in local_chart.sectors)
    result[3:6]+=sum(sh_nonlinear_5pn_terms(b,y,v,nonlinear).values())
    if tail_of_tail:
        subtraction=scale if tt_scale is None else tt_scale
        k=unpack_stf(get_field(t,history,trial,subtraction)[:5],2)
        if match_running:
            from .tails import sixth_quadrupole
            p=unpack_stf(sources(b,state[:6],lower_oct)[:5],2)
            k,_=running_field(b,y,k,p,subtraction)
            # d²(lambda P) and d(lambda P) in the field transformation induce
            # finite terms. Subtract them to retain precisely lambda*T_N(P).
            q6=sixth_quadrupole(b,state[:6])
            result[3:6]-=logarithm_transport(b,y,w,p,q6)
        dy,dw=tt.log_field_drift(b,y,w,k)
        result[:3]+=dy
        result[3:6]+=dw
    return result


def kdot(t,scale,h):
    # Differentiate the analytic remote primitive. On the recent panels
    # integrate by parts once. At an interior seam F is continuous.
    # All physical observations here have t strictly beyond the incoming cut.
    delta=t-h.start
    if delta<0 or (delta==0 and not h.incoming.join_rates):
        raise ValueError("The unjoined outer derivative requires a strictly later observation.")
    if hasattr(h.incoming,'ordinary_remote'):
        remote=h.incoming.ordinary_remote(t,scale,1)[:5]
    elif h.incoming.join_rates:
        offsets,weights,values,p,duration,_=h.incoming.source
        first,subtracted=h.incoming.rate_source
        remote=first[:5]*np.log((delta+duration)/scale)+(weights/(delta+offsets))@subtracted[:,:5]
    else:
        offsets,weights,values,p,duration,_=h.incoming.source
        remote=p[:5]/(delta+duration) - (weights/(delta+offsets)**2)@values[:,:5]
    panels=h.panels
    starts=np.array([a.start for a in panels])
    count=np.searchsorted(starts,t,side="left")
    if count==0:
        return unpack_stf(remote,2)
    selected=panels[:count]
    ends=np.array([a.end for a in selected])
    widths=ends-starts[:count]
    coefficients=np.asarray([a.coefficients[1:,:5] for a in selected])
    rates=coefficients*np.array([1.,2.])[None,:,None]/widths[:,None,None]
    w=batched_log_weights(starts[:count],ends,t,scale,1,2)
    boundary=0. if h.incoming.join_rates else panels[0].coefficients[0,:5]*np.log(delta/scale)
    return unpack_stf(remote+boundary+np.einsum("nk,nki->i",w,rates),2)


def physical(b,t,state,h,scale,tt_on,velocity=True,*,lower_oct=False,match_running=False,tt_scale=None,ordinary=True):
    y,w=state[:3],state[3:6]
    k=get_field(t,h,None,scale)
    p=sources(b,state[:6],lower_oct)
    shift,_=velocity_shift(b,y,w,k,p,scale,ordinary,lower_oct,h.incoming.adm_ratio)
    ydot=w+shift
    if not tt_on:
        return y,ydot
    subtraction=scale if tt_scale is None else tt_scale
    K=unpack_stf((k if subtraction==scale else get_field(t,h,None,subtraction))[:5],2)
    P=unpack_stf(p[:5],2)
    if match_running:
        K,lam=running_field(b,y,K,P,subtraction)
    alpha=tt.normalization(b)*tt.A
    x=y+alpha*(K@y)
    if not velocity:
        return x,None
    ydot+=tt.log_field_drift(b,y,w,K)[0]
    rate=kdot(t,subtraction,h)
    if match_running:
        rate+=lam*unpack_stf(h.value(t)[:5],2)-(y@ydot)/(y@y)*P
    return x,ydot+alpha*(rate@y+K@ydot)


@dataclass(frozen=True)
class KnownSectorTrajectory:
    """Retained-sector Cartesian orbit in SH source coordinates and time."""
    binary: object
    orbit: object
    scale: float
    tail_of_tail: bool
    match_running: bool
    tt_scale: float
    _solution: object = field(repr=False)
    matched_mass_terms: bool = False
    finite_homogeneous_tail: bool = False
    complete_3pm: bool = False

    @property
    def boundaries(self):
        return self._solution.boundaries.copy()

    def state(self,times):
        """Return x_SH and v_SH at scalar or array source times on the computed segment."""
        times=np.asarray(times,dtype=float)
        if not times.size or not np.isfinite(times).all():
            raise ValueError("At least one finite source time is required.")
        states=self._solution(times.ravel()).T
        hist=self._solution.checkpoint.history
        positions,velocities=zip(*(physical(self.binary,t,s,hist,self.scale,self.tail_of_tail,lower_oct=True,
                                            match_running=self.match_running,tt_scale=self.tt_scale)
                                   for t,s in zip(times.ravel(),states)))
        shape=(*times.shape,3)
        return np.array(positions).reshape(shape),np.array(velocities).reshape(shape)


def evolve_known_sectors(binary,orbit,stop,*,scale=None,tail_of_tail=True,rtol=3e-10,atol=None,
                         max_step=None,remote_nodes=32,match_log_running=True,tail_of_tail_scale=None,
                         matched_mass_terms=False,finite_homogeneous_tail=False,complete_3pm=False):
    """Integrate the partially matched ordinary-tail, nonlinear, 2PM and optional log sectors.

    Supply an eccentric zero-energy incoming ParabolicOrbit. Both SH coordinate
    lengths follow the orbit. The subtraction time of the unpaired finite part
    defaults to Gm/c^3. The returned angle or position is conditional on the
    chosen sectors and on their continuation beyond the calculated PN order.
    The default includes the determined SH scale derivative with |x| as
    its reference length. matched_mass_terms adds the determined 48 pure-orbital
    mass coefficients at G³–G⁶. finite_homogeneous_tail selects the FP_B finite
    M²I2 boundary field and its Newtonian superpotential in the same convention.
    complete_3pm adds the full G³ term, counting the shared high-mass rows once.
    Finite near-zone constants still require matching.
    """
    from .causal_ordinary_field import Outer,Panels
    from .compressed_history import CompressedPanelHistory
    from .hereditary import AcceptedHistory,integrate_hereditary
    from .history import PanelHistory
    from .incoming import ParabolicOrbit

    if not isinstance(orbit,ParabolicOrbit):
        raise TypeError("This ordinary-tail source model requires a zero-energy ParabolicOrbit.")
    unit=binary.G*binary.mass/binary.c**3
    scale=unit if scale is None else scale
    tt_scale=scale if tail_of_tail_scale is None else tail_of_tail_scale
    max_step=1e5*unit if max_step is None else max_step
    atol=rtol/100 if atol is None else atol
    if (not np.isfinite([stop,scale,tt_scale,rtol,atol,max_step]).all() or stop<=orbit.cutoff
            or min(scale,tt_scale,rtol,atol,max_step)<=0):
        raise ValueError("A later finite stop and positive finite time scales and tolerances are required.")
    if isinstance(remote_nodes,bool) or not isinstance(remote_nodes,(int,np.integer)) or remote_nodes<2:
        raise ValueError("The incoming quadrature needs an integer node count of at least two.")
    _,prefix=orbit.prepare(binary)
    outer=Outer(binary,orbit,remote_nodes,scale,True,True,True)
    history=CompressedPanelHistory.from_history(PanelHistory(orbit.cutoff,(27,),prefix.quadrupole.identity,incoming=outer))
    state=np.r_[outer.source[-1],prefix.recoil_state()]
    cp=AcceptedHistory(state,history,min(max_step,1e4*unit))
    sol=integrate_hereditary(partial(coupled_rhs,binary,scale,tail_of_tail,lower_oct=True,
                                     match_running=match_log_running,tt_scale=tt_scale,
                                     matched_mass_terms=matched_mass_terms,finite_homogeneous_tail=finite_homogeneous_tail,
                                     complete_3pm=complete_3pm),
                             partial(sources,binary,lower_oct=True),cp,stop,rtol,atol,max_step,
                             interpolate_source=Panels(binary,True))
    return KnownSectorTrajectory(binary,orbit,scale,tail_of_tail,match_log_running,tt_scale,sol,
                                 matched_mass_terms,finite_homogeneous_tail,complete_3pm)
