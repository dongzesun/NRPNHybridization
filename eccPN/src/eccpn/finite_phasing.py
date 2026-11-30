"""Finite-start direct phasing from explicitly supplied source phase space and inherited recoil."""
from dataclasses import dataclass
from functools import cached_property
from hashlib import sha256

import numpy as np
from scipy.interpolate import CubicSpline

from .history import batched_log_weights
from .ordinary_single_field import LowerPanels


@dataclass(frozen=True)
class FinitePhasingPast:
    """Finite radiation history in the dynamical emitter coordinates (y,w).

    state(t) returns the two Cartesian vectors entering sources(b,(y,w)).
    The hereditary integrals start at boundaries[0]. inherited_recoil holds
    Pi7, Pi9 and Gamma at that same start, in the evolution's physical units.
    The ADM mass increment includes c^-2. The common harmonic and IR length
    fixes the local chart and the cubic-tail cut. identity identifies the
    entire supplied prefix, including the state sampler.
    """
    boundaries: tuple
    state: object
    adm_mass_correction: float
    harmonic_scale: float
    inherited_recoil: tuple
    identity: str
    current_dipole: tuple | None = None

    def __post_init__(self):
        cuts=np.asarray(self.boundaries,dtype=float)
        recoil=np.asarray(self.inherited_recoil,dtype=float)
        if (cuts.ndim!=1 or len(cuts)<2 or not np.isfinite(cuts).all() or not (np.diff(cuts)>0).all()
                or recoil.shape!=(3,3) or not np.isfinite(recoil).all() or not callable(self.state)
                or not isinstance(self.identity,str) or not self.identity
                or not np.isfinite([self.adm_mass_correction,self.harmonic_scale]).all() or self.harmonic_scale<=0):
            raise ValueError("Supply finite increasing cuts, a source orbit, explicit ADM, three recoil vectors, length and identity.")
        if self.current_dipole is not None:
            spin=np.asarray(self.current_dipole,dtype=float)
            if spin.shape!=(3,) or not np.isfinite(spin).all():
                raise ValueError('Supply a finite Cartesian conserved current dipole.')
            object.__setattr__(self,'current_dipole',tuple(map(float,spin)))
        object.__setattr__(self,'boundaries',tuple(map(float,cuts)))
        object.__setattr__(self,'inherited_recoil',tuple(tuple(map(float,row)) for row in recoil))

    def sample_grid(self, nodes):
        """Sample each prescribed interval uniformly, including the final join once."""
        cuts = self.boundaries
        panels = [np.linspace(a, b, nodes, endpoint=False) for a, b in zip(cuts, cuts[1:])]
        return np.r_[np.concatenate(panels), cuts[-1]]

    @property
    def cutoff(self):
        return self.boundaries[-1]

    @property
    def second_harmonic_scale(self):
        return self.harmonic_scale


class FiniteOuter(LowerPanels):
    def __init__(self,binary,orbit,nodes,scale):
        super().__init__(binary,True,True,True,True,orbit.adm_mass_correction/binary.mass)
        self.orbit,self.nodes,self.scale=orbit,nodes,scale
        self.join_rates=True
        self.cutoff=orbit.cutoff

    def sample(self,t):
        y,w=self.orbit.state(float(t))
        result=np.asarray((y,w),dtype=float)
        if result.shape!=(2,3) or not np.isfinite(result).all() or not np.linalg.norm(result[0])>0:
            raise ValueError('A finite source must return two finite Cartesian vectors at nonzero separation.')
        return result.ravel()

    @cached_property
    def spline(self):
        # Resolution is per caller-supplied interval. Both one-sided early
        # source slopes and the joined source use this same smooth interpolant.
        grid = self.orbit.sample_grid(self.nodes)
        states=np.stack([self.sample(t) for t in grid])
        values=np.concatenate((self.base_moments(states),self.primitive(states)),axis=1)
        return CubicSpline(grid,values,axis=0,extrapolate=False)

    @cached_property
    def fingerprint(self):
        digest=sha256(self.orbit.identity.encode("utf-8"))
        for value in (self.spline.x,self.spline.c,self.orbit.inherited_recoil,
                      [self.orbit.adm_mass_correction,self.orbit.harmonic_scale],self.sample(self.cutoff)):
            digest.update(np.asarray(value,dtype="<f8").tobytes())
        if self.orbit.current_dipole is not None:
            digest.update(np.asarray(self.orbit.current_dipole,dtype="<f8").tobytes())
        return digest.hexdigest()

    def log_integral(self,t,scale,order,columns):
        spline=self.spline.derivative(order)
        edges=spline.x
        starts,ends=edges[:-1],edges[1:]
        width=np.diff(edges)
        coeff=spline.c[::-1,:,columns]
        if coeff.ndim!=3 or t<self.cutoff:
            raise ValueError('Use a covered receiver time and a group of source channels.')
        weights=batched_log_weights(starts,ends,t,scale,1,len(coeff))
        scale_powers=width[None,:]**np.arange(len(coeff))[:,None]
        return np.einsum('ij,ji,jik->k',weights,scale_powers,coeff)

    @cached_property
    def onset_jets(self):
        start=self.orbit.boundaries[0]
        return self.spline(start,1),self.spline(start,2)

    def onset_force(self,b,t,scale,tt_scale,x,*,ordinary=True,cubic=True):
        """Undo emitter product-rule endpoints and retain the original BFW metric's two boundary terms."""
        from .causal_ordinary_field import coefficient,octupole_momentum
        from .causal_log_field import A,normalization
        from .compact_moments import unpack_stf
        p1,p2=self.onset_jets
        duration=t-self.orbit.boundaries[0]
        log=np.log(duration/scale)
        q0,q1=unpack_stf(p1[:5],2),unpack_stf(p1[5:10],2)
        octupole=unpack_stf(p1[15:22],3)
        # The leading force uses log(c*tau/2r); the 1PN correction uses its fixed cut.
        leading_log=np.log(duration*b.c/(2*np.linalg.norm(x)))
        moments=leading_log*q0
        if ordinary:
            moments=moments+log*(q1+self.adm_ratio*q0)
        force=-coefficient(b)*(moments@x)
        if ordinary:
            force-=log*octupole_momentum(b,octupole,x,x)
        if not cubic:
            return force
        # The drift map gives A*D²K6 and B*DK6. The finite metric gives
        # A*K8+B*K7-832*b7/225+B*b6, b_p = K'_p - K_(p+1).
        b7=unpack_stf(p2[:5],2)*np.log(duration/tt_scale)
        return force+normalization(b)*(((-832/225-A)*b7-A*q0/duration)@x)

    def ordinary_remote(self,t,scale,derivative):
        """The finite integral of P' log and its first two time derivatives after joining."""
        group=slice(0,self.lower_source_index)
        result=self.log_integral(t,scale,1+derivative,group)
        delay=t-self.orbit.boundaries[0]
        if derivative:
            result+=self.spline(self.orbit.boundaries[0],derivative)[group]*np.log(delay/scale)
        if derivative==2:
            result+=self.spline(self.orbit.boundaries[0],1)[group]/delay
        return result

    def weak_remote(self,t,scale):
        group=slice(self.lower_source_index,None)
        start=self.orbit.boundaries[0]
        return np.stack((self.log_integral(t,scale,1,group),
                         self.log_integral(t,scale,2,group)+self.spline(start,1)[group]*np.log((t-start)/scale)))

    def integral(self,t,scale,power):
        if t<self.cutoff or not scale>0:
            raise ValueError('Use a positive subtraction time after the source join.')
        if power==1:
            return np.r_[self.ordinary_remote(t,scale,0),self.weak_remote(t,scale)[1]]
        if power==0:
            edge=self.spline(self.cutoff)
            start=self.spline(self.orbit.boundaries[0])
            return np.r_[(edge-start)[:self.lower_source_index],self.spline(self.cutoff,1)[self.lower_source_index:]]
        raise ValueError('This receiver supports constant and logarithmic force kernels.')

    @cached_property
    def rate_source(self):
        raw=self.spline(self.cutoff,1)
        return np.r_[raw[:self.lower_source_index],self.spline(self.cutoff,2)[self.lower_source_index:]],None

    @property
    def source(self):
        # Generic initialization uses the sixth entry for the emitter state.
        return None,None,None,None,None,self.sample(self.cutoff)

    def initial_weak(self,scale):
        return self.weak_remote(self.cutoff,scale)[0]

    def initial_clock(self,scale):
        return self.initial_weak(scale)[-1]

    def recoil(self):
        from .recoil import center_flux_1pn,recoil_fluxes
        z,weights=np.polynomial.legendre.leggauss(self.nodes)
        cuts=self.orbit.boundaries
        times=np.concatenate([(a+b)/2+(b-a)*z/2 for a,b in zip(cuts,cuts[1:])])
        quadrature=np.concatenate([(b-a)*weights/2 for a,b in zip(cuts,cuts[1:])])
        states=np.stack([self.sample(t) for t in times])
        y,w=states[:,:3],states[:,3:]
        f7,f9,fg=recoil_fluxes(self.binary,y,w)
        p7,p9,gamma=np.asarray(self.orbit.inherited_recoil)
        gamma=gamma+(self.cutoff-cuts[0])*(p7+p9)
        gamma+=quadrature@(fg+center_flux_1pn(self.binary,y,w)+(self.cutoff-times)[:,None]*(f7+f9))
        return np.r_[p7+quadrature@f7,p9+quadrature@f9,gamma]


def finite_outer(binary,orbit,nodes,scale):
    if not isinstance(orbit,FinitePhasingPast):
        raise TypeError('A finite restart requires the original FinitePhasingPast.')
    return orbit,FiniteOuter(binary,orbit,nodes,scale)
