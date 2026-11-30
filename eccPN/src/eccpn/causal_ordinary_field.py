"""Ordinary-tail radiative-root continuation, fixed subtraction time for the 5PN part.

The root is a documented far-zone action subtotal. The SH local finite near-zone
and monopole-root matching are independent inputs. All packed primitives are
evaluated on the same auxiliary phase flow on accepted and current trial panels.
"""
from dataclasses import dataclass
from functools import cached_property

import numpy as np
from .compact_moments import pack_stf,unpack_stf
from .conventions import SH_LOCAL_TAIL_MODEL
from .dynamics import acceleration
from .generated import linear_rr_source_jets as generated
from .local_force import higher_local_acceleration
from .multipoles import _stf
from .ordinary_tail import OrdinaryTailKernels,ordinary_tail_log_response
from .ordinary_tail_completion import _packed_primitives
from .recoil import recoil_accelerations,recoil_fluxes
from .tails import local_dynamical_tail
from .tail_parts import _grid


def coefficient(binary):
    return -8*binary.G**2*binary.mass/(5*binary.c**8)


def offsets_weights(distance, nodes):
    z,w = _grid(nodes)
    return (np.r_[distance*z**4,distance/(1-z)],
            np.r_[4*distance*w*z**3,distance*w/(1-z)**2])


def weak_log(delay, scale, offsets, weights, subtracted, endpoint, duration):
    return (np.log((delay+duration)/scale)*endpoint
            +np.tensordot(weights/(delay+offsets),subtracted,axes=1))

# P_5,N and P_5,[2], P_6,N (receiver), P_8,M3, P_6,S2.
# The emitted quadrupole is differentiated on the actual flow. At 1PN this
# includes D1 acting inside the lower-order derivatives once.
def sources(b,state,lower_oct=False):
    x,v=state[...,:3],state[...,3:6]
    r=np.sqrt(np.sum(x*x,axis=-1))
    n=x/r[...,None]
    u=b.G*b.mass/r
    s,w=np.sum(n*v,axis=-1),np.sum(v*v,axis=-1)
    rows=generated.M2_5(u,s,w,b.nu,0.,0.,0.)
    basis=(_stf(n,n),_stf(n,v),_stf(v,v))
    q5=[pack_stf(sum(np.asarray(f)[...,None,None]*tensor for f,tensor in zip(row,basis)),2)
        *(b.mu/r**3/b.c**(2*j))[...,None] for j,row in enumerate(rows[:2])]
    high=_packed_primitives(b,x,v)
    octupole=high[...,10:17]
    if lower_oct:
        from .projection import stf_tensor
        rows=generated.M3_7(u,s,w,b.nu,0.,0.,0.)[0]
        raw=sum(val[...,None,None,None]*np.einsum("...i,...j,...k->...ijk",*([n]*(3-j)+[v]*j))
                for j,val in enumerate(rows))
        ranked=stf_tensor(raw.real,3)
        if np.iscomplexobj(raw):
            ranked=ranked+1j*stf_tensor(raw.imag,3)
        octupole=pack_stf(ranked,3)*(b.mu*(b.m2-b.m1)/(b.mass*r**4))[...,None]
    return np.concatenate((*q5,high[...,:5],octupole,high[...,17:]),axis=-1)


def receiver_momentum(b,x,v,Q,J):
    """Coefficient of the field derivative in the far-zone EL covector."""
    nu=b.nu
    a=29*(1-3*nu)/42
    k=-4*(1-3*nu)/7
    j=11*(1-3*nu)/21
    Qx=Q@x
    quad=(2*a*v*(x@Qx)+k*(x*(v@Qx)+(v@x)*Qx)+2*j*(x@x)*(Q@v))
    delta=(b.m1-b.m2)/b.mass
    return 4*b.G**2*b.mass/b.c**10*(quad/5 + (16/45)*delta*np.cross(x,J@x))


def split(values):
    return (unpack_stf(values[0:5],2),unpack_stf(values[5:10],2),unpack_stf(values[10:15],2),
            unpack_stf(values[15:22],3),unpack_stf(values[22:27],2))


def octupole_momentum(b,k,x,y):
    factor=-4*b.G**2*(b.m1-b.m2)/(63*b.c**10)
    return factor*np.einsum("ijk,j,k->i",k,x,y)


def velocity_shift(b,x,w,k,p,scale,enabled,lower_oct=False,adm_ratio=0.):
    k0,k1,Q,O,J=split(k)
    H=k0-np.log(2*np.linalg.norm(x)/(b.c*scale))*unpack_stf(p[:5],2)
    shift=coefficient(b)*(H@x)
    if enabled:
        shift += coefficient(b)*((k1+adm_ratio*k0)@x)+receiver_momentum(b,x,w,Q,J)
        if lower_oct:
            shift+=octupole_momentum(b,O,x,x)
    return shift,H


@dataclass(frozen=True)
class Outer:
    binary: object
    orbit: object
    nodes: int
    scale: float
    enabled: bool
    lower_oct: bool=False
    join_rates: bool=False
    source_shape=(27,)

    def moments(self, state):
        return sources(self.binary, state, self.lower_oct)

    @property
    def cutoff(self):
        return self.orbit.cutoff

    @cached_property
    def adm_ratio(self):
        return self.orbit.conserved_charges(self.binary)[0][2]/self.binary.mass

    def states(self,times):
        return np.stack([np.concatenate(self.orbit.state_at(self.binary,t)) for t in times])

    def provisional(self,t):
        duration=self.orbit.time_origin-t
        offsets,weights=offsets_weights(duration,self.nodes)
        states=self.states(np.r_[t,t-offsets])
        values=self.moments(states)
        p=values[0]
        remote=values[1:].copy()
        remote[:self.nodes]-=p
        k=weak_log(0.,self.scale,offsets,weights,remote,p,duration)
        state=states[0].copy()
        shift,_=velocity_shift(self.binary,state[:3],state[3:],k,p,self.scale,self.enabled,self.lower_oct,self.adm_ratio)
        state[3:] -= shift
        return state

    @cached_property
    def source(self):
        duration=self.orbit.time_origin-self.cutoff
        offsets,weights=offsets_weights(duration,self.nodes)
        states=np.stack([self.provisional(t) for t in np.r_[self.cutoff,self.cutoff-offsets]])
        values=self.moments(states)
        p=values[0]
        remote=values[1:].copy()
        remote[:self.nodes]-=p
        return offsets,weights,remote,p,duration,states[0]

    def incoming_tangent(self, time, dt):
        """Auxiliary position/velocity and their incoming-side derivatives."""
        samples=np.stack([self.provisional(time-j*dt) for j in range(5)])
        derivative=np.array([25.,-48.,36.,-16.,3.])@samples/(12*dt)
        derivative[:3]=self.orbit.state_at(self.binary,time)[1]
        return samples[0],derivative

    @cached_property
    def rate_source(self):
        # Differentiate the outer auxiliary orbit before the retarded integral.
        # A one-sided fourth-order stencil stays entirely inside the physical past.
        times=self.cutoff-np.r_[0.,self.source[0]]
        h=np.finfo(float).eps**.2*(self.orbit.time_origin-times)
        slopes=[]
        for t,dt in zip(times,h):
            state,tangent=self.incoming_tangent(t,dt)
            eps=1e-24
            slopes.append(self.moments(state+1j*eps*tangent).imag/eps)
        data=np.stack(slopes)
        tail=data[1:].copy()
        tail[:self.nodes]-=data[0]
        return data[0],tail

    def integral(self,t,scale,power):
        offsets,weights,values,p,duration,_=self.source
        if power==0:
            return p.copy()
        if power!=1 or t<self.cutoff:
            raise ValueError("The far-zone response needs a covered retarded logarithm.")
        return weak_log(t-self.cutoff,scale,offsets,weights,values,p,duration)


@dataclass(frozen=True)
class Panels:
    binary: object
    lower_oct: bool=False

    groups = (slice(0,5),slice(5,10),slice(10,15),slice(15,22),slice(22,27))

    def moments(self, state):
        return sources(self.binary, state, self.lower_oct)

    def with_stage_rates(self,source,states,width,rates,history):
        # Holomorphic directional derivative in phase space. Finite differences
        # in retarded time would amplify errors in the receiver rates.
        eps=1e-25
        moments=self.moments(states[:,:6]+1j*eps*rates[:,:6])
        values,derivatives=moments.real,moments.imag/eps
        left=derivatives[0]
        if history.end==history.start and history.incoming.join_rates:
            left=history.incoming.rate_source[0]
        if history.end>history.start:
            panel=history.covering_panel(history.end) if hasattr(history,"covering_panel") else history.panels[-1]
            left=panel.coefficients.sum(axis=0)
        right=derivatives[-1]
        secant=(values[-1]-values[0])/width
        return np.stack((left,6*secant-4*left-2*right,3*(left+right)-6*secant))

    def converged(self,old,new,rtol,states,width):
        p=self.moments(states[0,:6])
        for sl in self.groups:
            bound=64*np.finfo(float).eps*np.max(np.abs(p[sl]))/width
            if np.max(np.abs((new-old)[:,sl])) > bound+rtol*np.max(np.abs(new[:,sl])):
                return False
        return True


def get_field(t,h,trial,scale):
    key=("ordinary roots",t,scale)
    if key not in h._parts_cache:
        h._parts_cache[key]=h._committed_integral(t,scale,1)
    k=h._parts_cache[key]
    if trial is not None and t>trial.start:
        k=k+trial.integral(t,scale,1)
    return k


def rhs(b,scale,enabled,t,state,history,trial,*,lower_oct=False,formal_recoil=False):
    x,w=state[:3],state[3:6]
    k=get_field(t,history,trial,scale)
    p=sources(b,state[:6],lower_oct)
    ratio=history.incoming.adm_ratio
    shift,H=velocity_shift(b,x,w,k,p,scale,enabled,lower_oct,ratio)
    v=w+shift
    leading,nxt,center=recoil_fluxes(b,x,v)
    orbit=history.incoming.orbit
    scales=(orbit.harmonic_scale,orbit.second_harmonic_scale)
    local=sum(acceleration(b,x,v,SH_LOCAL_TAIL_MODEL))+sum(higher_local_acceleration(b,x,v,scales))
    if formal_recoil:
        from .recoil import center_flux_1pn
        local+=recoil_accelerations(b,x,v,state[6:9],0.,center)[0]
        center=center+center_flux_1pn(b,x,v)
    else:
        local+=sum(recoil_accelerations(b,x,v,state[6:9],state[9:12],center))
    local+=local_dynamical_tail(b,x,v)
    c4=coefficient(b)
    dw=local+c4*((x@v)/(x@x)*(unpack_stf(p[:5],2)@x)-H@v)
    if enabled:
        k0,H1,Q,O,J=split(k)
        zero=np.zeros((3,3))
        kernels=OrdinaryTailKernels(Q,zero,zero,np.zeros_like(O) if lower_oct else O,J,zero)
        # The fixed ADM correction multiplies the Newtonian emitter. Its
        # derivative is carried by velocity_shift, like the 1PN emitter.
        extra=ordinary_tail_log_response(b,x,v,kernels,adm_mass_correction=0.)[10]
        a_N=-b.G*b.mass*x/np.linalg.norm(x)**3
        eps=1e-25
        transport=receiver_momentum(b,x+1j*eps*v,v+1j*eps*a_N,Q,J).imag/eps
        dw+=extra-transport-c4*((H1+ratio*k0)@v)
        if lower_oct:
            dw-=2*octupole_momentum(b,O,x,v)
    return np.r_[v,dw,leading,nxt,state[6:9]+state[9:12]+center]
