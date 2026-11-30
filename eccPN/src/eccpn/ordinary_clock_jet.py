"""Causal Hermite source primitives for the ordinary spatial displacement and scalar clock."""
from functools import cached_property

import numpy as np

from .causal_ordinary_field import Outer, weak_log


def trace4(binary, state):
    x,v=state[..., :3],state[..., 3:6]
    r=np.sqrt(np.sum(x*x,axis=-1))
    u=binary.G*binary.mass/r
    s=np.sum(x*v,axis=-1)/r
    return 2*u/r**2*(u+3*s*s-np.sum(v*v,axis=-1))


class WeakFields:
    weak_count = 1
    scalar_source_index = -1
    lower_source_index = None

    def primitive(self,state):
        return trace4(self.binary,state)[..., None]

    def actual_rate(self,state,slope):
        eps=1.e-24
        return self.primitive(state+1j*eps*slope).imag/eps

    def base_moments(self,state):
        return super().moments(state)

    def moments(self,state):
        fields=self.base_moments(state)
        zeros=np.zeros((*fields.shape[:-1],self.weak_count),dtype=fields.dtype)
        return np.concatenate((fields,zeros),axis=-1)


class WeakClockOuter(WeakFields):
    """Append actual derivatives of each supplied primitive on the physical incoming orbit."""

    @cached_property
    def _incoming_trace(self):
        offsets,weights,residual,endpoint,duration,join_state=Outer.source.func(self)
        times=self.cutoff-np.r_[0.,offsets]
        dt=np.finfo(float).eps**.2*(self.orbit.time_origin-times)
        values=[]
        rates=[]
        for t,h in zip(times,dt):
            state,tangent=self.incoming_tangent(t,h)
            values.append(self.primitive(state))
            rates.append(self.actual_rate(state,tangent))
        value=np.stack(values)
        slope=np.stack(rates)
        work=residual.copy()
        first=endpoint.copy()
        first[-self.weak_count:]=slope[0]
        work[:,-self.weak_count:]=slope[1:]
        work[:self.nodes,-self.weak_count:]-=slope[0]
        primitives=value[1:].copy()
        primitives[:self.nodes]-=value[0]
        return (offsets,weights,work,first,duration,join_state),primitives,value[0]

    @property
    def source(self):
        return self._incoming_trace[0]

    def initial_weak(self,scale):
        _,primitives,endpoint=self._incoming_trace
        offsets,weights,_,_,duration,_=self.source
        return weak_log(0.,scale,offsets,weights,primitives,endpoint,duration)

    def initial_clock(self,scale):
        return self.initial_weak(scale)[-1]


class WeakClockPanels(WeakFields):
    """D²P is obtained from the Hermite primitive shared by the two endpoints."""

    def with_stage_rates(self,source,states,width,rates,history):
        result=super().with_stage_rates(source,states,width,rates,history)
        endpoints=states[::2,:6]
        values=self.primitive(endpoints)
        d1=self.actual_rate(endpoints[1],rates[-1,:6])
        # Read the previous panel's actual outgoing slope. A recomputation
        # from a newly assembled RHS may differ by nonlinear iteration error.
        # Its integral from the initial slope is exact for the stored polynomial.
        key=('weak-primitive-end-rate',self.weak_count)
        if key not in history._parts_cache:
            history._parts_cache[key]=history.integral(history.end,1.,0)[-self.weak_count:]
        d0=history._parts_cache[key]
        secant=(values[1]-values[0])/width
        result[0,-self.weak_count:]=2*(3*secant-2*d0-d1)/width
        result[1,-self.weak_count:]=6*(d0+d1-2*secant)/width
        result[2,-self.weak_count:]=0.
        return result

    def converged(self,old,new,rtol,states,width):
        if not super().converged(old,new,rtol,states,width):
            return False
        field=new[:,-self.weak_count:]
        bound=96*np.finfo(float).eps*np.abs(self.primitive(states[0,:6]))/width**2
        return np.all(np.max(abs(field-old[:,-self.weak_count:]),axis=0)<=bound+rtol*np.max(abs(field),axis=0))



class RetardedCoordinatePrimitives:
    """Read low fields and their time derivatives directly from one committed C1 source."""

    def __init__(self,trajectory):
        self.trajectory=trajectory
        self.cuts=trajectory.boundaries
        self.outer=trajectory._solution.checkpoint.history.incoming
        if getattr(self.outer,'lower_source_index',None) is None:
            raise ValueError('Direct coordinate history needs the committed C1 lower-source channels.')
        self.lag=7680*trajectory.binary.G*trajectory.binary.mass/trajectory.binary.c**3

    @cached_property
    def coefficients(self):
        from .consistent_tail import TailPrimitive
        from .ordinary_single_field import reduced_state

        tr=self.trajectory
        sol=tr._solution
        original=sol(self.cuts).T
        source_states=np.stack([reduced_state(tr.binary,state)[:6] for state in original])
        values=self.outer.primitive(source_states)
        start=self.outer.lower_source_index
        second=np.stack([p.coefficients[:2,start:] for p in sol.checkpoint.history.panels])
        width=np.diff(self.cuts)[:,None]
        slope=np.diff(values,axis=0)/width-width*(second[:,0]/2+second[:,1]/6)
        first=np.stack((slope,width*second[:,0],width*second[:,1]/2),axis=1)
        base=np.concatenate((values[:-1,None,:],width[:,None,:]*first/np.arange(1,4)[None,:,None]),axis=1)
        return TailPrimitive(self.cuts,base,None),first,second

    def fields(self,t,scale):
        from .history import batched_log_weights

        outer=self.outer
        primitive,first,second=self.coefficients
        split_index=np.searchsorted(self.cuts,t-self.lag,side='right')-1
        if hasattr(outer,"weak_remote"):
            fields=outer.weak_remote(t,scale).astype(np.longdouble)
            split_index=0
        else:
            offsets,remote_weights,_,_,duration,_=outer.source
            _,residual,endpoint=outer._incoming_trace
        if not hasattr(outer,"weak_remote") and split_index<0:
            zero=weak_log(t-outer.cutoff,scale,offsets,remote_weights,residual,endpoint,duration)
            one=outer.integral(t,scale,1)[outer.lower_source_index:]
            fields=np.stack((zero,one)).astype(np.longdouble)
            split_index=0
        elif not hasattr(outer,"weak_remote"):
            split=self.cuts[split_index]
            delay=np.longdouble(t-split)
            log=np.log(delay/scale)
            p=primitive.coefficients[split_index,0]
            fields=np.stack((log*p,log*first[split_index,0]+p/delay)).astype(np.longdouble)
            samples=residual.copy()
            samples[:outer.nodes]+=endpoint
            tau=(t-outer.cutoff)+offsets.astype(np.longdouble)
            fields[0]+=(remote_weights/tau)@samples
            fields[1]-=(remote_weights/tau**2)@samples
            if split_index:
                fields+=primitive._far_integral(split_index-1,split,t,((1.,scale,1),),None,2,first_order=1)
        end=np.searchsorted(self.cuts,t)
        if end>split_index:
            weights=batched_log_weights(self.cuts[split_index:end],self.cuts[split_index+1:end+1],t,scale,1,3)
            for j,source in enumerate((first,second)):
                fields[j]+=np.einsum('ij,ijk->k',weights[:,:source.shape[1]],source[split_index:end])
        return np.asarray(fields,dtype=float)
