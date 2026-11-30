"""A common causal source for the ordinary high receiver and its time tangent."""
from functools import cached_property

import numpy as np

from .causal_ordinary_field import weak_log
from .consistent_tail import TailPrimitive
from .history import batched_log_weights


class JoinedQuadrupole:
    def __init__(self,trajectory):
        self.h=trajectory._solution.checkpoint.history
        self.scale=trajectory.scale
        self.outer=self.h.incoming
        self.cuts=trajectory.boundaries
        self.unit=trajectory.binary.G*trajectory.binary.mass/trajectory.binary.c**3

    @cached_property
    def second_incoming(self):
        # D²I5 at the cutoff and the remote quadrature nodes. The exterior
        # orbit and all prescribed derivatives stay on its physical side.
        o=self.outer
        if hasattr(o,'ordinary_remote'):
            return o.spline(o.cutoff,2)[:5],None
        times=o.cutoff-np.r_[0.,o.source[0]]
        step=np.finfo(float).eps**(1/6)*(o.orbit.time_origin-times)
        values=[]
        for t,h in zip(times,step):
            states=np.stack([o.provisional(t-j*h) for j in range(6)])
            moments=o.moments(states)[:,:5]
            values.append(np.array([45.,-154.,214.,-156.,61.,-10.])@moments/(12*h*h))
        values=np.array(values)
        samples=values[1:].copy()
        samples[:o.nodes]-=values[0]
        return values[0],samples

    @cached_property
    def source_coefficients(self):
        # s=D I5 is already continuous at the stored source-panel boundaries.
        # Lift each native quadratic to quartic, preserving its two endpoints
        # and area, while sharing its first derivative across adjacent panels.
        source=np.stack([p.coefficients[:,:5] for p in self.h.panels])
        widths=np.diff(self.cuts)[:,None]
        right=(source[:,1]+2*source[:,2])/widths
        left=np.vstack((self.second_incoming[0],right[:-1]))
        slope_difference=widths*left-source[:,1]
        shape=np.array([0.,1.,-4.5,6.,-2.5])
        lifted=np.zeros((len(widths),5,5))
        lifted[:,:3]=source
        lifted+=shape[None,:,None]*slope_difference[:,None,:]
        d1=np.arange(1,5)[None,:,None]*lifted[:,1:]/widths[:,None,:]
        d2=np.arange(1,4)[None,:,None]*d1[:,1:]/widths[:,None,:]
        return lifted,d1,d2

    def unsplit_fields(self,t):
        o=self.outer
        if hasattr(o,'ordinary_remote'):
            values=[o.ordinary_remote(t,self.scale,j)[:5] for j in range(3)]
        else:
            off,weights,_,_,dur,_=o.source
            s0,res=o.rate_source
            d20,res2=self.second_incoming
            delta=t-o.cutoff
            values=[o.integral(t,self.scale,1)[:5],
                    weak_log(delta,self.scale,off,weights,res[:,:5],s0[:5],dur),
                    weak_log(delta,self.scale,off,weights,res2,d20,dur)]
        n=np.searchsorted(self.cuts,t)
        if n:
            w=batched_log_weights(self.cuts[:n],self.cuts[1:n+1],t,self.scale,1,5)
            for i,c in enumerate(self.source_coefficients):
                values[i]+=np.einsum('ij,ijk->k',w[:,:c.shape[1]],c[:n])
        return np.array(values)

    @cached_property
    def integrated_source(self):
        # The endpoint moments of the committed derivative define its exact
        # polynomial antiderivative, including its physical incoming datum.
        source=self.source_coefficients[0].astype(np.longdouble)
        widths=np.diff(self.cuts).astype(np.longdouble)
        terms=source*widths[:,None,None]/np.arange(1,6)[None,:,None]
        increments=terms.sum(axis=1)
        first=self.outer.source[3][:5]+np.vstack((np.zeros((1,5)),np.cumsum(increments[:-1],axis=0)))
        coefficients=np.concatenate((first[:,None,:],terms),axis=1)
        return TailPrimitive(self.cuts,coefficients,None)

    def fields(self,t,*,lag=None,nodes=None):
        lag=7680*self.unit if lag is None else lag
        if not np.isfinite(lag) or lag<=0:
            raise ValueError("The high ordinary receiver needs a positive finite delay split.")
        split_index=np.searchsorted(self.cuts,t-lag,side='right')-1
        if split_index<0 or hasattr(self.outer,'ordinary_remote'):
            return self.unsplit_fields(t)
        split=self.cuts[split_index]
        delay=np.longdouble(t-split)
        log=np.log(delay/self.scale)
        lower=self.integrated_source
        s,ds,dds=self.source_coefficients
        primitive=lower.coefficients[split_index,0]
        slope=s[split_index,0]
        curvature=ds[split_index,0]
        boundary=np.stack((log*primitive,
                           log*slope+primitive/delay,
                           log*curvature+slope/delay-primitive/delay**2))
        offsets,weights,res,endpoint,_,_=self.outer.source
        samples=res[:,:5].copy()
        samples[:self.outer.nodes]+=endpoint[:5]
        tau=(t-self.outer.cutoff)+offsets.astype(np.longdouble)
        outer=np.stack([((weights/tau**order)@samples)*factor for order,factor in ((1,1.),(2,-1.),(3,2.))])
        far=boundary+outer
        if split_index:
            far+=lower._far_integral(split_index-1,split,t,((1.,self.scale,1),),nodes,3,first_order=1)
        end=np.searchsorted(self.cuts,t)
        weights=batched_log_weights(self.cuts[split_index:end],self.cuts[split_index+1:end+1],t,self.scale,1,5)
        for i,coeff in enumerate((s,ds,dds)):
            far[i]+=np.einsum('ij,ijk->k',weights[:,:coeff.shape[1]],coeff[split_index:end])
        return np.asarray(far,dtype=float)
