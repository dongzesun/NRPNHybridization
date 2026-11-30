"""Past-only, twice differentiable source primitives for the direct grade-six radiation."""
from math import comb, factorial

import numpy as np

from .compact_moments import CompactMomentHistory,unpack_stf
from .consistent_tail import SeparatedLogJet,_kernel
from .ordinary_wave_endpoints import EndpointLogHistory


def _backward_fits(grid,remote_times,remote_values,values,initial_join=None):
    # The fit passes through its last value. Scale nonuniform times before
    # solving for five derivative coefficients, using earlier samples only.
    nprevious=min(10,len(remote_times))
    which=np.argsort(remote_times)[-nprevious:]
    times=np.r_[remote_times[which],grid]
    data=np.concatenate((remote_values[which],values))
    fits=np.empty((len(grid),6)+values.shape[1:])
    scales=np.empty(len(grid))
    for i in range(len(grid)):
        j=nprevious+i
        if initial_join is not None and j<6:
            # Only these earlier, externally supplied prefix times define
            # the one-sided onset. Every receiver time follows that prefix.
            initial=np.flatnonzero(times<=initial_join)[:10]
            choices=[initial[initial!=j]]
        else:
            # An adaptive orbit step may be much smaller than the last
            # prescribed prefix panel. Try compact and then extended
            # stencils when separated time scales make the first fit singular.
            choices=(np.arange(max(0,j-n),j) for n in (10,6,8,12,16,24,40,80))
        best=None
        condition=0.
        for indices in choices:
            scale=np.max(abs(times[indices]-times[j]))
            z=(times[indices]-times[j])/scale
            matrix=z[:,None]**np.arange(1,6)
            diff=(data[indices]-data[j]).reshape(len(z),-1)
            poly,_,rank,singular=np.linalg.lstsq(matrix,diff,rcond=None)
            quality=singular[-1]/singular[0] if rank==5 else 0.
            if quality>condition:
                best=(poly,scale)
                condition=quality
            if quality>np.sqrt(np.finfo(float).eps):
                break
        if best is None:
            raise ValueError('The waveform primitive needs five distinct, resolved earlier or supplied onset samples.')
        poly,scale=best
        fits[i,0]=data[j]
        fits[i,1:]=poly.reshape((5,)+values.shape[1:])
        scales[i]=scale
    return fits,scales


def _jets(coeff,width,base,order,count):
    shape=coeff.shape
    out=np.zeros((shape[0],6,order+count)+shape[2:])
    scale=width.reshape((-1,)+(1,)*(coeff.ndim-2))
    for derivative in range(order+count-base):
        for k in range(6-derivative):
            out[:,k,base+derivative]=(coeff[:,k+derivative]*factorial(k+derivative)
                                     /(factorial(k)*scale**derivative))
    return out


class CausalWaveLogHistory(EndpointLogHistory):
    """Use one past-only primitive for each retarded moment and its news.

    Each knot receives a predicted value, slope and curvature from a
    degree-five fit to earlier source samples. Adjacent C² quintic panels
    share the same prediction even at an interior observation. The initial
    prescribed prefix can use its own source values throughout. The observation's instantaneous
    canonical jet supplies the exact constant-kernel endpoint.
    """
    def __init__(self,history,lag,reference_time,*,finite_join=None,source_derivatives=2):
        if source_derivatives not in (1,2):
            raise ValueError("Use one or two material derivatives of the stored radiative source.")
        self.source_derivatives=source_derivatives
        self.finite_join=finite_join
        self.prescribed_through=(finite_join if finite_join is not None else
                                 getattr(history.incoming,"prescribed_through",None))
        if history.incoming is None and finite_join is None:
            raise ValueError('A finite radiation primitive needs the end of its specified initial source interval.')
        super().__init__(history,lag,reference_time,finite_boundary=finite_join is not None)
        self._primitives={}

    def active(self,time):
        start=self.moments["M2"][0].start
        split=time-min(self.lag,(time-start)/2)
        return start<split<time

    def _primitive(self,name,grade,order,count):
        key=(name,grade,order,count)
        if key in self._primitives:
            return self._primitives[key]
        moment=self.moments[name][grade]
        if self.finite_join is None:
            native=SeparatedLogJet.from_canonical(moment)
        else:
            rank=moment.rank if isinstance(moment,CompactMomentHistory) else None
            panels=moment.packed.panels if rank is not None else moment.panels
            coeff=np.stack([p.coefficients for p in panels])
            knots=np.r_[panels[0].start,[p.end for p in panels]]
            native=SeparatedLogJet(knots,coeff,np.empty(0),np.empty(0),np.empty((0,)+coeff.shape[2:]),rank)
        base=order-self.source_derivatives
        raw=native.jets[:,:,base]
        grid=np.empty(2*len(raw)+1)
        grid[::2]=native.cuts
        grid[1::2]=(native.cuts[:-1]+native.cuts[1:])/2
        values=np.empty((len(grid),)+raw.shape[2:])
        values[:-1:2]=raw[:,0]
        values[-1]=raw[-1].sum(axis=0)
        values[1::2]=raw[:,0]+raw[:,1]/2+raw[:,2]/4
        fits,spans=_backward_fits(grid,native.incoming_times,native.incoming_values[:,base],values,self.finite_join)
        widths=np.diff(grid)
        broadcast=(slice(None),)+(None,)*(values.ndim-1)
        left=(widths/spans[:-1])[broadcast]
        forward=fits[:-1].copy()
        for k in range(1,6):
            forward[:,k]*=left**k
        # Predict each new knot from earlier samples. Adjacent Hermite
        # intervals then share a single value, slope and curvature. The
        # current interval needs only source samples through its left knot.
        sent=np.empty((len(grid),3)+values.shape[1:])
        sent[:,0]=values
        span=spans[broadcast]
        sent[:,1]=fits[:,1]/span
        sent[:,2]=fits[:,2]/span**2
        evolving=slice(None) if self.prescribed_through is None else grid[1:]>self.prescribed_through
        for deriv in range(3):
            predicted=sum(comb(power,deriv)*forward[:,power] for power in range(deriv,6))/widths[broadcast]**deriv
            sent[1:,deriv][evolving]=predicted[evolving]
        w=widths[broadcast]
        full=forward.copy()
        full[:,0]=sent[:-1,0]
        full[:,1]=w*sent[:-1,1]
        full[:,2]=w*w*sent[:-1,2]
        r=sent[1:,0]-full[:,0]-full[:,1]-full[:,2]
        s=w*sent[1:,1]-full[:,1]-2*full[:,2]
        t=w*w*sent[1:,2]-full[:,2]
        full[:,3]=10*r-4*s+t
        full[:,4]=-15*r+7*s-2*t
        full[:,5]=6*r-3*s+t
        value=SeparatedLogJet(grid,_jets(full,widths,base,order,count),native.incoming_times,
                              native.incoming_weights,native.incoming_values,native.rank)
        self._primitives[key]=value
        return value

    def _constant_jet(self,name,grade,order,count,jets):
        value=super()._constant_jet(name,grade,order,count,jets)
        if self.finite_join is not None:
            value=value.copy()
            value[0]-=self.moments[name][grade].start_jump(order-1)
        return value

    def _log_jet(self,name,grade,time,terms,order,count,parts):
        key=('direct causal primitive',name,grade,tuple(terms),order,count)
        if time!=self._time:
            self._time=time
            self._integrals.clear()
        if key not in self._integrals:
            jet=self._primitive(name,grade,order,count)
            lag=min(self.lag,(time-jet.cuts[0])/2)
            result=jet.integrate(time,lag,terms,order,count,parts=self.source_derivatives)
            if self.finite_join is not None:
                # The finite-onset kernel's lower endpoint is shared by H and
                # its time tangent. Each far integration by parts contributes
                # the next derivative of that same kernel at the source onset.
                p=self.source_derivatives
                factors=_kernel(terms,np.longdouble(time)-jet.cuts[0],count+p-2)
                boundary=np.stack([sum(jet.jets[0,0,order-k-1]*factors[j+k] for k in range(p))
                                   for j in range(count)])
                result-=unpack_stf(boundary,jet.rank) if jet.rank is not None else boundary
            self._integrals[key]=result
        return self._integrals[key].copy()
