"""Retarded tail of the derivatives of a common Q5 on an accepted SH trajectory."""
from math import factorial

import numpy as np
from numpy.polynomial.legendre import leggauss

from .tails import quadrupole_tail_sources


def _product(left,right,operation=np.multiply):
    return np.stack([sum(operation(left[i],right[j-i]) for i in range(j+1)) for j in range(len(left))])


def _power(a,exponent):
    out = [a[0]**exponent]
    for n in range(1,len(a)):
        out.append(sum(((exponent+1)*k-n)*a[k]*out[n-k] for k in range(1,n+1))/(n*a[0]))
    return np.stack(out)


def _q5_jet(binary,state,degree):
    """Taylor composition in source time with the independently accepted x(t),v(t)."""
    x,v = state[:degree+1,:,:3],state[:degree+1,:,3:6]
    dot = lambda a,b: np.sum(a*b,axis=-1)
    outer = lambda a,b: a[...,None]*b[...,None,:]
    squared = _product(x,x,dot)
    invr = _power(squared,-.5)
    n = _product(invr[...,None],x)
    s,w = _product(n,v,dot),_product(v,v,dot)
    gm = binary.G*binary.mass
    u = gm*invr
    s2 = _product(s,s)
    coeff = [210*_product(s2,s)-90*_product(s,w),-240*s2-16*u+48*w,60*s]
    bases = [_product(n,n,outer),_product(n,v,outer),_product(v,v,outer)]
    tensor = sum(_product(c[...,None,None],base) for c,base in zip(coeff,bases))
    tensor = _product((binary.mu*gm*_power(squared,-2))[...,None,None],tensor)
    symmetric = (tensor+tensor.swapaxes(-1,-2))/2
    return symmetric-np.trace(symmetric,axis1=-2,axis2=-1)[...,None,None]*np.eye(3)/3


def _dense_q5(binary,dense,panels,fraction,widths,degree):
    pieces = dense[panels,:,:6]
    z = fraction[:,None]
    a,b,c,d = (pieces[:,i] for i in range(4))
    h = widths[panels,None]
    coeff = [a+z*(b+z*(c+z*d))]
    if degree>=1:
        coeff += [(b+z*(2*c+3*z*d))/h]
    if degree>=2:
        coeff += [(c+3*z*d)/h**2]
    if degree==3:
        coeff += [d/h**3]
    return _q5_jet(binary,np.stack(coeff),degree)*np.array([factorial(i) for i in range(degree+1)])[:,None,None,None]


def common_primitive_log(binary,orbit,cuts,dense,time,scale,split_lag,*,nodes=16,remote_nodes=80):
    """Integrate D^(1,2,3) of I_N^(5)(x(t),v(t)) as distributional derivatives.

    The physical incoming orbit is used up to its cut. The near split and
    observation must lie in the accepted trajectory. Interior derivative jumps
    of the piecewise cubic, including its measured value roundoff, are retained.
    """
    cuts,dense = np.asarray(cuts),np.asarray(dense)
    split = time-split_lag
    if (cuts[0]!=orbit.cutoff or not cuts[0]<split<time<=cuts[-1] or scale<=0 or nodes<2
            or dense.shape[:2]!=(len(cuts)-1,4) or np.any(np.diff(cuts)<=0)):
        raise ValueError('The split and observation require a joined, covered, cubic trajectory.')
    if np.any(cuts==time):
        raise ValueError('Evaluate inside an accepted panel to resolve one-sided derivative jumps at an endpoint.')
    widths = np.diff(cuts)
    index = np.searchsorted(cuts,split,side='right')-1
    end = np.searchsorted(cuts,time,side='left')-1
    weights0, weights1 = leggauss(nodes)
    z,weight = (1+weights0)/2,weights1/2
    def derivatives(delay):
        return np.stack((np.log(delay/scale),1/delay,-1/delay**2,2/delay**3))

    # In the far domain the kernel is smooth. Transfer all one, two or
    # three derivatives to it. Internal source jumps cancel algebraically.
    z0,w0 = leggauss(remote_nodes)
    z0,w0 = (1+z0)/2,w0/2
    distance = orbit.time_origin-orbit.cutoff
    offsets = distance*z0/(1-z0)
    qremote = np.stack([quadrupole_tail_sources(binary,np.concatenate(orbit.state_at(binary,orbit.cutoff-u)))[1]
                        for u in offsets])
    result = np.tensordot(derivatives(time-orbit.cutoff+offsets)[1:]*(w0*distance/(1-z0)**2),qremote,axes=1)
    starts = cuts[:index+1]
    stops = np.minimum(cuts[1:index+2],split)
    logratio = np.log2((time-starts)/(time-stops))
    subdivisions = np.maximum(1,np.ceil(logratio).astype(int))
    for section in range(subdivisions.max()):
        active = np.flatnonzero((section<subdivisions)&(stops>starts))
        if not len(active):
            continue
        left = (time-starts[active])/2**section
        right = np.maximum(left/2,time-stops[active])
        delay = left[:,None]-(left-right)[:,None]*z
        fraction = ((time-starts[active,None])-delay)/widths[active,None]
        field = _dense_q5(binary,dense,np.repeat(active,nodes),fraction.ravel(),widths,0)[0]
        quadrature = derivatives(delay)[1:]*((left-right)[:,None]*weight)
        result += np.tensordot(quadrature.reshape(3,-1),field,axes=1)

    jet = _dense_q5(binary,dense,np.array([index]),np.array([(split-cuts[index])/widths[index]]),widths,2)[:,0]
    k = derivatives(split_lag)
    for p in (1,2,3):
        result[p-1] += sum(k[i]*jet[p-1-i] for i in range(p))

    # Near the observation, differentiate the accepted polynomial composition
    # analytically. A fourth-power endpoint map resolves the log without a cutoff.
    ids = np.arange(index,end+1)
    a = np.maximum(cuts[ids],split)
    b = np.minimum(cuts[ids+1],time)
    interval = b-a
    from_end = interval[:,None]*z**4
    delay = (time-b)[:,None]+from_end
    frac = ((b-cuts[ids])[:,None]-from_end)/widths[ids,None]
    jets = _dense_q5(binary,dense,np.repeat(ids,nodes),frac.ravel(),widths,3)[1:]
    weights = (4*interval[:,None]*z**3*weight*np.log(delay/scale)).ravel()
    result += np.einsum('n,pnij->pij',weights,jets)

    # For a jump [f^(j)] at b the p-th distributional derivative contributes
    # [f^(j)] K^(p-1-j)(t-b). These terms also account for loss of C2
    # smoothness at a Lobatto mesh boundary. The split uses its right trace.
    ids = ids[1:]
    if len(ids):
        left = _dense_q5(binary,dense,ids-1,np.ones(len(ids)),widths,2)
        right = _dense_q5(binary,dense,ids,np.zeros(len(ids)),widths,2)
        jumps = right-left
        kernels = derivatives(time-cuts[ids])
        for p in (1,2,3):
            result[p-1] += sum(np.tensordot(kernels[p-1-j],jumps[j],axes=1) for j in range(p))
    return result
