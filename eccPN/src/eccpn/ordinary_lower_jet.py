"""Lower time jets of the ordinary one-field quadrupole, octupole and current quadrupole."""
import numpy as np

from .compact_moments import pack_stf
from .gauge_moments import _rank3
from .generated import gauge_moments as jets
from .multipoles import _stf


def lower_primitive(b,state):
    x,v=state[..., :3],state[..., 3:6]
    r=np.sqrt(np.sum(x*x,axis=-1))
    n=x/r[...,None]
    u=b.G*b.mass/r
    s,w=np.sum(n*v,axis=-1),np.sum(v*v,axis=-1)
    args=u,s,w,b.nu,0.,0.
    delta=(b.m1-b.m2)/b.mass
    basis=(_stf(n,n),_stf(n,v),_stf(v,v))
    def tensor(row,shapes,mass,degree):
        tail=(None,)*degree
        return pack_stf(sum(np.asarray(a)[(...,)+tail]*t for a,t in zip(row,shapes)),degree)*mass[...,None]
    q=jets.i2(*args)
    rows=[tensor(q[8+j],basis,b.mu/r**2/b.c**(2*j),2) for j in (0,1)]
    octa=tuple(_rank3(*([n]*(3-i)+[v]*i)) for i in range(4))
    rows.append(tensor(jets.i3(*args)[12],octa,b.mu*delta/r**3,3))
    axial=np.cross(n,v)
    rows.append(tensor(jets.j2(*args)[10],(_stf(n,axial),_stf(v,axial)),b.mu*delta/r**3,2))
    return np.concatenate(rows,axis=-1)
