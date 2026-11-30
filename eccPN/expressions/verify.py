"""Compare the equation atlas and its derived jets with the installed eccpn package."""
import csv
import math
import numpy as np

from evaluate import (TABLES, BASIS, U, S, W, NU, LH, LI, LK, RING,
                      coefficient, source_derivatives)
from eccpn import Binary, LocalReactionChart
from eccpn.generated import (gauge_moments, higher_multipoles, linear_rr_source_jets,
                            octupole_current_quadrupole, ordinary_tail_quadrupole,
                            source_mass_quadrupole, tail_of_tail_source)
from eccpn.local_force import higher_local_acceleration
from eccpn.nonlinear_force import sh_nonlinear_5pn_terms
from eccpn.luminosity import canonical_local_luminosity
from eccpn.projection import stf_tensor
from eccpn import mpm

# Dimensionful test states with both radial signs and distinct harmonic and IR logs.
POINTS = ((.43, -.31, .65, .24, .61, -.27), (.27, .22, .34, .11, -.73, .42))
def value(poly, sample):
    u,s,w,nu,lh,li = sample
    xs = u,s,w,nu,lh,li,0.,math.pi**2
    return math.fsum(float(c)*math.prod(x**p for x,p in zip(xs,exp)) for exp,c in poly.items())

def check_row(fields,grade,expected,point,sign=1):
    read = [sign*value(fields.get((grade,k),RING.zero),point) for k in range(len(expected))]
    np.testing.assert_allclose(read,expected,rtol=4e-12,atol=3e-12)
    return len(read)

def check_jets():
    count = 0
    for name,(power,polar,axial) in BASIS.items():
        if name in ("i7","i8","j7","j8"):
            continue
        degree = polar+axial
        if name=="i2":
            grades,highest = source_mass_quadrupole.GRADES,5
        elif name in ("i3","j2"):
            grades,highest = octupole_current_quadrupole.GRADES,degree+1
        elif name in higher_multipoles.INVENTORY:
            *_,highest,grades = higher_multipoles.INVENTORY[name]
        else:
            *_,highest,maximum = gauge_moments.INVENTORY[name]
            grades = tuple(range(0,maximum+1,2))
        physical = name.startswith(("i","j"))
        maximum = (6-(degree-2+axial)) if physical else max(grades)
        linear_depth = 6-2*(degree-2+axial)
        tree = physical and linear_depth>=0
        last = max(highest,2*degree+2 if tree else 0,8 if name=="i2" else 0)
        long_tail = higher_multipoles.TAIL_ORDERS.get(name,0)
        for d,fields in enumerate(source_derivatives(name,maximum,max(last,long_tail))):
            for pt in POINTS:
                if d<=highest:
                    if name=="i2":
                        rows=getattr(source_mass_quadrupole,"derivative_"+str(d))(*pt)
                    elif name in ("i3","j2"):
                        rows=getattr(octupole_current_quadrupole,name)(*pt)[d*len(grades):(d+1)*len(grades)]
                    else:
                        mod=higher_multipoles if physical else gauge_moments
                        rows=getattr(mod,name)(*pt)[d*len(grades):(d+1)*len(grades)]
                    for g,row in zip(grades,rows):
                        if g<=maximum: count+=check_row(fields,g,row,pt)
                if d<=long_tail and long_tail:
                    rows=getattr(higher_multipoles,name+"_tail")(*pt)[2*d:2*d+2]
                    for g,row in zip((0,2),rows): count+=check_row(fields,g,row,pt)
                if name=="i2" and d in (6,7,8):
                    rows=([tail_of_tail_source.eighth_coefficients(*pt[:3])] if d==8
                          else getattr(ordinary_tail_quadrupole,"derivative_"+str(d))(*pt))
                    for g,row in zip((0,2),rows): count+=check_row(fields,g,row,pt)
                if tree and d in (0,1,2*degree+1,2*degree+2):
                    target=("S" if axial else "M")+str(degree)+"_"+str(d)
                    rows=getattr(linear_rr_source_jets,target)(*pt,0.)
                    sign=-1 if name in ("i3","j2") else 1
                    for g,row in zip(range(0,linear_depth+1,2),rows):
                        count+=check_row(fields,g,row,pt,sign)
    return count

def check_local():
    for m1,position,velocity,length in (
            (.76,[1.7,-.4,.2],[.12,-.25,.31],.73),
            (.50,[-1.1,.5,.3],[.35,.15,-.17],2.4),
            (.59,[1.4,.4,-.7],[0.,.21,.12],1.2)):
        b=Binary(m1,1.-m1,G=.85,c=1.9)
        x,v=np.array(position),np.array(velocity)
        r=np.linalg.norm(x)
        n=x/r
        u,s,w=b.G*b.mass/r,n@v,v@v
        h=math.log(r/length)
        subs={U:u,S:s,W:w,NU:b.nu,LH:h,LI:h,LK:h}
        def read(name,g,slot=0):
            return float(coefficient(name,g,slot).subs(subs))
        def vector(name,g):
            return (read(name,g,"n")*n+read(name,g,"v")*v)/(r*b.c**g)
        values = sh_nonlinear_5pn_terms(b,x,v)
        for name,expected in values.items():
            np.testing.assert_allclose(vector(name,10),expected,rtol=3e-12,atol=2e-14)
        force=LocalReactionChart.matched_sh().acceleration(b,x,v,np.zeros(3),np.zeros(3),length)
        np.testing.assert_allclose(vector("matched_local",11),force,rtol=3e-12,atol=2e-14)
        a=sum(read("a"+str(i),2*i)/b.c**(2*i) for i in range(1,4))
        a+=sum(read("a4_"+str(i),8) for i in range(5))/b.c**8
        bv=sum(read("b"+str(i),2*i)/b.c**(2*i) for i in range(1,4))
        bv+=sum(read("b4_"+str(i),8) for i in range(4))/b.c**8
        cons,matter=higher_local_acceleration(b,x,v,(length,length))
        np.testing.assert_allclose(-u*(a*n+bv*v)/r,cons,rtol=3e-12,atol=2e-14)
        rr=sum((read("rr"+key+"n",g)*n+read("rr"+key+"v",g)*v)/b.c**g
               for key,g in (("35",7),("45matter",9)))
        np.testing.assert_allclose(b.nu*u*u/r*rr,matter,rtol=3e-12,atol=2e-14)
        power=canonical_local_luminosity(b,x,v,length,length)
        for g in (0,2,4,5,6):
            np.testing.assert_allclose(b.mass*read("local_power",g)/(r*b.c**(5+g)),power[g],
                                       rtol=3e-12,atol=2e-14)

def check_products():
    """Independent Einstein contractions on a non-axisymmetric set of tensors."""
    rng=np.random.default_rng(76388)
    with (TABLES/"tensor-products.tsv").open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    eps=np.zeros((3,3,3))
    for i in range(3):
        eps[i,(i+1)%3,(i+2)%3]=1
        eps[i,(i+2)%3,(i+1)%3]=-1
    moments={}
    b=Binary(.63,.37,G=.9,c=1.8)
    expected={}
    for row in rows:
        target=row["target"]
        kind=row["map"]
        tensors=[]
        indices=[]
        for entry in row["factors"].split():
            name,d,axes=entry.split("/")
            indices.append(axes)
            if name=="epsilon":
                tensors.append(eps)
            else:
                name=name.rstrip("0")
                if name not in moments:
                    moments[name]={0:rng.normal(size=(10,)+(3,)*len(axes))}
                tensors.append(moments[name][0][int(d)])
        g=int(row["grade"])
        rank=int(target[1])
        free="ijklmn"[:rank]
        product=np.einsum(",".join(indices)+"->"+free,*tensors)
        factor=b.G*int(row["numerator"])/(b.c**g*int(row["denominator"]))
        key=kind,target,g
        expected[key]=expected.get(key,0)+factor*product
    for (kind,target,g),field in expected.items():
        rank=int(target[1])
        if kind=="memory":
            answer=mpm.formal_memory_rates(b,target,moments,6)
        elif kind=="instantaneous":
            answer=mpm.instantaneous_corrections(b,target,moments,maximum_absolute_grade=6)
        else:
            answer=mpm.higher_canonical_corrections(b,target,moments,max_grade=6-(rank-2+(target[0]=="s")))
        np.testing.assert_allclose(stf_tensor(field,rank),answer[g],rtol=3e-12,atol=3e-14)
    return len(rows)

if __name__ == "__main__":
    count=check_jets()
    print(f"{count} regenerated STF derivative coefficients agree at the two test states.",flush=True)
    check_local()
    print("Conservative, matter, nonlinear, matched local forces and local power agree at three states.",flush=True)
    print(f"{check_products()} canonical, instantaneous and memory products agree after contraction.")
