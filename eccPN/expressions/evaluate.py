"""Read the coefficient atlas or regenerate local source derivatives using SymPy."""
import argparse
import csv
from collections import defaultdict
from functools import cache
from pathlib import Path

import sympy as sp
from sympy.polys.rings import ring

TABLES = Path(__file__).resolve().parent / "tables"
U, S, W, NU, LH, LI, LK, PI2 = sp.symbols("u s w nu lh li lk pi2")
RING, u, s, w, nu, lh, li, lk, pi2 = ring((U,S,W,NU,LH,LI,LK,PI2), sp.QQ)
# Initial radius power, number of polar factors, number of axial factors.
BASIS = {"w": (1,0,0), "w1": (2,1,0), "w2": (3,2,0), "x": (2,0,0),
         "y1": (1,1,0), "y2": (2,2,0), "z1": (2,0,1)}
for degree in range(2,9):
    BASIS["i"+str(degree)] = degree,degree,0
    BASIS["j"+str(degree)] = degree,degree-1,1

SOURCE_MAX = {"i2":6, "i3":5, "j2":5, "i4":4, "j3":4, "i5":3, "j4":3,
              "i6":2, "j5":2, "j6":1, "w":2, "w1":0, "w2":0, "x":0,
              "y1":0, "y2":0, "z1":0}

@cache
def atlas():
    values = defaultdict(lambda: sp.S.Zero)
    for name in ("orbit", "moments", "burke-thorne", "reaction", "luminosity", "charges"):
        with (TABLES / (name+".tsv")).open() as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                key = row["quantity"], int(row["grade"]), row["slot"]
                powers = [int(row[k]) for k in ("u","s","w")]
                coeff = sp.sympify(row["coefficient"], locals={"li": LI}, rational=True)
                values[key] += coeff * U**powers[0] * S**powers[1] * W**powers[2]
    return dict(values)

def coefficient(name, grade, slot=0):
    return atlas().get((name, grade, str(slot)), sp.S.Zero)

def poly(name, grade, slot=0):
    return RING.from_expr(coefficient(name, grade, slot).subs(sp.pi**2, PI2))

@cache
def acceleration():
    # Coefficients of r*a = A*n + B*v used in jets through relative grade six.
    radial = {0:-u, 2:-u*poly("a1",2), 4:-u*poly("a2",4), 6:-u*poly("a3",6)}
    tangent = {2:-u*poly("b1",2), 4:-u*poly("b2",4), 6:-u*poly("b3",6)}
    radial[5] = sp.QQ(8,5)*nu*u**2*s*(3*w+sp.QQ(17,3)*u)
    tangent[5] = -sp.QQ(8,5)*nu*u**2*(w+3*u)
    return radial,tangent

def source_derivatives(name, maximum, highest):
    """Yield order 0..highest. Each row maps (explicit grade, velocity count) to a polynomial."""
    power,polar,axial = BASIS[name]
    if name not in SOURCE_MAX or not 0 <= maximum <= SOURCE_MAX[name] or highest < 0:
        raise ValueError(f"Derivative outside the source inventory for {name}.")
    fields = {(g,k):poly(name,g,k) for g in range(maximum+1) for k in range(polar+1)}
    radial,tangent = acceleration()
    for order in range(highest+1):
        yield fields
        if order == highest:
            return
        next_fields = defaultdict(lambda: RING.zero)
        for (g,k),f in fields.items():
            if not f:
                continue
            n = polar-k
            ds,dw = f.diff(s),f.diff(w)
            next_fields[g,k] += (s*((power-order-n-axial)*f-u*f.diff(u)
                                   +f.diff(lh)+f.diff(li)+f.diff(lk))+(w-s**2)*ds)
            if n:
                next_fields[g,k+1] += n*f
            for h,a in radial.items():
                if g+h <= maximum:
                    next_fields[g+h,k] += a*(ds+2*s*dw)
                    if k:
                        next_fields[g+h,k-1] += k*a*f
            for h,b in tangent.items():
                if g+h <= maximum:
                    next_fields[g+h,k] += b*(s*ds+2*w*dw+(k+axial)*f)
        fields = dict(next_fields)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("quantity", help="e.g. i2, matched_local, failed_tail, a3, or local_power")
    parser.add_argument("grade", type=int, help="explicit power of 1/c or incoming table index")
    parser.add_argument("slot", help="velocity count for a moment, n or v for the local force")
    parser.add_argument("--derivative", type=int, default=0)
    parser.add_argument("--latex", action="store_true")
    args = parser.parse_args()
    if args.quantity not in {key[0] for key in atlas()}:
        parser.error("unknown quantity")
    if args.quantity in SOURCE_MAX:
        if not 0 <= args.grade <= SOURCE_MAX[args.quantity]:
            parser.error("grade outside the source inventory for this moment")
    elif not any(name == args.quantity and g == args.grade for name,g,k in atlas()):
        parser.error("grade outside the coefficient table for this quantity")
    if args.derivative:
        if args.quantity not in BASIS or not args.slot.isdigit():
            parser.error("source derivatives require a source or gauge moment and integer slot")
        if int(args.slot) > BASIS[args.quantity][1]:
            parser.error("velocity count exceeds the number of polar factors")
        jet = list(source_derivatives(args.quantity, args.grade, args.derivative))[-1]
        expr = jet.get((args.grade,int(args.slot)), RING.zero).as_expr().subs(PI2,sp.pi**2)
    else:
        if args.slot not in {k[2] for k in atlas() if k[0]==args.quantity}:
            if args.quantity not in BASIS or not args.slot.isdigit() or int(args.slot)>BASIS[args.quantity][1]:
                parser.error("unknown slot")
        expr = coefficient(args.quantity, args.grade, args.slot)
    print(sp.latex(expr) if args.latex else expr)

if __name__ == "__main__":
    main()
