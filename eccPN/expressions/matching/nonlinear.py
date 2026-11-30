"""Transform the three Burke–Thorne 5PN rows to SH and compare both full force components."""
import csv
from pathlib import Path

import sympy as sp

from solve import N, V, S, U, W, derivative, jacobi

R = sp.Rational
nu = sp.Symbol("nu")
zero = sp.zeros(2, 1)
tables = Path(__file__).resolve().parents[1] / "tables"


def table(filename):
    result = {}
    with (tables / filename).open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["grade"] == "10" and row["slot"] in ("n", "v"):
                vector = result.setdefault(row["quantity"], zero.copy())
                factor = sp.sympify(row["coefficient"], locals={"nu": nu}, rational=True)
                term = factor * U**int(row["u"]) * S**int(row["s"]) * W**int(row["w"])
                vector[int(row["slot"] == "v")] += term
    return result


def scalar_derivative(f, radial_power):
    return radial_power*S*f - U*S*f.diff(U) + (W-S**2-U)*f.diff(S) - 2*U*S*f.diff(W)


def vary(vector, power, dx, dv):
    """Vary r^power times a moving-basis vector with dx/r and dv given."""
    f, g = vector
    a, b = dx
    h, k = dv
    dr = a + S*b
    ds = b*(W-S**2) + h + S*k
    dw = 2*(S*h + W*k)
    grad = vector.applyfunc(lambda z: dr*(power*z-U*z.diff(U)) + ds*z.diff(S) + dw*z.diff(W))
    return grad + f*b*(V-S*N) + g*dv


def composition(force, shift):
    dshift = derivative(shift, 1)
    f, g = shift
    d = f + S*g
    norm = f*f + 2*S*f*g + W*g*g
    quadratic = 3*U*(norm-5*d*d)*N/2 + 3*U*d*shift
    return (vary(force+jacobi(shift), -1, shift, dshift) + quadratic
            - vary(dshift, 0, zero, force) - derivative(vary(shift, 1, zero, force), 0))


def failed_tail():
    """Evaluate the SH homogeneous metric, mixed Newtonian potential and retarded rotation."""
    transverse = sp.Symbol("v_perp")
    n = sp.Matrix([1, 0, 0])
    v = sp.Matrix([S, transverse, 0])
    omega = nu*(n*v.T-v*n.T)
    eye = sp.eye(3)

    def stf(a):
        return (a+a.T)/2 - eye*sp.trace(a)/3

    def anti(a):
        return (a-a.T)/2

    # Newtonian material recurrence on r^(2-j) STF(nn,nv,vv).
    a, b, c = sp.S.One, sp.S.Zero, sp.S.Zero
    moments = {}
    for j in range(8):
        moments[j] = nu*stf(a*n*n.T + b*(n*v.T+v*n.T)/2 + c*v*v.T)
        a, b, c = (sp.expand(z) for z in (
            scalar_derivative(a, 2-j)-2*S*a-U*b,
            scalar_derivative(b, 2-j)+2*a-S*b-2*U*c,
            scalar_derivative(c, 2-j)+b))
    q3, q4, q5, q6, q7 = (moments[j] for j in range(3, 8))
    h = R(22,15)*U**2*stf(omega*q5)
    dh = R(22,15)*U**2*stf(omega*q6)
    z = U**2*(4*q6*omega-omega*q6)/9
    dz = U**2*(4*q7*omega-omega*q7)/9
    grad = R(8,45)*U**2*stf(q7*omega)*n
    homogeneous = -grad/4-dz*n-(z-z.T)*v+dh*v
    mixed = -R(3,2)*U*n*(n.T*h*n)[0]
    rotation = U**2*(2*anti(q4*q3)*v+anti(q5*q3)*n)/15
    vector = homogeneous+mixed+rotation
    tangential = sp.cancel(vector[1]/transverse)
    projected = sp.Matrix([vector[0]-S*tangential, tangential])
    return projected.applyfunc(lambda z: sp.rem(z.expand(), transverse**2+S**2-W, transverse))


def transported():
    bt = table("burke-thorne.tsv")
    failed = failed_tail()
    fn = 2*nu**2*U**3*(-554*U**2+5902*U*S**2-5103*U*W+39795*S**4-51588*S**2*W+9729*W**2)/315
    fv = 2*nu**2*U**2*S*(-44700*U**2-200170*U*S**2+226665*U*W+2891*S**4-4165*S**2*W+1260*W**2)/4725
    lapse = -2*nu**2*U**2*(2478*S**6-4445*S**4*W+2145*S**2*W**2-180*W**3)/675
    metric = jacobi(fn*N+fv*V) + 2*U*lapse*N - scalar_derivative(lapse, 0)*V
    source_clock = (16*nu**2*U**4*(100*U**2+300*U*S**2-81*U*W+285*S**4-384*S**2*W+77*W**2)*N
                    + 8*nu**2*U**3*S*(1020*U**2+2310*U*S**2-1514*U*W+1995*S**4-3150*S**2*W+1035*W**2)*V)/45
    low = -R(2,5)*nu*U**2*((100*S**3-72*S*W-R(8,3)*U*S)*N+(24*W-60*S**2-8*U)*V)
    spatial = nu*U**2*(R(8,3)*S*N-4*V)
    return {"failed_tail": failed, "memory": bt["am"]+metric-(failed-bt["aft"]),
            "reaction_square": bt["arr2"]-composition(low,spatial)+source_clock}


if __name__ == "__main__":
    expected = table("reaction.tsv")
    for name, actual in transported().items():
        residual = (actual-expected[name]).applyfunc(sp.expand)
        print(f"{name}: radial, velocity residual = {tuple(residual)}")
        if residual != zero:
            raise ArithmeticError(f"Nonzero transformed coefficient for {name}.")
