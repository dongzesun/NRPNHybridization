"""Reconstruct the standard-harmonic 5.5PN relative displacement from two-body sectors.

Run with Python 3 and SymPy. The default output contains the coefficients.
Pass --matrix to include the exact linear system and its pivot rows.
"""
import argparse
import json
from pathlib import Path

import sympy as sp


U, S, W, L = sp.symbols("u s w L")
VARIABLES = (U, S, W, L)
N = sp.Matrix([1, 0])
V = sp.Matrix([0, 1])
ZERO = sp.zeros(2, 1)
R = sp.Rational
BASIS = (U**4*S**3*N, U**4*S*W*N, U**5*S*N,
         U**4*S**2*V, U**4*W*V, U**5*V)


def derivative(vector, radial_power):
    """Coefficients of d(r^p vector)/dt divided by r^(p-1) on Newtonian motion."""
    def scalar(f):
        return (radial_power*S*f - U*S*f.diff(U) + (W-S**2-U)*f.diff(S)
                - 2*U*S*f.diff(W) + S*f.diff(L))
    f, g = vector
    return sp.Matrix([scalar(f)-S*f-U*g, scalar(g)+f])


def jacobi(position):
    """r times the change in acceleration at common physical x,v and source time."""
    f, g = position
    tangent = derivative(position, 1)
    return (derivative(tangent, 0) + U*(position-3*(f+S*g)*N)).applyfunc(sp.expand)


def lagrangian_hessian():
    """Two ordered images and the point-particle worldline renormalization."""
    x, log_a, log_b, pole = sp.symbols("X log_a log_b pole")
    defect2, radial2 = sp.symbols("defect2 radial2")
    log_r = L + x*log_a + (1-x)*log_b
    lagrangian = 0
    for ma, mb, log_body in ((x, 1-x, log_a), (1-x, x, log_b)):
        cross = -ma*mb*defect2
        self1 = mb**2*defect2
        h1sq, h1h2 = mb**2*radial2, -mb*ma*radial2
        # One ordered potential, before the exchanged image. See the table in the chapter.
        potential = (cross*(-44*log_r/3 + R(347,72) + 22*pole/3)
                     + self1*(-22*log_r/3 + R(121,18) + 11*pole/3)
                     - h1sq/3 + 11*h1h2/6)
        worldline = -R(11,3)*ma**3*mb**2*(pole-2*log_body-R(327,1540))*defect2
        lagrangian += -ma**2*mb*potential + worldline
    result = sp.cancel(lagrangian/(x*(1-x))**2).expand()
    assert result.free_symbols <= {L, defect2, radial2}
    return result.coeff(defect2), result.coeff(radial2)


def native_displacement():
    isotropic, radial = lagrangian_hessian()
    reaction = R(8,5)*U**2*(S*(18*W-25*S**2+2*U/3)*N + (-6*W+15*S**2+2*U)*V)
    return 2*U**2*(isotropic*reaction + radial*(reaction[0]+S*reaction[1])*N)


def read_sectors():
    path = Path(__file__).with_name("two_body_sectors.json")
    data = json.loads(path.read_text(encoding="utf-8"))
    # Only read this distributed, trusted table of exact polynomials.
    names = {str(symbol): symbol for symbol in VARIABLES}
    def total(rows):
        return sum((sp.Matrix([sp.sympify(expr, locals=names) for expr in row])
                    for row in rows.values()), ZERO)
    force = total(data["force"])
    position = total(data["position"])
    return (force+jacobi(position+native_displacement())).applyfunc(sp.expand)


def solve(include_matrix=False):
    columns = [jacobi(mult*basis) for mult in (1, L) for basis in BASIS]
    target = read_sectors()
    polynomials = [[sp.Poly(value, *VARIABLES) for value in vector]
                   for vector in columns+[target]]
    keys = sorted({(i, powers) for rows in polynomials
                   for i, poly in enumerate(rows) for powers in poly.monoms()})
    table = sp.Matrix([[rows[i].coeff_monomial(powers) for rows in polynomials]
                       for i, powers in keys])
    matrix, rhs = table[:, :-1], table[:, -1]
    solution, free = matrix.gauss_jordan_solve(rhs)
    if free.rows or matrix*solution != rhs or matrix.shape != (24, 12):
        raise ArithmeticError("The twelve-coordinate matching system did not close.")
    report = {"rows": matrix.rows, "rank": matrix.rank(),
              "finite": list(map(str, solution[:6])), "logarithmic": list(map(str, solution[6:])),
              "nonzero_residuals": sum(q != 0 for q in matrix*solution-rhs)}
    if include_matrix:
        report.update(row_labels=[["n" if i == 0 else "v", *powers] for i, powers in keys],
                      jacobi_matrix=[list(map(str, row)) for row in matrix.tolist()],
                      force_target=list(map(str, rhs)), pivot_rows=list(matrix.T.rref()[1]))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", action="store_true", help="also print all 24 rows of the system")
    print(json.dumps(solve(parser.parse_args().matrix), indent=2))
