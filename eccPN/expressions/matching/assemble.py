"""Reconstruct the two complete, momentum-independent SH polynomials at grade eleven."""
import argparse
import csv
from pathlib import Path

import sympy as sp

from solve import BASIS, L, S, U, W, ZERO, jacobi, solve

NU = sp.Symbol("nu")
TABLE = Path(__file__).resolve().parents[1] / "tables" / "reaction.tsv"

def read_polynomials():
    names = ("family_zero", "first_mass", "matched_local")
    vectors = {name: ZERO.copy() for name in names}
    with TABLE.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["quantity"] not in vectors:
                continue
            coeff = sp.sympify(row["coefficient"], locals={"nu": NU, "lh": L})
            power = U**int(row["u"]) * S**int(row["s"]) * W**int(row["w"])
            vectors[row["quantity"]][("n","v").index(row["slot"])] += coeff*power
    return vectors

def assemble():
    rows = read_polynomials()
    match = solve()
    shift = sum(((sp.sympify(f) + L*sp.sympify(k))*basis
                 for f,k,basis in zip(match["finite"],match["logarithmic"],BASIS)), ZERO)
    total = rows["family_zero"] + rows["first_mass"] + NU**2*jacobi(shift)
    residual = (total - rows["matched_local"]).applyfunc(sp.expand)
    if residual != ZERO:
        raise ArithmeticError(f"Unmatched 5.5PN coefficient: {residual}")
    return total.applyfunc(sp.expand)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--latex", action="store_true", help="also print the n and v polynomials in TeX")
    args = parser.parse_args()
    result = assemble()
    print("Complete local 5.5PN polynomial: radial and velocity residuals (0, 0).")
    if args.latex:
        for component in result:
            print(sp.latex(component))
