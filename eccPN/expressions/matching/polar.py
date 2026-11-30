"""Dimensional scalar, gravitational and mixed dipoles of a Schwarzschild exterior.

Run with Python 3 and SymPy. Frequencies are Laplace frequencies. Coefficients
use the areal-radius basis (2 M_d)^b k^(2j) R^(t+2j-bh) through b=2, j=1.
"""
import json

import sympy as sp


epsilon, z = sp.symbols("epsilon z")
N = 2 + epsilon
h = N - 1
f = 1 - z


def potential(kind, ell):
    angular = ell * (ell + h)
    if kind == "scalar":
        return f * (angular + N*(N-2)*f/4 + N*h*z/2)
    m = angular - N
    H = m + N*(N+1)*z/2
    Q = (16*m**3 + 4*N*(N+2)*m**2
         - 12*N*((N-4)*m+N*(N+1)*(N-2))*m*z
         + N*(N+1)*(4*(2*N**2-3*N+4)*m+N*(N-2)*(N-4)*(N+1))*z**2
         + N**4*(N+1)**2*z**3)
    return f*Q/(16*H**2)


def coefficients(expression):
    return [sp.factor(expression.diff(z, i).subs(z, 0)/sp.factorial(i)) for i in range(3)]


def coefficients_of_solution(kind, ell, exponent, source=None):
    values = {}
    v = coefficients(potential(kind, ell))
    for j in range(2):
        for b in range(3):
            q = exponent + 2*j - b*h
            rhs = values.get((j-1, b), 0)
            if source is not None:
                rhs += source(j, b)
            for i in range(1, b+1):
                t = q + i*h
                curvature = -2*t*(t-1)+h*t if i == 1 else t*(t-1)-h*t
                rhs -= (curvature-v[i])*values[j, b-i]
            den = sp.factor(q*(q-1)-v[0])
            if den == 0:
                assert sp.factor(rhs) == 0
                # Unit free master. Independent homogeneous coordinate waves are set to zero.
                values[j, b] = sp.Integer(source is None and (j, b) == (0, 0))
            else:
                values[j, b] = sp.factor(rhs/den)
    return values


def mixed_operator(scalar_dipole):
    """Metric-density reconstruction, after using the gravitational master equation."""
    m = 2*(2+h)-N
    H = m + N*(N+1)*z/2
    py = (N**3*(N-1)*(N+1)**2*z**3 + 2*N*(N**2-1)*(4*m-N*(N-2)*(N+1))*z**2
          + 4*N*(N-1)*(3*m+N*(N+1))*m*z)
    qy = N*(N-1)*(N+1)*z**2 - 2*(N-1)*(m+N*(N+1))*z
    pz = N*(N+1)*z**2 + (2*(2*N-1)*m+N*(N+1)*(N-2))*z - 2*N*m
    K, T = -py/(16*H**2), qy/(4*H)
    rho_prime = sum((1-i*h)*scalar_dipole[0, i]*z**i for i in range(3))
    def radial(expr):
        return -h*z*expr.diff(z)
    A = f*(radial(f*rho_prime*K)+N*f*rho_prime*K/2+rho_prime*T*potential("polar", 2)/f)
    C = f*(f*rho_prime*K+radial(f*rho_prime*T)+N*f*rho_prime*T/2+rho_prime*T*(f-h*z))
    E = f*(radial(rho_prime)+(N/2+2)*rho_prime) + rho_prime*(T+pz/(4*H))
    return [coefficients(expr) for expr in (A, C, E)]


def mixed_dipole(scalar, gravitational, power):
    A, C, E = mixed_operator(scalar)
    def source(j, b):
        result = 0
        for i in range(b+1):
            d = power + 2*j - (b-i)*h
            result += (A[i]+C[i]*d)*gravitational[j, b-i]
            result += E[i]*gravitational.get((j-1, b-i), 0)
        return result
    return coefficients_of_solution("scalar", 1, power+1, source)


def residue_finite(expr):
    regular = sp.cancel(epsilon*expr)
    return (sp.factor(regular.subs(epsilon, 0)),
            sp.factor(regular.diff(epsilon).subs(epsilon, 0)))


def solve():
    scalar = coefficients_of_solution("scalar", 1, 1+N/2)
    polar = coefficients_of_solution("polar", 2, 2+N/2)
    decaying_power = -1-N/2
    polar_out = coefficients_of_solution("polar", 2, decaying_power)
    mixed = mixed_dipole(scalar, polar_out, decaying_power)
    # R/rho at fixed harmonic field radius, expanded in M_d/rho^h.
    a = -2*scalar[0, 1]
    b = sp.factor(-4*scalar[0, 2] + (h-1)*2*scalar[0, 1]*a)
    t = 2-N
    returned = (4*mixed[1, 2] + 2*mixed[1, 1]*(t-h)*a
                + mixed[1, 0]*(t*b+t*(t-1)*a**2/2))
    charge = (N+1)/(N+3)*returned
    residue, finite = residue_finite(charge)
    # M_d² rho^(-2 epsilon) contributes 1+epsilon*(1-2 L_rho).
    assert (residue, finite+residue) == (sp.Rational(13,35), -sp.Rational(3781,7350))
    pairs = {"regular_scalar": residue_finite(4*scalar[1, 2]),
             "regular_gravitational": residue_finite(4*polar[1, 2]),
             "mixed_decaying_areal": residue_finite(4*mixed[1, 2]),
             "effective_charge_finite_at_L_rho_zero": (residue, finite+residue)}
    return {key: [str(value) for value in pair] for key, pair in pairs.items()}


if __name__ == "__main__":
    print(json.dumps(solve(), indent=2))
