"""Generated SH corrections to the exact incoming Kepler parabola.

Source: generate/parabolic_incoming.py. p²=r_p c²/(Gm).
Each row gives constant and ln(R/r0) coefficients in the two fixed axes.
"""
import math


def coefficients(p, nu, second_log=0., tail_constant=0.):
    return (
        (0, 0, 0, 0),
        (0, 0, 0, 0),
        (-5/2*(nu - 2), 0, 0, 0),
        (0, 0, -3*p*(nu - 2), 0),
        ((1/4)*(-5*nu**2 + 12*nu*p**2 + 19*nu - 16*p**2 - 48), 0, 0, 0),
        ((32/21)*math.sqrt(2)*nu, 0, (4/5)*p*(-10*nu + 3*p**2 - 5), 0),
        ((7/12)*nu**3 - 5/2*nu**2*p**2 - 65/12*nu**2 + 3*nu*p**4 + (37/2)*nu*p**2 + (41/48)*math.pi**2*nu + (12329/315)*nu - 24/5*p**4 - 16*p**2 - 80/3, -22/3*nu, (808/315)*math.sqrt(2)*nu*p, 0),
        ((4/945)*math.sqrt(2)*nu*(-1120*nu + 152*p**2 - 555), 0, (1/5040)*p*(2940*nu**3 - 12600*nu**2*p**2 + 23100*nu**2 + 15120*nu*p**4 + 6120*nu*p**2 + 61988*nu + 7995*math.pi**2*nu - 8928*p**4 - 60480*p**2 - 215040), -44/3*nu*p),
        (-16*nu**2*p**2 - 808/3*nu**2*second_log - 2267/45*nu**2 + (1063/160)*math.pi**2*nu**2 + (144/7)*nu*p**4 + (369/1120)*math.pi**2*nu*p**2 + (8341/105)*nu*p**2 + (394/3)*nu*second_log + (1408/75)*nu*tail_constant - 47/240*math.pi**2*nu + (2586149/12600)*nu - 72/35*p**6 - 28/5*p**4 - 16*p**2 - 16*second_log + 48/5, -120*nu**2 + (1918/25)*nu, (4/315)*math.sqrt(2)*nu*p*(-1132*nu + 409*p**2 + 169), 0),
        (-4/93555*math.sqrt(2)*nu*(-127590*nu**2 - 163788*nu*p**2 - 604590*nu + 96642*p**4 + 330894*p**2 + 2685875), 0, (1/680400)*p*(-255150*nu**4 + 1587600*nu**3*p**2 - 4706100*nu**3 - 3402000*nu**2*p**4 - 7970400*nu**2*p**2 - 406425600*nu**2*second_log + 21415770*nu**2 + 6372945*math.pi**2*nu**2 + 2721600*nu*p**6 + 19796400*nu*p**4 + 2341305*math.pi**2*nu*p**2 + 49578480*nu*p**2 + 188697600*nu*second_log - 6741504*nu*tail_constant + 3364155*math.pi**2*nu + 356012930*nu - 3551040*p**6 - 11482560*p**4 - 69310080*p**2 - 21772800*second_log - 80559360), (1/680400)*p*(-173275200*nu**2 - 19958400*nu*p**2 + 18402048*nu)),
    )
