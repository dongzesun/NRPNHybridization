"""Generated STF coefficients of the eighth Newtonian mass-quadrupole derivative."""


def eighth_coefficients(u, s, w):
    return (
        s**2*(s**2*(-270270*s**2*u + u*(-103950*u + 311850*w)) + u*(u*(-2520*u + 64260*w) - 85050*w**2)) + u*(u*(u*(344*u + 720*w) - 4086*w**2) + 3150*w**3),
        s*(s**2*(291060*s**2*u + u*(126000*u - 264600*w)) + u*(u*(9072*u - 47376*w) + 44100*w**2)),
        s**2*(-75600*s**2*u + u*(-32760*u + 50400*w)) + u*(u*(-1856*u + 5328*w) - 3600*w**2),
    )
