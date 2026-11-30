"""Logarithmic M^2 x W source-clock response in standard harmonic coordinates."""

import numpy as np


def clock_coefficient(binary):
    """Prefactor of (gamma_E+log(p*tau0)) acting on (r^2)'''' times v."""
    return (88.0 / 9.0) * binary.G**3 * binary.mu * binary.mass**2 / binary.c**11


def trace_jets(binary, state):
    """Return Newtonian fourth through seventh time derivatives of |x|² at a Cartesian state."""
    state = np.asarray(state, dtype=float)
    position, velocity = state[..., :3], state[..., 3:6]
    radius = np.linalg.norm(position, axis=-1)
    potential = binary.G * binary.mass / radius
    speed_squared = np.sum(velocity * velocity, axis=-1)
    s = np.sum(position * velocity, axis=-1) / radius
    s2 = s * s
    u, w = potential, speed_squared
    r4 = (2 * u / radius**2) * (u + 3*s2 - w)
    r5 = (-2 * u*s / radius**3) * (8*u + 15*s2 - 9*w)
    r6 = (2 * u / radius**4) * (
        8*u*u + u*(75*s2 - 17*w) + 105*s2*s2 - 90*s2*w + 9*w*w
    )
    r7 = (-2 * u*s / radius**5) * (
        172*u*u + u*(840*s2 - 396*w) + 945*s2*s2 - 1050*s2*w + 225*w*w
    )
    return np.stack((r4, r5, r6, r7), axis=-1)


def clock_displacement(binary, velocity, h4):
    """Equal-source-time position change for an inherited scalar field h4."""
    return clock_coefficient(binary) * h4 * np.asarray(velocity)


def clock_acceleration(binary, state, h5, h6):
    """Newtonian Jacobi action on the clock displacement, at absolute 5.5PN."""
    position, velocity = np.asarray(state)[:3], np.asarray(state)[3:6]
    radius = np.linalg.norm(position)
    acceleration = -binary.G * binary.mass * position / radius**3
    return clock_coefficient(binary) * (h6 * velocity + 2 * h5 * acceleration)


def logarithmic_fields(history, time, subtraction_time):
    """Return h4, h5, h6 from the causal log convolution of a scalar R5,R6,R7 history.

    The history integral includes the prescribed remote past and covers the
    observation time. Its sign is chosen for Laplace symbol gamma_E+log(p*tau0).
    """
    return -np.asarray(history.integral(time, subtraction_time, 1))
