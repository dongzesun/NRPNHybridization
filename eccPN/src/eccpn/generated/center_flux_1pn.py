"""Next-order instantaneous CM flux from the source STF expansion."""


def normal(potential, radial_speed, speed_squared, nu):
    return (
        + potential**5 * ((256/945)*(3*nu - 1))
        + potential**4*radial_speed**2 * ((8/6615)*(846*nu - 20813))
        + potential**4*speed_squared * ((16/6615)*(15101 - 2736*nu))
        + potential**3*radial_speed**4 * ((4/245)*(929*nu - 977))
        + potential**3*radial_speed**2*speed_squared * ((4/2205)*(12529 - 14361*nu))
        + potential**3*speed_squared**2 * ((8/2205)*(3384*nu - 2045))
        + potential**2*radial_speed**4*speed_squared * ((96/49)*(3*nu - 1))
        + potential**2*radial_speed**2*speed_squared**2 * ((8/105)*(43 - 141*nu))
        + potential**2*speed_squared**3 * ((8/315)*(162*nu - 79))
    )

def along_velocity(potential, radial_speed, speed_squared, nu):
    return (
        + potential**4*radial_speed * ((64/6615)*(135*nu - 1193))
        + potential**3*radial_speed**3 * ((4/441)*(1721 - 1047*nu))
        + potential**3*radial_speed*speed_squared * ((4/735)*(1985*nu - 1889))
        + potential**2*radial_speed**5 * ((680/147)*(1 - 3*nu))
        + potential**2*radial_speed**3*speed_squared * ((4/105)*(783*nu - 208))
        + potential**2*radial_speed*speed_squared**2 * ((4/735)*(626 - 2991*nu))
    )
