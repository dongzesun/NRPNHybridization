"""Local two-charge recoil compensation through absolute 5.5PN."""


def local_correction(potential, radial_speed, speed_squared, nu):
    """Return the c^-9 velocity and c^-11 radial/velocity numerators."""
    c_0 = potential**4
    c_1 = potential**2
    c_2 = speed_squared**3
    c_3 = c_1*c_2
    c_4 = potential**3
    c_5 = radial_speed**4
    c_6 = speed_squared**2
    c_7 = radial_speed**2
    c_8 = c_0*c_7
    c_9 = c_1*c_5
    c_10 = c_4*speed_squared
    c_11 = potential**5
    c_12 = c_11*speed_squared
    c_13 = nu*radial_speed**5
    c_14 = nu*radial_speed**3
    c_15 = c_2*c_4*nu
    c_16 = c_0*c_6
    c_17 = c_4*c_6
    c_18 = speed_squared**4
    c_19 = radial_speed**6
    return (
        (48/35)*c_0*speed_squared + (96/7)*c_1*c_6*c_7 - 3128/105*c_10*c_7 - 88/35*c_3 + (128/7)*c_4*c_5 + (376/35)*c_4*c_6 - 368/105*c_8 - 72/7*c_9*speed_squared,
        -332/35*c_0*c_13 + (512/105)*c_0*c_14*speed_squared - 1548/35*c_10*c_13 + (152/105)*c_11*c_14 + (24/35)*c_12*nu*radial_speed + (132/7)*c_14*c_17 - 44/35*c_15*radial_speed + (188/35)*c_16*nu*radial_speed + (180/7)*c_4*nu*radial_speed**7,
        (510892/6615)*c_0*c_5*nu - 1647008/6615*c_0*c_5 + (1252/35)*c_0*c_6*nu + (154904/441)*c_0*c_7*speed_squared + (904/49)*c_1*c_18*nu - 3088/2205*c_1*c_18 - 128*c_1*c_19*nu*speed_squared + (56/3)*c_1*c_19*speed_squared + (13336/735)*c_1*c_2*c_7 + (1896/7)*c_1*c_5*c_6*nu - 6800/441*c_11*c_7*nu + (6712/245)*c_11*c_7 + (1504/1323)*c_11*nu*speed_squared - 137056/6615*c_12 - 32684/441*c_15 - 26072/315*c_16 - 684808/2205*c_17*c_7 + (524756/2205)*c_19*c_4*nu - 383024/2205*c_19*c_4 + (16000/441)*c_2*c_4 - 39936/245*c_3*c_7*nu - 30544/49*c_4*c_5*nu*speed_squared + (332536/735)*c_4*c_5*speed_squared + (349648/735)*c_4*c_6*c_7*nu - 256/7*c_6*c_9 - 312544/2205*c_8*nu*speed_squared,
    )
