"""Analytic Cartesian STF coefficients for the ordinary quadrupole tail."""

def derivative_6(potential, radial_speed, speed_squared, nu, log_one, log_infrared):
    common_0 = potential**3
    common_1 = radial_speed**4
    common_2 = common_1*potential
    common_3 = speed_squared**2
    common_4 = common_3*potential
    common_5 = potential**2
    common_6 = common_5*speed_squared
    common_7 = radial_speed**2
    common_8 = common_7*potential
    common_9 = common_8*speed_squared
    common_10 = common_5*common_7
    common_11 = radial_speed**3
    common_12 = common_11*potential
    common_13 = potential**4
    common_14 = radial_speed**6
    common_15 = potential*speed_squared**3
    common_16 = potential*radial_speed**5
    common_17 = common_0*radial_speed
    common_18 = common_4*radial_speed
    common_19 = common_12*speed_squared
    common_20 = common_6*radial_speed
    common_21 = common_11*common_5
    return (
        (16*common_0 - 210*common_10 - 1890*common_2 - 90*common_4 + 42*common_6 + 1260*common_9, 2100*common_12 + 360*common_5*radial_speed - 900*potential*radial_speed*speed_squared, -76*common_5 - 540*common_8 + 108*potential*speed_squared),
        (-1314*common_0*common_7*nu + 6862*common_0*common_7 + (1602/7)*common_0*nu*speed_squared - 21286/21*common_0*speed_squared - 10695*common_1*common_5*nu + 28230*common_1*common_5 + 1620*common_1*nu*potential*speed_squared - 17407*common_10*speed_squared - 312/7*common_13*nu - 596/7*common_13 - 2970*common_14*nu*potential + 990*common_14*potential - 360/7*common_15*nu - 1035/7*common_15 - 4005*common_2*speed_squared - 780/7*common_3*common_5*nu + (7967/7)*common_3*common_5 + 270*common_3*common_7*nu*potential + 2220*common_3*common_7*potential + 4863*common_5*common_7*nu*speed_squared, 2700*common_16*nu + 6030*common_16 + (9696/7)*common_17*nu - 49320/7*common_17 - 2700/7*common_18*nu + (900/7)*common_18 - 600*common_19*nu - 3650*common_19 - 15828/7*common_20*nu + (65840/7)*common_20 + 11160*common_21*nu - 24420*common_21, -460/7*common_0*nu + (15748/21)*common_0 - 2142*common_10*nu - 240*common_2*nu - 4540*common_2 + (648/7)*common_3*nu*potential - 1602/7*common_4 + 2996*common_5*common_7 - 352/7*common_6*nu - 2846/7*common_6 + 3090*common_7*potential*speed_squared - 360*common_9*nu),
    )

def derivative_6_insertion(potential, radial_speed, speed_squared, nu, log_one, log_infrared):
    common_0 = potential**4
    common_1 = common_0*radial_speed
    common_2 = potential**3
    common_3 = common_2*speed_squared
    common_4 = common_3*radial_speed
    common_5 = potential**2
    common_6 = common_5*radial_speed**5
    common_7 = radial_speed**3
    common_8 = common_2*common_7
    common_9 = common_5*speed_squared**2
    common_10 = common_9*radial_speed
    common_11 = common_5*common_7
    common_12 = common_11*speed_squared
    common_13 = common_5*radial_speed**4
    common_14 = radial_speed**2
    common_15 = common_14*common_2
    common_16 = common_14*common_5*speed_squared
    common_17 = common_2*radial_speed
    return (
        (48*common_1*nu + 96*common_1 - 3060*common_10*nu - 2700*common_10 + 630*common_12*nu + 23100*common_12 + 2280*common_4*nu + 5352*common_4 + 10710*common_6*nu - 30240*common_6 - 5004*common_8*nu - 13440*common_8, 416*common_0*nu + 832*common_0 - 11670*common_13*nu + 33600*common_13 + 5712*common_15*nu + 16560*common_15 - 4086*common_16*nu - 17820*common_16 - 1992*common_3*nu - 2944*common_3 + 2052*common_9*nu + 684*common_9, -8640*common_11 - 1424*common_17*nu - 4064*common_17 + 3024*common_5*common_7*nu + 1728*common_5*nu*radial_speed*speed_squared + 2592*common_5*radial_speed*speed_squared),
    )

def derivative_7(potential, radial_speed, speed_squared, nu, log_one, log_infrared):
    common_0 = radial_speed**5
    common_1 = potential**3
    common_2 = common_1*radial_speed
    common_3 = speed_squared**2
    common_4 = radial_speed**3
    common_5 = common_4*potential
    common_6 = common_5*speed_squared
    common_7 = potential**2
    common_8 = common_7*radial_speed*speed_squared
    common_9 = radial_speed**4
    common_10 = common_3*potential
    common_11 = radial_speed**2
    common_12 = common_11*common_7
    common_13 = common_7*radial_speed
    common_14 = potential*radial_speed**7
    common_15 = potential**4
    common_16 = common_15*radial_speed
    common_17 = potential*speed_squared**3
    common_18 = common_17*radial_speed
    common_19 = common_0*potential
    common_20 = common_19*speed_squared
    common_21 = common_2*speed_squared
    common_22 = common_0*common_7
    common_23 = common_1*common_4
    common_24 = 35640*nu
    common_25 = common_10*common_4
    common_26 = common_13*common_3
    common_27 = common_4*common_7
    common_28 = common_27*speed_squared
    common_29 = potential*radial_speed**6
    common_30 = common_10*radial_speed
    return (
        (20790*common_0*potential - 168*common_2 + 3150*common_3*potential*radial_speed + 5040*common_4*common_7 - 18900*common_6 - 2016*common_8, -176*common_1 - 1080*common_10 + 15120*common_11*potential*speed_squared - 6720*common_12 + 1128*common_7*speed_squared - 22680*common_9*potential, 1680*common_13 + 5880*common_5 - 2520*potential*radial_speed*speed_squared),
        (38610*common_14*nu - 12870*common_14 + (8952/7)*common_16*nu - 77776/21*common_16 + 900*common_18*nu + 5475*common_18 - common_20*common_24 + 49995*common_20 - 65988/7*common_21*nu + (343380/7)*common_21 + 150930*common_22*nu - 372960*common_22 + 31344*common_23*nu - 142608*common_23 + 4050*common_25*nu - 36000*common_25 + (53982/7)*common_26*nu - 352104/7*common_26 - 97740*common_28*nu + 320880*common_28, -34056*common_1*common_11*nu + 142152*common_1*common_11 + (15488/7)*common_1*nu*speed_squared - 432800/21*common_1*speed_squared - 7410*common_10*common_11 + 1440*common_11*common_3*nu*potential + 61272*common_11*common_7*nu*speed_squared - 196884*common_12*speed_squared - 6488/7*common_15*nu + (130360/21)*common_15 - 3420/7*common_17*nu - 1170/7*common_17 - common_24*common_29 - 64350*common_29 - 1620/7*common_3*common_7*nu + (88866/7)*common_3*common_7 - 156480*common_7*common_9*nu + 320490*common_7*common_9 + 22140*common_9*nu*potential*speed_squared + 54990*common_9*potential*speed_squared, 4860*common_19*nu + 46890*common_19 + (33640/7)*common_2*nu - 452296/21*common_2 + 33000*common_27*nu - 45048*common_27 - 10980/7*common_30*nu + (52170/7)*common_30 + 960*common_6*nu - 43440*common_6 - 29160/7*common_8*nu + (106152/7)*common_8),
    )
