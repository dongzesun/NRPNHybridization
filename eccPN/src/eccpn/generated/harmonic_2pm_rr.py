"""Harmonic relative 5.5PN force coefficients at second post-Minkowskian order."""


def normal(radial_speed, speed_squared, nu):
    return (
        + radial_speed**9 * (66*(-21*nu**2 + 6*nu - 10))
        + radial_speed**7*speed_squared * ((9/4)*(14*nu**3 + 2485*nu**2 - 318*nu + 563))
        + radial_speed**5*speed_squared**2 * (-357/2*nu**3 - 29359/4*nu**2 + 1117*nu - 897)
        + radial_speed**3*speed_squared**3 * ((1/84)*(29106*nu**3 + 269919*nu**2 - 68918*nu + 26242))
        + radial_speed*speed_squared**4 * ((1/4620)*(-921690*nu**3 - 593307*nu**2 + 352264*nu - 162867))
    )

def along_velocity(radial_speed, speed_squared, nu):
    return (
        + radial_speed**8 * (9*(105*nu**2 + 14*nu + 143/2))
        + radial_speed**6*speed_squared * (-7*((1/2)*nu**3 + (2349/4)*nu**2 + 201*nu + 551/4))
        + radial_speed**4*speed_squared**2 * ((3/28)*(210*nu**3 + 54969*nu**2 + 14474*nu + 3000))
        + radial_speed**2*speed_squared**3 * ((1/420)*(-21546*nu**3 - 1244349*nu**2 - 118912*nu + 4366))
        + speed_squared**4 * ((1/13860)*(447678*nu**3 + 3400551*nu**2 - 85646*nu - 67055))
    )
