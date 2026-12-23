"""International Standard Atmosphere (ISA) model."""

import math

from Helpers.ideal_gas import R


def isa(h):
    """Static temperature [K] and pressure [Pa] at altitude h [m]."""
    g, R_air, L = 9.80665, R, 0.0065
    t11 = 288.15 - L * 11000
    p11 = 101325 * (t11 / 288.15) ** (g / (R_air * L))
    if h <= 11000:
        t = 288.15 - L * h
        p = 101325 * (t / 288.15) ** (g / (R_air * L))
    else:
        t = t11
        p = p11 * math.exp(-g * (h - 11000) / (R_air * t11))
    return t, p
