import math
import ideal_gas

# Global constant for air gas constant (J/(kg*K))
R = 287.05

def total_pressure_from_mach(p,M,k):
    """Returns the total pressure from the static pressure and mach number for an ideal gas"""
    M_factor = (1+ (k-1)/2*M**2)
    exponent = k/(k-1)
    return p * M_factor **exponent

def total_temperature_from_mach(t,M,k):
    """Returns the total pressure from the static pressure and mach number for an ideal gas"""
    return t * (1+ (k-1)/2 * M**2)  

def sound_speed(t,k):
    """Returns the sound speed from temperature for an ideal coefficient"""
    return math.sqrt(k*R*t)

def heat_coefficient(k):
    """Returns specific heat of ideal gas"""
    return R*k/(k-1)