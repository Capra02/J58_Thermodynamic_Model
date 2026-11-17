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

def static_pressure_from_mach(P,M,k):
    """Calculates static pressure from Mach"""
    M_factor = (1+ (k-1)/2*M**2)
    exponent = k/(k-1)
    return P/M_factor**exponent

def static_temperature_from_mach(T,M,k):
    """Calculates static temperature from Mach"""
    return T / (1+ (k-1)/2 * M**2) 

def mach_from_pressure(P,p,k):
    """Mach from static and temperature for ideal gas"""
    exponent = k/(k-1)
    M_factor = (P/p)**(1/exponent)
    return math.sqrt((M_factor-1)**2) ## to fix