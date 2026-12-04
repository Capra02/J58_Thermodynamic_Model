import math
from typing import Any

from Helpers.project_dataclasses import FlowState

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

def specific_heat_capacity(k):
    """Returns specific heat capacity of ideal gas"""
    return R*k/(k-1)

def static_temperature_from_mach(T,M,k):
    """Returns the static temperature from the total temperature and mach number for an ideal gas"""
    return T / (1 + (k-1)/2 * M**2)

def static_pressure_from_mach(P: float, M: float, k: float) -> Any:
    """Returns the static pressure from the total pressure and mach number for an ideal gas"""
    M_factor = (1+ (k-1)/2*M**2)
    exponent = k/(k-1)
    return P / M_factor **exponent

def mach_from_pressure(P,p,k):
    """Returns the mach number from total and static pressure for an isentropic ideal gas, subsonic branch"""
    return math.sqrt(2/(k-1) * ((P/p)**((k-1)/k) - 1))

def free_stream(t, p, M, k):
    """Free stream station, from static temperature, static pressure and mach number"""
    T = total_temperature_from_mach(t, M, k)
    P = total_pressure_from_mach(p, M, k)
    d = p / (R * t)
    a = sound_speed(t, k)
    v = a * M
    return FlowState(T, P, specific_heat_capacity(k) * T, t, p,
                     specific_heat_capacity(k) * t, d, M, a, v)