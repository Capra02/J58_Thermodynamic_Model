import math
from typing import Any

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

# Reference (standard-day) conditions used to correct speeds and mass flows
# for the compressor/turbine maps
T_REF = 288.15  # K, standard-day reference temperature
P_REF = 101325.0  # Pa, standard-day reference pressure

def corrected_speed(n_physical, t_total, t_ref=T_REF):
    """Physical shaft speed referred to the map reference temperature"""
    return n_physical / math.sqrt(t_total / t_ref)

def corrected_flow(m_dot, t_total, p_total, p_ref=P_REF, t_ref=T_REF):
    """Mass flow referred to the map reference conditions (corrected flow)"""
    return m_dot * math.sqrt(t_total / t_ref) / (p_total / p_ref)