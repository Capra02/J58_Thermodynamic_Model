"""
Gas Ideale module - Functions for ideal gas calculations
"""
import math

# Global constant for air gas constant (J/(kg*K))
R = 287.05


def heat_capacity_at_constant_pressure(k: float) -> float:
    """
    Calculate heat capacity at constant pressure for ideal gas.
    
    Args:
        k: Specific heat ratio (cp/cv)
    
    Returns:
        cp: Specific heat at constant pressure (J/(kg*K))
    """
    return R * k / (k - 1)


def sound_speed(t: float, k: float) -> float:
    """
    Calculate speed of sound for ideal gas.
    
    Args:
        t: Static temperature (K)
        k: Specific heat ratio
    
    Returns:
        a: Speed of sound (m/s)
    """
    return math.sqrt(k * R * t)


def static_temperature_from_Mach(T: float, M: float, k: float) -> float:
    """
    Calculate static temperature from total temperature and Mach number.
    
    Args:
        T: Total temperature (K)
        M: Mach number
        k: Specific heat ratio
    
    Returns:
        t: Static temperature (K)
    """
    coeff = 1 + (k - 1) / 2 * M ** 2
    return T / coeff


def static_pressure_from_Mach(P: float, M: float, k: float) -> float:
    """
    Calculate static pressure from total pressure and Mach number.
    
    Args:
        P: Total pressure (Pa)
        M: Mach number
        k: Specific heat ratio
    
    Returns:
        p: Static pressure (Pa)
    """
    coeff = 1 + (k - 1) / 2 * M ** 2
    esponente = k / (k - 1)
    return P / (coeff ** esponente)


def total_temperature_from_Mach(t: float, M: float, k: float) -> float:
    """
    Calculate total temperature from static temperature and Mach number.
    
    Args:
        t: Static temperature (K)
        M: Mach number
        k: Specific heat ratio
    
    Returns:
        T: Total temperature (K)
    """
    coeff = 1 + (k - 1) / 2 * M ** 2
    return t * coeff


def total_pressure_from_Mach(p: float, M: float, k: float) -> float:
    """
    Calculate total pressure from static pressure and Mach number.
    
    Args:
        p: Static pressure (Pa)
        M: Mach number
        k: Specific heat ratio
    
    Returns:
        P: Total pressure (Pa)
    """
    coeff = 1 + (k - 1) / 2 * M ** 2
    esponente = k / (k - 1)
    return p * (coeff ** esponente)


def Mach_from_pressure(p: float, P: float, k: float) -> float:
    """
    Calculate Mach number from static and total pressure.
    
    Args:
        p: Static pressure (Pa)
        P: Total pressure (Pa)
        k: Specific heat ratio
    
    Returns:
        M: Mach number
    """
    esponente = k / (k - 1)
    coeff = (P / p) ** (1 / esponente)
    return math.sqrt((coeff - 1) * 2 / (k - 1))
