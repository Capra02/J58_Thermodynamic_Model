"""
Componenti module - Functions for aircraft engine component calculations
"""
import math
import gas_ideale
from gas_ideale import (
    sound_speed, static_pressure_from_Mach, 
    static_temperature_from_Mach, total_pressure_from_Mach,
    total_temperature_from_Mach, heat_capacity_at_constant_pressure,
    Mach_from_pressure
)


def free_stream(t: float, p: float, M: float, k: float):
    """
    Calculate flow properties at free stream.
    
    Args:
        t: Static temperature (K)
        p: Static pressure (Pa)
        M: Mach number
        k: Specific heat ratio
    
    Returns:
        Tuple containing: T, P, t, p, d, M, a, v, k
    """
    T = total_temperature_from_Mach(t, M, k)
    P = total_pressure_from_Mach(p, M, k)
    a = sound_speed(t, k)
    v = a * M
    d = p / (gas_ideale.R * t)
    return T, P, t, p, d, M, a, v, k


def intake(T1: float, P1: float, k1: float, p_ratio: float, M2: float, mf1: float):
    """
    Calculate outlet properties from intake.
    
    Args:
        T1: Inlet total temperature (K)
        P1: Inlet total pressure (Pa)
        k1: Specific heat ratio
        p_ratio: Pressure recovery ratio
        M2: Outlet Mach number
        mf1: Inlet mass flow rate (kg/s)
    
    Returns:
        Tuple containing: T2, P2, t2, p2, d2, M2, a2, v2, k2, mf2
    """
    # Total properties
    P2 = P1 * p_ratio
    T2 = T1
    
    # Static and kinematic properties
    p2 = static_pressure_from_Mach(P2, M2, k1)
    t2 = static_temperature_from_Mach(T2, M2, k1)
    a2 = sound_speed(t2, k1)
    v2 = a2 * M2
    d2 = p2 / (gas_ideale.R * t2)
    k2 = k1
    mf2 = mf1
    
    return T2, P2, t2, p2, d2, M2, a2, v2, k2, mf2


def compressore(T1: float, P1: float, k1: float, OPR: float, eta_comp: float, M2: float, mf1: float):
    """
    Calculate outlet properties from compressor.
    
    Args:
        T1: Inlet total temperature (K)
        P1: Inlet total pressure (Pa)
        k1: Specific heat ratio
        OPR: Overall pressure ratio
        eta_comp: Compressor isentropic efficiency
        M2: Outlet Mach number
        mf1: Inlet mass flow rate (kg/s)
    
    Returns:
        Tuple containing: T2, P2, t2, p2, d2, M2, a2, v2, k2, H2, Power, mf2
    """
    # Total properties
    P2 = OPR * P1
    TR_compr = OPR ** ((k1 - 1) / k1)
    T2_ise = TR_compr * T1
    T2 = (T2_ise - T1) / eta_comp + T1
    
    # Enthalpy change and power
    cp = heat_capacity_at_constant_pressure(k1)
    H1 = cp * T1
    H2 = cp * T2
    dH = H2 - H1
    Power = dH * mf1
    
    # Static and kinematic properties
    p2 = static_pressure_from_Mach(P2, M2, k1)
    t2 = static_temperature_from_Mach(T2, M2, k1)
    a2 = sound_speed(t2, k1)
    v2 = a2 * M2
    d2 = p2 / (gas_ideale.R * t2)
    
    k2 = k1
    mf2 = mf1
    
    return T2, P2, t2, p2, d2, M2, a2, v2, k2, H2, Power, mf2


def bypass(T1: float, P1: float, mf1: float, MFR: float):
    """
    Calculate outlet properties from bypass.
    
    Args:
        T1: Inlet total temperature (K)
        P1: Inlet total pressure (Pa)
        mf1: Inlet mass flow rate (kg/s)
        MFR: Mass flow ratio
    
    Returns:
        Tuple containing: T2, P2, t2, p2, d2, M2, a2, v2, k2, mf2
    """
    # Total properties
    P2 = P1
    T2 = T1
    
    # Static and kinematic properties (not updated - marked as NaN in original)
    p2 = float('nan')
    t2 = float('nan')
    a2 = float('nan')
    v2 = float('nan')
    d2 = float('nan')
    k2 = float('nan')
    M2 = float('nan')
    
    mf2 = mf1 * MFR
    
    return T2, P2, t2, p2, d2, M2, a2, v2, k2, mf2


def combustore(T2: float, P1: float, k1: float, H1: float, p_ratio: float, 
                LHV: float, eta: float, M2: float, mf1: float):
    """
    Calculate outlet properties from combustor.
    
    Args:
        T2: Outlet total temperature (K)
        P1: Inlet total pressure (Pa)
        k1: Specific heat ratio
        H1: Inlet enthalpy (J/kg)
        p_ratio: Pressure ratio
        LHV: Lower heating value (J/kg)
        eta: Combustion efficiency
        M2: Outlet Mach number
        mf1: Inlet mass flow rate (kg/s)
    
    Returns:
        Tuple containing: T2, P2, t2, p2, d2, M2, a2, v2, k2, mf_fuel, mf2
    """
    # Total properties
    P2 = P1 * p_ratio
    cp = heat_capacity_at_constant_pressure(k1)
    H2 = cp * T2
    f = (H2 - H1) / (LHV * eta - H1)
    
    # Static and kinematic properties
    p2 = static_pressure_from_Mach(P2, M2, k1)
    t2 = static_temperature_from_Mach(T2, M2, k1)
    a2 = sound_speed(t2, k1)
    v2 = a2 * M2
    d2 = p2 / (gas_ideale.R * t2)
    k2 = k1
    
    mf_fuel = mf1 * f
    mf2 = mf1 * (1 + f)
    
    return T2, P2, t2, p2, d2, M2, a2, v2, k2, mf_fuel, mf2


def turbina(T1: float, P1: float, k1: float, Power: float, eta_mech: float, 
            eta_turb: float, M2: float, mf1: float):
    """
    Calculate outlet properties from turbine.
    
    Args:
        T1: Inlet total temperature (K)
        P1: Inlet total pressure (Pa)
        k1: Specific heat ratio
        Power: Required power (W)
        eta_mech: Mechanical efficiency
        eta_turb: Turbine isentropic efficiency
        M2: Outlet Mach number
        mf1: Inlet mass flow rate (kg/s)
    
    Returns:
        Tuple containing: T2, P2, t2, p2, d2, M2, a2, v2, k2, mf2
    """
    # Turbine calculations
    dH = Power / mf1
    dH_turb = dH / eta_mech
    cp = heat_capacity_at_constant_pressure(k1)
    T2 = T1 - dH_turb / cp
    T2_ise = (T2 - T1) / eta_turb + T1
    TR_ise_turb = T2_ise / T1
    PR_turb = TR_ise_turb ** (k1 / (k1 - 1))
    P2 = P1 * PR_turb
    
    # Static and kinematic properties
    p2 = static_pressure_from_Mach(P2, M2, k1)
    t2 = static_temperature_from_Mach(T2, M2, k1)
    a2 = sound_speed(t2, k1)
    v2 = a2 * M2
    d2 = p2 / (gas_ideale.R * t2)
    k2 = k1
    mf2 = mf1
    
    return T2, P2, t2, p2, d2, M2, a2, v2, k2, mf2


def nozzle(T1: float, P1: float, k1: float, p_ratio: float, p0: float, mf1: float):
    """
    Calculate outlet properties from nozzle.
    
    Args:
        T1: Inlet total temperature (K)
        P1: Inlet total pressure (Pa)
        k1: Specific heat ratio
        p_ratio: Pressure ratio
        p0: Ambient static pressure (Pa)
        mf1: Inlet mass flow rate (kg/s)
    
    Returns:
        Tuple containing: T2, P2, t2, p2, d2, M2, a2, v2, k2, mf2
    """
    # Total properties
    T2 = T1
    P2 = P1 * p_ratio
    
    # Static properties at nozzle exit
    p2_sonic = static_pressure_from_Mach(P2, 1, k1)
    
    if p2_sonic > p0:
        # Nozzle in sonic conditions
        M2 = 1.0
        p2 = p2_sonic
    else:
        # Nozzle in subsonic conditions
        p2 = p0
        M2 = Mach_from_pressure(p2, P2, k1)
    
    t2 = static_temperature_from_Mach(T2, M2, k1)
    a2 = sound_speed(t2, k1)
    v2 = a2 * M2
    d2 = p2 / (gas_ideale.R * t2)
    k2 = k1
    mf2 = mf1
    
    return T2, P2, t2, p2, d2, M2, a2, v2, k2, mf2


def mixer(T1: float, P1: float, k1: float, mf1: float, 
          T3: float, P3: float, k3: float, mf3: float,
          p_ratio_hot: float, p_ratio_cold: float):
    """
    Calculate outlet properties from mixer.
    
    Note: This function has an error in the original MATLAB code (A5 = A2 + A5)
    and references undefined variables. The implementation below follows the
    corrected logic based on the intended purpose.
    
    Args:
        T1: Hot stream inlet total temperature (K)
        P1: Hot stream inlet total pressure (Pa)
        k1: Hot stream specific heat ratio
        mf1: Hot stream mass flow rate (kg/s)
        T3: Cold stream inlet total temperature (K)
        P3: Cold stream inlet total pressure (Pa)
        k3: Cold stream specific heat ratio
        mf3: Cold stream mass flow rate (kg/s)
        p_ratio_hot: Hot stream pressure ratio
        p_ratio_cold: Cold stream pressure ratio
    
    Returns:
        Tuple containing: T6, P6, t6, p6, d6, M6, a6, v6, k6, mf6
    """
    # Calculate total properties at mixer inlets
    T2 = T1
    P2 = P1 * p_ratio_hot
    mf2 = mf1
    k2 = k1
    
    T4 = T3
    P4 = P3 * p_ratio_cold
    mf4 = mf3
    k4 = k3
    
    # Mixed stream total properties
    mf5 = mf2 + mf4
    T5 = (mf2 * T2 + mf4 * T4) / mf5
    k5 = (mf2 * k2 + mf4 * k4) / mf5
    
    # Initial guess for static pressure
    p5 = P4
    
    # Iterative calculation
    M5 = 1.0  # Initial guess
    toll = 1
    
    while toll > 1e-4:
        M2 = Mach_from_pressure(p5, P2, k2)
        M4 = Mach_from_pressure(p5, P4, k4)
        
        t2 = static_temperature_from_Mach(T2, M2, k2)
        t4 = static_temperature_from_Mach(T4, M4, k4)
        t5 = static_temperature_from_Mach(T5, M5, k5)
        
        v2 = M2 * sound_speed(t2, k2)
        v4 = M4 * sound_speed(t4, k4)
        v5 = M5 * sound_speed(t5, k5)
        
        d2 = p5 / (gas_ideale.R * t2)
        d4 = p5 / (gas_ideale.R * t4)
        d5 = p5 / (gas_ideale.R * t5)
        
        A2 = mf2 / (d2 * v2)
        A4 = mf4 / (d4 * v4)
        A5 = A2 + A4  # Fixed from original: A5 = A2 + A5
        
        I2 = mf2 * v2 + p5 * A2
        I4 = mf4 * v4 + p5 * A4
        I5 = I2 + I4
        
        p6_new = (I5 - mf5 * v5) / A5
        toll = abs(p6_new / p5 - 1)
        p6 = p6_new
        
        # Update M5 for next iteration
        M5 = Mach_from_pressure(p6, P2, k5)
    
    # Final properties
    p2 = static_pressure_from_Mach(P2, M2, k2)
    t2 = static_temperature_from_Mach(T2, M2, k2)
    a2 = sound_speed(t2, k2)
    v2 = a2 * M2
    d2 = p2 / (gas_ideale.R * t2)
    k2_out = k2
    mf2_out = mf1
    
    return T2, P2, t2, p2, d2, M2, a2, v2, k2_out, mf2_out
