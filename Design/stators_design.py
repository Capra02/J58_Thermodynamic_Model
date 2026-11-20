import ideal_gas
from ideal_gas import R
from dataclasses import dataclass


@dataclass
class FreeStreamResult:
    """Result of free stream station calculations"""
    T: float      # Total temperature
    P: float      # Total pressure
    t: float      # Static temperature
    p: float      # Static pressure
    d: float      # Density
    M: float      # Mach number
    a: float      # Speed of sound
    v: float      # Velocity


@dataclass
class IntakeResult:
    """Result of intake station calculations"""
    T: float      # Total temperature out
    P: float      # Total pressure out
    t: float      # Static temperature out
    p: float      # Static pressure out
    d: float      # Density out
    M: float      # Mach number
    a: float      # Speed of sound out
    v: float      # Velocity out


@dataclass
class NozzleResult:
    """Result of nozzle station calculations"""
    T: float      # Total temperature out
    P: float      # Total pressure out
    t: float      # Static temperature out
    p: float      # Static pressure out
    d: float      # Density out
    M: float      # Mach number
    a: float      # Speed of sound out
    v: float      # Velocity out


@dataclass
class CombustorResult:
    """Result of combustor station calculations"""
    T: float      # Total temperature out
    P: float      # Total pressure out
    t: float      # Static temperature out
    p: float      # Static pressure out
    d: float      # Density out
    M: float      # Mach number
    a: float      # Speed of sound out
    v: float      # Velocity out
    H: float      # Enthalpy out
    f: float      # Fuel-to-air ratio

def free_stream(t, p, M, k):
    """Free stream station, from static temperature, static pressure and mach number"""
    T = ideal_gas.total_temperature_from_mach(t, M, k)
    P = ideal_gas.total_pressure_from_mach(p, M, k)
    t = t
    p = p
    d = p / (R * t)
    a = ideal_gas.sound_speed(t, k)
    v = a * M
    return FreeStreamResult(T, P, t, p, d, M, a, v)


def intake(T_in, P_in: float, k, p_ratio, M_out):
    T_out = T_in  # Adiabatic Intake
    P_out = P_in * p_ratio
    t_out = ideal_gas.static_temperature_from_mach(T_out, M_out, k)
    p_out = ideal_gas.static_pressure_from_mach(P_out, M_out, k)
    d_out = p_out / (R * t_out)
    a_out = ideal_gas.sound_speed(t_out, k)
    v_out = a_out * M_out
    return IntakeResult(T_out, P_out, t_out, p_out, d_out, M_out, a_out, v_out)


def nozzle(T_in, P_in, k, p_ratio, p_amb):
    """Convergent nozzle station"""
    P_out = P_in * p_ratio
    T_out = T_in
    p_sonic = ideal_gas.static_pressure_from_mach(P_in, 1, k)
    # TODO Convergent-divergent nozzle
    if p_sonic > p_amb:
        M_out = 1
        p_out = p_sonic
    else:
        p_out = p_amb
        M_out = ideal_gas.mach_from_pressure(P_out, p_out, k)

    t_out = ideal_gas.static_temperature_from_mach(T_out, M_out, k)
    a_out = ideal_gas.sound_speed(t_out, k)
    v_out = M_out * a_out
    d_out = p_out / (R * t_out)
    return NozzleResult(T_out, P_out, t_out, p_out, d_out, M_out, a_out, v_out)


def combustor(T_in, P_in, k, H_in, p_ratio, LHV, eta, M_out):
    """Combustor station, for simplicity the non-total combustion is evaluated with an efficiency eta"""
    T_out = T_in  # prescribed total temperature
    P_out = P_in * p_ratio
    cp = ideal_gas.specific_heat_capacity(k)
    H_out = cp * T_out
    f = (H_out - H_in) / (LHV * eta - H_in)  # efficiency of the combustion chamber as in how much fuel is burnt, easier than implementing a full combustion model
    t_out = ideal_gas.static_temperature_from_mach(T_out, M_out, k)
    p_out = ideal_gas.static_pressure_from_mach(P_out, M_out, k)
    d_out = p_out / (R * t_out)
    a_out = ideal_gas.sound_speed(t_out, k)
    v_out = a_out * M_out
    return CombustorResult(T_out, P_out, t_out, p_out, d_out, M_out, a_out, v_out, H_out, f)