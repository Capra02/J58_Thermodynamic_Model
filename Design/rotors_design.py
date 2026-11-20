import ideal_gas
from ideal_gas import R
from dataclasses import dataclass


@dataclass
class CompressorResult:
    """Result of compressor station calculations"""
    T: float      # Total temperature out
    P: float      # Total pressure out
    H: float      # Enthalpy out
    t: float      # Static temperature out
    p: float      # Static pressure out
    d: float      # Density out
    M: float      # Mach number out
    a: float      # Speed of sound out
    v: float      # Velocity out
    dH: float     # Enthalpy change


@dataclass
class TurbineResult:
    """Result of turbine station calculations"""
    T: float      # Total temperature out
    P: float      # Total pressure out
    H: float      # Enthalpy out
    t: float      # Static temperature out
    p: float      # Static pressure out
    d: float      # Density out
    M: float      # Mach number out
    a: float      # Speed of sound out
    v: float      # Velocity out
    dH: float     # Enthalpy change


def compressor(T_in, P_in, k, OPR, eta_comp, M_out):
    """Compressor station, behavior for generic compressor stages, number of stages is not necessary"""
    P_out = OPR * P_in
    exponent = ((k - 1) / k)
    T_out_is = OPR**exponent * T_in
    eta_is = (OPR**exponent - 1) / (OPR**(exponent / eta_comp) - 1)
    T_out = (T_out_is - T_in) / eta_is + T_in
    cp = ideal_gas.specific_heat_capacity(k)
    H_out = cp * T_out
    dH = (T_out - T_in) * cp
    t_out = ideal_gas.static_temperature_from_mach(T_out, M_out, k)
    p_out = ideal_gas.static_pressure_from_mach(P_out, M_out, k)
    d_out = p_out / (R * t_out)
    a_out = ideal_gas.sound_speed(t_out, k)
    v_out = a_out * M_out
    return CompressorResult(T_out, P_out, H_out, t_out, p_out, d_out, M_out,a_out, v_out, dH)


def turbine(T_in, P_in, k, dH, eta_mech, eta_turb, M_out):
    """Turbine station"""
    dH_turb = dH / eta_mech
    cp = ideal_gas.specific_heat_capacity(k)
    T_out = T_in - dH_turb / cp
    H_out = cp * T_out
    T_out_is = (T_out - T_in) / eta_turb + T_in
    TR_is = T_out_is / T_in
    PR = TR_is ** (k / (k - 1))
    P_out = PR * P_in
    p_out = ideal_gas.static_pressure_from_mach(P_out, M_out, k)
    t_out = ideal_gas.static_temperature_from_mach(T_out, M_out, k)
    a_out = ideal_gas.sound_speed(t_out, k)
    v_out = a_out * M_out
    d_out = p_out / (R * t_out)
    return TurbineResult(T_out, P_out, H_out, t_out, p_out, d_out,M_out, a_out, v_out,dH_turb)
