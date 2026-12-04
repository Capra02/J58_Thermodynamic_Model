import math

from Helpers import ideal_gas
from Helpers.ideal_gas import R
from Helpers.project_dataclasses import ThermoState

# Reference (standard-day) conditions used to correct speeds and mass flows
# for the compressor/turbine maps
T_REF = 288.15  # K, standard-day reference temperature
P_REF = 101325.0  # Pa, standard-day reference pressure

def corrected_flow(m_dot, t_total, p_total, p_ref=P_REF, t_ref=T_REF):
    """Mass flow referred to the map reference conditions (corrected flow)"""
    return m_dot * math.sqrt(t_total / t_ref) / (p_total / p_ref)


def compressor(T_in, P_in, k, OPR, eta_comp, M_out):
    """Compressor station, behavior for generic compressor stages, number of stages is not necessary"""
    cp = ideal_gas.specific_heat_capacity(k)
    P_out = OPR * P_in
    exponent = (k - 1) / k
    T_out_is = OPR**exponent * T_in
    eta_is = (OPR**exponent - 1) / (OPR**(exponent / eta_comp) - 1)
    T_out = (T_out_is - T_in) / eta_is + T_in
    H_out = cp * T_out
    dH = H_out - cp * T_in
    t_out = ideal_gas.static_temperature_from_mach(T_out, M_out, k)
    p_out = ideal_gas.static_pressure_from_mach(P_out, M_out, k)
    h_out = cp * t_out
    d_out = p_out / (R * t_out)
    a_out = ideal_gas.sound_speed(t_out, k)
    v_out = a_out * M_out
    return ThermoState(T_out, P_out, H_out, t_out, p_out, h_out, d_out, M_out, a_out, v_out, dH, eta_is)


def turbine(T_in, P_in, k, dH_in, eta_mech, eta_is, M_out):
    """Turbine station"""
    cp = ideal_gas.specific_heat_capacity(k)
    dH = dH_in / eta_mech
    T_out = T_in - dH / cp
    H_out = cp * T_out
    T_out_is = (T_out - T_in) / eta_is + T_in
    TR_is = T_out_is / T_in
    PR = TR_is ** (k / (k - 1))
    P_out = PR * P_in
    p_out = ideal_gas.static_pressure_from_mach(P_out, M_out, k)
    t_out = ideal_gas.static_temperature_from_mach(T_out, M_out, k)
    h_out = cp * t_out
    a_out = ideal_gas.sound_speed(t_out, k)
    v_out = a_out * M_out
    d_out = p_out / (R * t_out)
    return ThermoState(T_out, P_out, H_out, t_out, p_out, h_out, d_out, M_out, a_out, v_out, dH, eta_is)
