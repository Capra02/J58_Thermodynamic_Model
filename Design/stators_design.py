#import sys, os
#sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import ideal_gas
from ideal_gas import R
from Design.results_dataclass_design import FlowState, CombustionState
import math

def free_stream(t, p, M, k):
    """Free stream station, from static temperature, static pressure and mach number"""
    cp = ideal_gas.specific_heat_capacity(k)
    T = ideal_gas.total_temperature_from_mach(t, M, k)
    P = ideal_gas.total_pressure_from_mach(p, M, k)
    H = cp * T
    h = cp * t
    d = p / (R * t)
    a = ideal_gas.sound_speed(t, k)
    v = a * M
    return FlowState(T, P, H, t, p, h, d, M, a, v)


def intake(T_in, P_in, k, p_ratio, M_out):
    """Intake station, adiabatic"""
    cp = ideal_gas.specific_heat_capacity(k)
    T_out = T_in
    P_out = P_in * p_ratio
    H_out = cp * T_out
    t_out = ideal_gas.static_temperature_from_mach(T_out, M_out, k)
    p_out = ideal_gas.static_pressure_from_mach(P_out, M_out, k)
    h_out = cp * t_out
    d_out = p_out / (R * t_out)
    a_out = ideal_gas.sound_speed(t_out, k)
    v_out = a_out * M_out
    return FlowState(T_out, P_out, H_out, t_out, p_out, h_out, d_out, M_out, a_out, v_out)


def nozzle(T_in, P_in, k, p_ratio, p_amb):
    """Convergent nozzle station"""
    cp = ideal_gas.specific_heat_capacity(k)
    P_out = P_in * p_ratio
    T_out = T_in
    H_out = cp * T_out
    # perfectly expanded nozzle
    p_out = p_amb
    M_out = math.sqrt( 2/(k-1) * ( (P_out/p_out)**((k-1)/k) -1) )
    t_out = ideal_gas.static_temperature_from_mach(T_out, M_out, k)
    h_out = cp * t_out
    a_out = ideal_gas.sound_speed(t_out, k)
    v_out = M_out * a_out
    d_out = p_out / (R * t_out)
    return FlowState(T_out, P_out, H_out, t_out, p_out, h_out, d_out, M_out, a_out, v_out)


def combustor(T_in, P_in, k, H_in, p_ratio, LHV, eta, M_out):
    """Combustor station, for simplicity the non-total combustion is evaluated with an efficiency eta"""
    cp = ideal_gas.specific_heat_capacity(k)
    T_out = T_in  # prescribed total temperature
    P_out = P_in * p_ratio
    H_out = cp * T_out
    f = (H_out - H_in) / (LHV * eta - H_in)  # efficiency of the combustion chamber as in how much fuel is burnt, easier than implementing a full combustion model
    t_out = ideal_gas.static_temperature_from_mach(T_out, M_out, k)
    p_out = ideal_gas.static_pressure_from_mach(P_out, M_out, k)
    h_out = cp * t_out
    d_out = p_out / (R * t_out)
    a_out = ideal_gas.sound_speed(t_out, k)
    v_out = a_out * M_out
    return CombustionState(T_out, P_out, H_out, t_out, p_out, h_out, d_out, M_out, a_out, v_out, f)
