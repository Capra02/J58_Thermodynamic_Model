from Helpers.project_dataclasses import CombustionState

from Helpers import ideal_gas
from Helpers.ideal_gas import R


def combustor(T_out, P_in, k, H_in, p_ratio, LHV, eta, M_out):
    """Combustor station, for simplicity the non total combustion is evaluated with an efficiency eta"""
    P_out = P_in * p_ratio
    cp = ideal_gas.specific_heat_capacity(k)
    H_out = cp * T_out
    f = (H_out - H_in) / (LHV * eta - H_in)  # efficiency of the combustion chamber as in how much fuel is burnt, easier than implementing a full combustion model
    t_out = ideal_gas.static_temperature_from_mach(T_out, M_out, k)
    p_out = ideal_gas.static_pressure_from_mach(P_out, M_out, k)
    d_out = p_out / (R * t_out)
    a_out = ideal_gas.sound_speed(t_out, k)
    v_out = a_out * M_out
    return CombustionState(T_out, P_out, t_out, p_out, d_out, M_out, a_out, v_out, H_out, f)

