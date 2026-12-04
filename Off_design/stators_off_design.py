import math

from Helpers import ideal_gas
from Helpers.ideal_gas import R
from Helpers.project_dataclasses import FlowState


def intake(T_in, P_in, k, p_ratio):
    """Intake station, returns fluid properties after the intake""" 
    T_out = T_in  # Adiabatic Intake
    P_out = P_in * p_ratio

    return FlowState(T_out, P_out)


def nozzle(T_in, P_in, k, efficiency, p_amb):
    """Nozzle station, adiabatic with nozzle efficiency."""
    if P_in > p_amb:
        cp = ideal_gas.specific_heat_capacity(k)
        # perfectly expanded nozzle
        p_out = p_amb
        v_out = math.sqrt(efficiency * 2 * cp * T_in * (1 - (p_out / P_in) ** ((k-1)/k))) # de Saint Venant Wantzel
        T_out = T_in
        t_out = T_out - v_out ** 2 / (2 * cp)
        a_out = ideal_gas.sound_speed(t_out, k)
        M_out = v_out / a_out
        P_out = ideal_gas.total_pressure_from_mach(p_out, M_out, k)
        H_out = cp * T_out
        h_out = cp * t_out
        d_out = p_out / (R * t_out)
    else:
        raise ValueError("The nozzle won't accelerate the fluid")
    return FlowState(T_out, P_out, H_out, t_out, p_out, h_out, d_out, M_out, a_out, v_out)

# TODO Mixer
