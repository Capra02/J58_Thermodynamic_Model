import math
from project_dataclasses import FlowState

import ideal_gas
from ideal_gas import R


def intake(T_in, P_in, k, p_ratio):
    """Intake station, returns fluid properties after the intake""" 
    T_out = T_in  # Adiabatic Intake
    P_out = P_in * p_ratio
    # TODO define mach number function for M_out
    M_out = 0.4 # placeholder
    t_out = ideal_gas.static_temperature_from_mach(T_out, M_out, k)
    p_out = ideal_gas.static_pressure_from_mach(P_out, M_out, k)
    d_out = p_out / (R * t_out)
    a_out = ideal_gas.sound_speed(t_out, k)
    v_out = a_out * M_out
    return FlowState(T_out, P_out, t_out, p_out, d_out, M_out, a_out, v_out)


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

# TODO check the mixer
def mixer(T_in_hot, P_in_hot, k_in_hot,
          T_in_cold, P_in_cold, k_in_cold,
          p_ratio_hot, p_ratio_cold, bypass_ratio):
    """Mixer station, combines hot and cold streams

    Hot stream: stations 1 -> 2
    Cold stream: stations 3 -> 4
    Mixed output: station 6

    bypass_ratio = m_hot / m (< 1); the total mass flow m = m_hot + m_cold
    is normalized to 1, so the output does not depend on the absolute
    value of the mass flow.

    Returns: T_out, P_out, t_out, p_out, d_out, M_out, a_out, v_out, k_out, mf_out
    Total and static properties at mixer exit
    """
    # Total properties - hot side entering mixer (station 2)
    T_hot = T_in_hot
    P_hot = P_in_hot * p_ratio_hot
    k_hot = k_in_hot

    # Total properties - cold side entering mixer (station 4)
    T_cold = T_in_cold
    P_cold = P_in_cold * p_ratio_cold
    k_cold = k_in_cold

    # Mass flows: m = 1, bypass ratio splits it between hot and cold streams
    mf_out = 1.0
    mf_hot = bypass_ratio * mf_out
    mf_cold = (1.0 - bypass_ratio) * mf_out

    # Total properties at mixer exit (station 6) - mass-weighted average
    T_out = (mf_hot * T_hot + mf_cold * T_cold) / mf_out
    k_out = (mf_hot * k_hot + mf_cold * k_cold) / mf_out

    # Initial guess for static pressure at mixer exit
    # Start with minimum of the two incoming static pressures (at M=0.5)
    p_out_guess = min(
        ideal_gas.static_pressure_from_mach(P_hot, 0.5, k_hot),
        ideal_gas.static_pressure_from_mach(P_cold, 0.5, k_cold)
    )

    # Iterate to find consistent static pressure
    toll = 1.0
    max_iter = 100
    iteration = 0

    while toll > 1e-4 and iteration < max_iter:
        # Calculate Mach numbers for both streams at pressure p_out_guess
        M_hot = ideal_gas.mach_from_pressure(P_hot, p_out_guess, k_hot)
        M_cold = ideal_gas.mach_from_pressure(P_cold, p_out_guess, k_cold)

        # Static temperatures
        t_hot = ideal_gas.static_temperature_from_mach(T_hot, M_hot, k_hot)
        t_cold = ideal_gas.static_temperature_from_mach(T_cold, M_cold, k_cold)

        # Velocities
        a_hot = ideal_gas.sound_speed(t_hot, k_hot)
        a_cold = ideal_gas.sound_speed(t_cold, k_cold)
        v_hot = M_hot * a_hot
        v_cold = M_cold * a_cold

        # Densities
        d_hot = p_out_guess / (R * t_hot)
        d_cold = p_out_guess / (R * t_cold)

        # Flow areas
        A_hot = mf_hot / (d_hot * v_hot) if d_hot * v_hot > 0 else 0
        A_cold = mf_cold / (d_cold * v_cold) if d_cold * v_cold > 0 else 0
        A_out = A_hot + A_cold

        # Total momentum entering mixer
        I_total = mf_hot * v_hot + mf_cold * v_cold + p_out_guess * (A_hot + A_cold)

        # For exit stream, find M_out such that mass flow is mf_out and momentum is conserved
        # Use T_out (total temp) and need to find M_out where:
        # mf_out = d_out * v_out * A_out, with v_out = M_out * a_out, a_out = sqrt(k_out * R * t_out)
        # and t_out = T_out / (1 + (k_out-1)/2 * M_out^2)
        # and d_out = p_out / (R * t_out)
        # Also momentum: mf_out * v_out + p_out * A_out = I_total

        # Iterate to find M_out
        M_out = 0.5  # Initial guess
        for _ in range(50):
            t_out = ideal_gas.static_temperature_from_mach(T_out, M_out, k_out)
            a_out = ideal_gas.sound_speed(t_out, k_out)
            v_out = M_out * a_out
            d_out = p_out_guess / (R * t_out)

            # Check mass flow
            mf_out_calc = d_out * v_out * A_out
            mass_error = mf_out - mf_out_calc

            if abs(mass_error) < 1e-6:
                break

            # Adjust M_out based on mass error
            if mf_out > mf_out_calc:
                M_out *= 1.01
            else:
                M_out *= 0.99

            # Keep M_out in reasonable range
            M_out = max(0.01, min(M_out, 5.0))

        # Calculate momentum at exit
        I_exit = mf_out * v_out + p_out_guess * A_out

        # Check momentum balance
        momentum_error = I_total - I_exit

        if abs(momentum_error) < 1e-6:
            break

        # Adjust pressure guess
        # Higher momentum error means we need higher velocity, which means lower pressure
        p_new = p_out_guess * (1 - 0.01 * momentum_error / I_total)
        toll = abs(p_new / p_out_guess - 1) if p_out_guess > 0 else 1.0
        p_out_guess = p_new
        iteration += 1

    # Final calculation with converged values
    M_hot = ideal_gas.mach_from_pressure(P_hot, p_out_guess, k_hot)
    M_cold = ideal_gas.mach_from_pressure(P_cold, p_out_guess, k_cold)

    t_hot = ideal_gas.static_temperature_from_mach(T_hot, M_hot, k_hot)
    t_cold = ideal_gas.static_temperature_from_mach(T_cold, M_cold, k_cold)

    a_hot = ideal_gas.sound_speed(t_hot, k_hot)
    a_cold = ideal_gas.sound_speed(t_cold, k_cold)
    v_hot = M_hot * a_hot
    v_cold = M_cold * a_cold

    d_hot = p_out_guess / (R * t_hot)
    d_cold = p_out_guess / (R * t_cold)

    A_hot = mf_hot / (d_hot * v_hot) if d_hot * v_hot > 0 else 0
    A_cold = mf_cold / (d_cold * v_cold) if d_cold * v_cold > 0 else 0
    A_out = A_hot + A_cold

    # Final M_out from mass continuity
    M_out = 0.5
    for _ in range(100):
        t_out = ideal_gas.static_temperature_from_mach(T_out, M_out, k_out)
        a_out = ideal_gas.sound_speed(t_out, k_out)
        v_out = M_out * a_out
        d_out = p_out_guess / (R * t_out)
        mf_out_calc = d_out * v_out * A_out

        if abs(mf_out - mf_out_calc) < 1e-8:
            break

        # Proportional adjustment
        error_ratio = (mf_out - mf_out_calc) / mf_out if mf_out > 0 else 0
        M_out *= (1 + 0.1 * error_ratio)
        M_out = max(0.001, min(M_out, 10.0))

    # Calculate final static properties
    t_out = ideal_gas.static_temperature_from_mach(T_out, M_out, k_out)
    p_out = p_out_guess
    d_out = p_out / (R * t_out)
    a_out = ideal_gas.sound_speed(t_out, k_out)
    v_out = M_out * a_out

    cp = ideal_gas.specific_heat_capacity(k_out)
    H_out = cp * T_out
    h_out = cp * t_out

    # Total pressure at exit - use minimum of incoming total pressures
    P_out = min(P_hot, P_cold)

    return FlowState(T_out, P_out, H_out, t_out, p_out, h_out, d_out, M_out, a_out, v_out), k_out
