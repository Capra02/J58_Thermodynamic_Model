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
    a: float      # Speed of sound out
    v: float      # Velocity out
    H: float      # Enthalpy out
    f: float      # Fuel-to-air ratio


@dataclass
class MixerResult:
    """Result of mixer station calculations"""
    T: float      # Total temperature out
    P: float      # Total pressure out
    t: float      # Static temperature out
    p: float      # Static pressure out
    d: float      # Density out
    M: float      # Mach number out
    a: float      # Speed of sound out
    v: float      # Velocity out
    k: float      # Specific heat ratio out
    mf: float     # Mass flow out


def free_stream(t_in, p_in, M_in, k):
    """Free stream station, from static temperature, static pressure and mach number"""
    T_out = ideal_gas.total_temperature_from_mach(t_in, M_in, k)
    P_out = ideal_gas.total_pressure_from_mach(p_in, M_in, k)
    t_out = t_in
    p_out = p_in
    d_out = p_out / (R * t_out)
    a_out = ideal_gas.sound_speed(t_out, k)
    v_out = a_out * M_in
    return FreeStreamResult(T_out, P_out, t_out, p_out, d_out, a_out, v_out)


def intake(T_in, P_in, k, p_ratio, M_out):
    """Intake station, returns fluid properties after the intake"""
    T_out = T_in  # Adiabatic Intake
    P_out = P_in * p_ratio
    t_out = ideal_gas.static_temperature_from_mach(T_out, M_out, k)
    p_out = ideal_gas.static_pressure_from_mach(P_out, M_out, k)
    d_out = p_out / (R * t_out)
    a_out = ideal_gas.sound_speed(t_out, k)
    v_out = a_out * M_out
    return IntakeResult(T_out, P_out, t_out, p_out, d_out, a_out, v_out)


def nozzle(T_in, P_in, k, p_ratio, p_amb):
    """Convergent nozzle station"""
    P_out = P_in * p_ratio
    T_out = T_in
    # since geometry is unknown, a convergent nozzle is supposed, so the outlet is either sonic or the discharge pressure is the ambient pressure
    p_sonic = ideal_gas.static_pressure_from_mach(P_in, 1, k)
    # we supposed a choked nozzle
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
    return NozzleResult(T_out, P_out, t_out, p_out, d_out, a_out, v_out)


def combustor(T_in, P_in, k, H_in, p_ratio, LHV, eta, M_out):
    """Combustor station, for simplicity the non total combustion is evaluated with an efficiency eta"""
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
    return CombustorResult(T_out, P_out, t_out, p_out, d_out, a_out, v_out, H_out, f)


def mixer(T_in_hot, P_in_hot, k_in_hot, mf_in_hot,
          T_in_cold, P_in_cold, k_in_cold, mf_in_cold,
          p_ratio_hot, p_ratio_cold):
    """Mixer station, combines hot and cold streams

    Hot stream: stations 1 -> 2
    Cold stream: stations 3 -> 4
    Mixed output: station 6

    Based on MATLAB code: [T6, P6, t6, p6, d6, M6, a6, v6, k6, mf6] = 
        mixer(T1, P1, k1, mf1, T3, P3, k3, mf3, p_ratio_hot, p_ratio_cold)

    Returns: T_out, P_out, t_out, p_out, d_out, M_out, a_out, v_out, k_out, mf_out
    Total and static properties at mixer exit
    """
    # Total properties - hot side entering mixer (station 2)
    T_hot = T_in_hot
    P_hot = P_in_hot * p_ratio_hot
    mf_hot = mf_in_hot
    k_hot = k_in_hot

    # Total properties - cold side entering mixer (station 4)
    T_cold = T_in_cold
    P_cold = P_in_cold * p_ratio_cold
    mf_cold = mf_in_cold
    k_cold = k_in_cold

    # Total properties at mixer exit (station 6) - mass-weighted average
    mf_out = mf_hot + mf_cold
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

    # Total pressure at exit - use minimum of incoming total pressures
    P_out = min(P_hot, P_cold)

    return MixerResult(T_out, P_out, t_out, p_out, d_out, M_out, a_out, v_out, k_out, mf_out)
