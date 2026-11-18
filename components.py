import numpy as np
import ideal_gas
from ideal_gas import R

def free_stream(t,p,M,k):
    """Returns the free stream properties from static temperature, static pressure and mach number"""
    T = ideal_gas.total_temperature_from_mach(t, M, k)
    P = ideal_gas.total_pressure_from_mach(p, M, k)
    a = ideal_gas.sound_speed(t, k)
    v = a * M
    d = p / (R * t)
    return T, P, t, p, d, M, a, v

def intake(T1,P1,M2,k,p_ratio):
    """Intake station, returns fluid properties after the intake"""
    P2 = P1 * p_ratio
    T2 = T1 # Adiabatic Intake
    p2 = ideal_gas.static_pressure_from_mach(P2,M2,k)
    t2 = ideal_gas.static_temperature_from_mach(T2,M2,k)
    a2 = ideal_gas.sound_speed(t2,k)
    v2 = a2*M2
    return T2, P2, t2, p2, a2, v2

def compressor(T2,P2,k,OPR,eta_comp,M3):
    """Compressor, behavior for generic compressor stages, number of stages is not necessary"""
    P3 = OPR*P2
    exponent = ((k-1)/k)
    TR = OPR**exponent
    T3_is = TR * T2
    eta_isoentropic = ((OPR)**exponent-1)/(OPR**(exponent/eta_comp)-1)
    T3 = (T3_is - T2)/eta_isoentropic + T2
    cp = ideal_gas.specific_heat_capacity(k) 
    H2 = cp * T2
    H3 = cp * T3
    dH = H3 - H2
    p3 = ideal_gas.static_pressure_from_mach(P3,M3,k)
    t3 = ideal_gas.static_temperature_from_mach(T3,M3,k)
    a3 = ideal_gas.sound_speed(t3,k)
    v3 = a3 * M3
    d3 = p3/(R*t3)
    return T3,P3,H3,t3,p3,d3,a3,v3,dH


def combustor(T4,P3,k,H3,p_ratio,LHV,eta,M4):
    """Combustor station, for simplicity the non total combustion is evaluated with an efficiency eta"""
    P4 = P3*p_ratio
    cp = ideal_gas.specific_heat_capacity(k)
    H4 = cp * T4
    f = (H4-H3)/(LHV*eta - H3)  # efficiency of the combustion chaber as in how much fuel is burnt, easier than implementing a full combustion model
    p4 = ideal_gas.static_pressure_from_mach(P4,M4,k)
    t4 = ideal_gas.static_temperature_from_mach(T4,M4,k)
    a4 = ideal_gas.sound_speed(t4,k)
    v4 = M4 * a4
    d4 = p4/(R*t4)
    return T4,P4,H4,t4,p4,a4,v4,d4,f

def turbine(T_in,P_in,k,dH,eta_mech,eta_turb,M_out):
    """Turbine station"""
    dH_turb= dH/eta_mech
    cp = ideal_gas.specific_heat_capacity(k)
    T_out = T_in - dH_turb/cp
    TR = T_out/T_in
    