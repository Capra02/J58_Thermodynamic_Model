import ideal_gas
from ideal_gas import R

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

def turbine(T_in,P_in,k,dH,eta_mech,eta_turb,M_out):
    """Turbine station"""
    dH_turb= dH/eta_mech
    cp = ideal_gas.specific_heat_capacity(k)
    T_out = T_in - dH_turb/cp
    TR = T_out/T_in