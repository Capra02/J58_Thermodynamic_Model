import numpy as np
import ideal_gas
import stators
import rotors

# Gas Data
from ideal_gas import R # global gas constant
k_air = 1.4 # for dry air
k_gas = 1.33

# insert data in a table for easy readability, make a table for readability

# Flight conditions
# capital letters are total conditions
p0 = 22628 # Air pressure at 11km altitude
t0 = 216.7 
M0 = 0.8

# Intake parameters
p_ratio_intake = 0.98 # too high for sr71
M2 = 0.5

# Compressor parameters
OPR_low = 3
eta_comp_low = 0.85 # politropic efficiency
M25 = 0.3

OPR_high = 3
eta_comp_high = 0.85 # politropic efficiency
M3 = 0.1

# Combustor parameters
Tmax = 1400 #K
p_ratio_combustor = 0.95 # pressure losses
LHV = 43.1e6 # J/kg
eta_comb = 0.999
T4 = Tmax
M4 = 0.4

# Turbine parameters
eta_turb = 0.89 # isoentropic efficiency
eta_mech = 0.99
M5 = 0.1

## Free stream ###############################
T0, P0, _, _, _, _, a0, v0 = stators.free_stream(t0, p0, M0, k_air)

## Intake ############
T2, P2, t2, p2, _, v2 = stators.intake(T0,P0,M2,k_air,p_ratio_intake)

## Compressor ##############
# Low Pressure Compressor
T25, P25,_, t25, p25, _, _, v25 ,dH25 = rotors.compressor(T2,P2,k_air,OPR_low,eta_comp_low,M25)

## Bypass # to be implemented

# High Pressure Compressor
T3,P3,H3,t3,p3,d3,_,v3,dH3 = rotors.compressor(T25,P25,k_air,OPR_high,eta_comp_high,M3)

dH_compressor = dH25 + dH3

# Combustor
T4,P4,H4,t4,p4,a4,v4,d4,f = stators.combustor(T4,P3,k_gas,H3,p_ratio_combustor,LHV,eta_comb,M4)


## Turbine ##############
T5, P5, t5, p5, d5, a5, v5 = rotors.turbine(T4,P4,k_gas,dH_compressor,eta_mech,eta_turb,M5)

## Mixer ################
# implement mixer function

## Nozzle ###############
p_ratio_nozzle = 0.98

P6 = P5 * p_ratio_nozzle
T6 = T5
# since geometry is unknown a convergent nozzle is supposed, so it either is sonic or the dicharge pressure is the ambient pressure
p_sonic = ideal_gas.static_pressure_from_mach(P6,1,k)
# we supposed a chocked nozzle
if p_sonic > p0:
    M6 = 1
    p6 = p_sonic
    t6 = ideal_gas.static_temperature_from_mach(T6,M6,k)
else:
    p6 = p0
    M6 = ideal_gas.mach_from_pressure(P6,p6,k)
    t6 = ideal_gas.static_temperature_from_mach(T6,M6,k)

a6 = ideal_gas.sound_speed(t6,k)
v6 = M6*a6
d6 = p6/(R*t6)

## Performance ##################
Thrust_request = 70000 # N
# we calculate mass flows from scecific thrust
ST = (1+f)* v6 - v0 + (p6-p0)/(d6*v6)
m_air = Thrust_request/ST
mf_fuel = f * m_air