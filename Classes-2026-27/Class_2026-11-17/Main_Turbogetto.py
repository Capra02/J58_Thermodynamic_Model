import numpy as np
import ideal_gas



## Free stream ###############################

# Gas Data
R = 287.05 # global gas constant
k = 1.4 # for dry air
cp_air = ideal_gas.heat_coefficient(k)

# insert data in a table for easy readability, make a table for readability

# Flight conditions
# capital letters are total conditions

p0 = 22628 # Air pressure at 11km altitude
t0 = 216.7 
M0 = 0.8

P0 = ideal_gas.total_pressure_from_mach(p0,M0,k)
T0 = ideal_gas.total_temperature_from_mach(t0,M0,k)
a0 = ideal_gas.sound_speed(t0,k)
v0 = a0 * M0

## Intake ############
# Adiabatic intake 
p_ratio_intake = 0.995 # too high for sr71

P2 = P0 * p_ratio_intake
T2 = T0

## Compressor ##############
OPR = 25 
eta_comp = 0.85 # politropic efficiency

P3 = P2 * OPR
TR = OPR ** ((k-1)/(k* eta_comp))
T3 = T2 * TR

DH_compressor = cp_air*(T3-T2)

## Combustor ##############
Tmax = 1400 #K
p_ratio_combustor = 0.95 # pressure losses
LHV = 43100000 # J/K
eta_comb = 0.999 # efficiency of the combustion chaber as in how much fuel is burnt, easier than implementing a full combustion model
k = 1.33
cp_gas = ideal_gas.heat_coefficient(k)

T4 = Tmax
P4 = P3 * p_ratio_combustor
f = (cp_gas * T4 - cp_air * T3) / (LHV * eta_comb * T3)
print("Il rapporto di dosatura è:",f)

## Turbine ##############
eta_turb = 0.89
eta_mech = 0.99

DH_turbine = DH_compressor/eta_mech
T5 = T4 - DH_turbine/(cp_gas*(1+f))
TR_turbine = T4/T5
PR_turbine = TR_turbine ** (k / eta_turb / (k-1))
P5 = P4 / PR_turbine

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
    t6 = ideal_gas.static_temperature_from_mach(T6,1,k)
else:
    p6 = p0
    M6 = ideal_gas.mach_from_pressure(P6,p6,k)

t6 = ideal_gas.static_temperature_from_mach(T6,1,k)
a6 = ideal_gas.sound_speed(t6,k)
v6 = M6*a6
rho6 = p6/(R*t6)
## Performance ##################

Thrust_request = 70000 # N
# we calculate mass flows from scecific thrust
ST = (1+f)* v6 - v0 + (p6-p0)/(rho6*v6)
m_air = Thrust_request/ST
mf_fuel = f * m_air