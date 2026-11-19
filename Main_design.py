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
# The design condition is takeoff condition
p0 = 101325 # Ambient pressure
t0 = 300
M0 = 0.32
# Intake parameters
p_ratio_intake = 0.97 # subsonic design point
M2 = 0.3  # Desired Mach at compressor inlet
# Compressor parameters
OPR_low = 3
eta_comp_low = 0.87 # politropic efficiency
M25 = 0.3
OPR_high = 3
eta_comp_high = 0.87 # politropic efficiency
M3 = 0.1
# Combustor parameters
T4_max = 1366.5 #K
p_ratio_combustor = 0.95 # pressure losses
LHV = 43.1e6 # J/kg
eta_comb = 0.98
T4 = T4_max
M4 = 0.2 
# Turbine parameters
eta_turb = 0.89 # isoentropic efficiency
eta_mech = 0.99
M5 = 0.1 # turbine discharche Mach
# Mixer
# turned off in design condition
# Post combustor
T7_max = 2000  
eta_post_comb = 0.998
p_ratio_post_combustor = 0.95
# Nozzle parameters
p_ratio_nozzle = 0.98

## Free stream ###############################
T0, P0, _, _, _, a0, v0 = stators.free_stream(t0, p0, M0, k_air)

## Intake ############
T2, P2, _, _, _, _, v2 = stators.intake(T0, P0, k_air, p_ratio_intake, M2)

## Compressor ##############
# Low Pressure Compressor
T25, P25, _, _, _, _, _, dH25 = rotors.compressor(T2, P2, k_air, OPR_low, eta_comp_low, M25)

## No bypass at design point

# High Pressure Compressor
T3, P3, _, _, _, _, _, dH3 = rotors.compressor(T25, P25, k_air, OPR_high, eta_comp_high, M3)
H3 = ideal_gas.specific_heat_capacity(k_air) * T3

dH_compressor = dH25 + dH3

# Combustor
T4, P4, _, _, _, _, _, H4, f = stators.combustor(T4, P3, k_gas, H3, p_ratio_combustor, LHV, eta_comb, M4)


## Turbine ##############
T5, P5, H5, t5, p5, d5, a5, v5 = rotors.turbine(T4,P4,k_gas,dH_compressor,eta_mech,eta_turb,M5)

## Mixer not needed since there is no bypass
T6 = T5
P6 = P5
H6 = H5
M6 = M5

## Post-combustor
T7, P7, _, _, _, _, _, H7, f = stators.combustor(T6, P6, k_gas, H6, p_ratio_post_combustor, LHV, eta_post_comb, M6)


## Nozzle ###############
T9, P9, t9, p9, d9, a9, v9 = stators.nozzle(T7, P7, k_gas, p_ratio_nozzle,p0)


## Performance ##################
Thrust_request = 70000 # N
# we calculate mass flows from scecific thrust
ST = (1+f)* v9 - v0 + (p9-p0)/(d9*v9)
m_air = Thrust_request/ST
mf_fuel = f * m_air

print(f'The mass flow ratio required is {m_air} kg/s')
