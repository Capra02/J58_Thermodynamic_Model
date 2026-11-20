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
M5 = 0.1 # turbine discharge Mach
# Mixer
# turned off in design condition
# Afterburner
T7_max = 2000  
eta_afterburner = 0.998
p_ratio_afterburner = 0.95
# Nozzle parameters
p_ratio_nozzle = 0.98

## Free stream ###############################
free_stream_result = stators.free_stream(t0, p0, M0, k_air)
T0 = free_stream_result.T
P0 = free_stream_result.P
a0 = free_stream_result.a
v0 = free_stream_result.v

## Intake ############
intake_result = stators.intake(T0, P0, k_air, p_ratio_intake, M2)
T2 = intake_result.T
P2 = intake_result.P
v2 = intake_result.v
d2 = intake_result.d

## Compressor ##############
# Low Pressure Compressor
comp_low_result = rotors.compressor(T2, P2, k_air, OPR_low, eta_comp_low, M25)
T25 = comp_low_result.T
P25 = comp_low_result.P
dH25 = comp_low_result.dH

## No bypass at design point

# High Pressure Compressor
comp_high_result = rotors.compressor(T25, P25, k_air, OPR_high, eta_comp_high, M3)
T3 = comp_high_result.T
P3 = comp_high_result.P
dH3 = comp_high_result.dH

H3 = ideal_gas.specific_heat_capacity(k_air) * T3

dH_compressor = dH25 + dH3

# Combustor
combustor_result = stators.combustor(T4, P3, k_gas, H3, p_ratio_combustor, LHV, eta_comb, M4)
T4 = combustor_result.T
P4 = combustor_result.P
H4 = combustor_result.H
f_comb = combustor_result.f


## Turbine ##############
turbine_result = rotors.turbine(T4, P4, k_gas, dH_compressor, eta_mech, eta_turb, M5)
T5 = turbine_result.T
P5 = turbine_result.P
H5 = turbine_result.H
t5 = turbine_result.t
p5 = turbine_result.p
d5 = turbine_result.d
a5 = turbine_result.a
v5 = turbine_result.v

## Mixer not needed since there is no bypass
T6 = T5
P6 = P5
H6 = H5
M6 = M5

## Afterburner
Afterburner_result = stators.combustor(T6, P6, k_gas, H6, p_ratio_afterburner, LHV, eta_afterburner, M6)
T7 = Afterburner_result.T
P7 = Afterburner_result.P
H7 = Afterburner_result.H
f_post_comb = Afterburner_result.f


## Nozzle ###############
nozzle_result = stators.nozzle(T7, P7, k_gas, p_ratio_nozzle, p0)
T9 = nozzle_result.T
P9 = nozzle_result.P
t9 = nozzle_result.t
p9 = nozzle_result.p
d9 = nozzle_result.d
a9 = nozzle_result.a
v9 = nozzle_result.v


## Performance ##################
Thrust_request = 70000 # N  ## Placeholder number
# we calculate mass flows from specific thrust
f = f_comb + f_post_comb
ST = (1+f)* v9 - v0 + (p9-p0)/(d9*v9)
m_air = Thrust_request/ST
mf_fuel = f * m_air

## Areas
A2 = m_air / (d2 * v2)
