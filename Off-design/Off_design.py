import ideal_gas
from Design import rotors_design, stators_design

# Gas Data
k_air = 1.4 # for dry air
k_gas = 1.33

# Flight conditions
# The design condition is takeoff condition
p0 = 101325 # Ambient pressure
t0 = 300
M0 = 0.32

## Free stream 
free_stream_result = stators_design.free_stream(t0, p0, M0, k_air)
T0 = free_stream_result.T
P0 = free_stream_result.P
a0 = free_stream_result.a
v0 = free_stream_result.v

# Intake parameters
if M0<1:
    p_ratio_intake = 0.97 # subsonic design point
else:
    p_ratio_intake = 1 - 0.075*(M0-1)**1.35

# Compressor Parameters
T2_min = 233
M2_max = 0.5
T2_max = 700

# Combustor parameters
T4_max = 1366.5 #K
p_ratio_combustor = 0.95 # pressure losses
LHV = 43.1e6 # J/kg
eta_comb = 0.98

# Bypass
def bypass_ratio_function(M0):
    """Function that calculates the bypass ratio as a function of flight Mach"""
    bypass_ratio = 0.333*(M0-2)
    return bypass_ratio

if M0>2:
    bypass_ratio = bypass_ratio_function(M0)

# Mixer parameters

# Post combustor
T7_max = 2033
T7_min = 1700
eta_post_comb = 0.998
p_ratio_post_combustor = 0.95

# Nozzle parameters
p_ratio_nozzle = 0.98

## Intake ############
intake_result = stators_design.intake(T0, P0, k_air, p_ratio_intake, M2)
T2 = intake_result.T
P2 = intake_result.P
v2 = intake_result.v

## Compressor ##############
# Low Pressure Compressor
comp_low_result = rotors_design.compressor(T2, P2, k_air, OPR_low, eta_comp_low, M25)
T25 = comp_low_result.T
P25 = comp_low_result.P
dH25 = comp_low_result.dH

## Implement bypass

# High Pressure Compressor
comp_high_result = rotors_design.compressor(T25, P25, k_air, OPR_high, eta_comp_high, M3)
T3 = comp_high_result.T
P3 = comp_high_result.P
dH3 = comp_high_result.dH

H3 = ideal_gas.specific_heat_capacity(k_air) * T3

dH_compressor = dH25 + dH3

# Combustor
combustor_result = stators_design.combustor(T4, P3, k_gas, H3, p_ratio_combustor, LHV, eta_comb, M4)
T4 = combustor_result.T
P4 = combustor_result.P
H4 = combustor_result.H
f = combustor_result.f


## Turbine ##############
turbine_result = rotors_design.turbine(T4, P4, k_gas, dH_compressor, eta_mech, eta_turb, M5)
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

## Post-combustor
post_comb_result = stators_design.combustor(T6, P6, k_gas, H6, p_ratio_post_combustor, LHV, eta_post_comb, M6)
T7 = post_comb_result.T
P7 = post_comb_result.P
H7 = post_comb_result.H
f = post_comb_result.f


## Nozzle ###############
nozzle_result = stators_design.nozzle(T7, P7, k_gas, p_ratio_nozzle, p0)
T9 = nozzle_result.T
P9 = nozzle_result.P
t9 = nozzle_result.t
p9 = nozzle_result.p
d9 = nozzle_result.d
a9 = nozzle_result.a
v9 = nozzle_result.v


## Performance ##################
Thrust_request = 70000 # N
# we calculate mass flows from specific thrust
ST = (1+f)* v9 - v0 + (p9-p0)/(d9*v9)
m_air = Thrust_request/ST
mf_fuel = f * m_air

print(f'The mass flow ratio required is {m_air} kg/s')
