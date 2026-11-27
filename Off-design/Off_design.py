import ideal_gas
from Design import rotors_design, stators_design
import thrust_calculation

# Gas Data
k_air = 1.4 # for dry air
k_gas = 1.33

# Flight conditions
# The design condition is takeoff condition
p0 = 101325 # Ambient pressure
t0 = 300
M0 = 0.32
climb_angle = 5
fuel_mass = 15377
number_engines = 2

## Free stream
free_stream_result = stators_design.free_stream(t0, p0, M0, k_air)
T0 = free_stream_result.T
P0 = free_stream_result.P
a0 = free_stream_result.a
v0 = free_stream_result.v

#
Thrust_request, angle_of_attack = (
    thrust_calculation.thrust_requirement(M0, climb_angle, result_0.v, result_0.d, fuel_mass, number_engines))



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
LHV = 43.5e6 # J/kg
eta_comb = 0.98
p_ratio_combustor = 0.95 # pressure losses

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


