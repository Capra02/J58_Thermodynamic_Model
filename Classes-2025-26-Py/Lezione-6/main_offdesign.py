"""
Python conversion of Main_OffDesign.m
Gas turbine engine off-design performance calculation
"""

import numpy as np
import os
from import_compressor_map import import_compressor_map
from import_turbine_map import import_turbine_map


# Gas properties - Global constant
R = 287.05  # J/(kg·K) for air

# Get the directory where this script is located
script_dir = os.path.dirname(os.path.abspath(__file__))


def total_temperature_from_Mach(t, M, k):
    """Calculate total (stagnation) temperature from static temperature and Mach number."""
    return t * (1 + (k - 1) / 2 * M**2)


def total_pressure_from_Mach(p, M, k):
    """Calculate total (stagnation) pressure from static pressure and Mach number."""
    return p * (1 + (k - 1) / 2 * M**2)**(k / (k - 1))


def sound_speed(t, k):
    """Calculate speed of sound from static temperature."""
    return np.sqrt(k * R * t)


def heat_capacity_at_constant_pressure(k):
    """Calculate specific heat at constant pressure from specific heat ratio."""
    return k * R / (k - 1)


def static_pressure_from_Mach(P, M, k):
    """Calculate static pressure from total pressure and Mach number."""
    return P / (1 + (k - 1) / 2 * M**2)**(k / (k - 1))


def static_temperature_from_Mach(T, M, k):
    """Calculate static temperature from total temperature and Mach number."""
    return T / (1 + (k - 1) / 2 * M**2)


def Mach_from_pressure(p, P, k):
    """Calculate Mach number from static and total pressure."""
    ratio = (P / p)**((k - 1) / k)
    return np.sqrt(2 / (k - 1) * (ratio - 1))


# Input parameters

# Gas properties
k_air = 1.4
k_gas = 1.33

# Flight conditions
p0 = 22628  # Pa
t0 = 216.7  # K
M0 = 0.75

# Intake parameters
p_ratio_intake = 0.995

# Compressor parameters
filename = os.path.join(script_dir, 'CompressorMap.txt')
N_Design = 1
Beta_Design = 0.6
N_cycle_design = 19535
massflow_cycle_design = 139.4
p_ratio_cycle_design = 25
efficiency_cycle_design = 0.88

[N_c, mf_func, pr_func, ef_func, surge] = import_compressor_map(
    filename, N_Design, Beta_Design,
    massflow_cycle_design, p_ratio_cycle_design, efficiency_cycle_design
)

N = 18000

# Combustor parameters
p_ratio_comb = 0.975
LHV = 43.1e6  # J/kg
eta_comb = 0.999

# Turbine parameters
eta_mech = 0.995

filename = os.path.join(script_dir, 'TurbineMap.txt')
N_Design = 1
Beta_Design = 0.5
N_cycle_design_t = 8166
massflow_cycle_design = 13.98
p_ratio_cycle_design = 1 / 0.2465
efficiency_cycle_design = 0.89

[N_t, mf_func_t, pr_func_t, ef_func_t] = import_turbine_map(
    filename, N_Design, Beta_Design,
    massflow_cycle_design, p_ratio_cycle_design, efficiency_cycle_design
)

# Nozzle parameters
p_ratio_nozzle = 0.98
A9 = 0.2051


# Free stream calculations
T0 = total_temperature_from_Mach(t0, M0, k_air)
P0 = total_pressure_from_Mach(p0, M0, k_air)
a0 = sound_speed(t0, k_air)
v0 = a0 * M0
d0 = p0 / (R * t0)


# Intake calculations
P2 = P0 * p_ratio_intake
T2 = T0


# Compressor calculations
theta = T2 / 288.15
delta = P2 / 101325
Nc = N / np.sqrt(theta)
Nc_ad = Nc / N_cycle_design
Beta_C = 0.6

# Evaluate compressor map functions
mfc = mf_func(Nc_ad, Beta_C)
evalOPR = pr_func(Nc_ad, Beta_C)
eta_comp = ef_func(Nc_ad, Beta_C)
mf = mfc * delta / np.sqrt(theta)

# Compressor outlet conditions
P3 = evalOPR * P2
TR_compr = evalOPR ** ((k_air - 1) / k_air)
T3_ise = TR_compr * T2
T3 = (T3_ise - T2) / eta_comp + T2

# Compressor enthalpy rise
cp_air = heat_capacity_at_constant_pressure(k_air)
H2 = cp_air * T2
H3 = cp_air * T3
dH_compr = H3 - H2
Power_C = dH_compr * mf


# Combustor calculations
T4 = 1400

P4 = P3 * p_ratio_comb
cp_gas = heat_capacity_at_constant_pressure(k_gas)
H4 = cp_gas * T4
f = (H4 - H3) / (LHV * eta_comb - H4)
mf_fuel = mf * f


# Turbine calculations
theta = T4 / 288.15
delta = P4 / 101325
Nc = N / np.sqrt(theta)
Nc_ad = Nc / N_cycle_design_t
Beta_T = 0.6

# Evaluate turbine map functions
mfc_t = mf_func_t(Nc_ad, Beta_T)
PR = pr_func_t(Nc_ad, Beta_T)
eta_turb = ef_func_t(Nc_ad, Beta_T)
mf_t = mfc_t * delta / np.sqrt(theta)

# Turbine outlet conditions
P5 = P4 * (1 / PR)
TR_ise_turb = PR ** ((k_gas - 1) / k_gas)
T5_ise = T4 / TR_ise_turb
T5_t = (T5_ise - T4) * eta_turb + T4

Power_T = Power_C / eta_mech
dH_turb = Power_T / mf_t
T5 = T4 - dH_turb / cp_gas


# Nozzle calculations
T9 = T5
P9 = P5 * p_ratio_nozzle

# Nozzle static conditions
p9_sonic = static_pressure_from_Mach(P9, 1, k_gas)

if p9_sonic > p0:
    # Nozzle in sonic conditions
    M9 = 1
    p9 = p9_sonic
else:
    # Nozzle in subsonic conditions
    p9 = p0
    M9 = Mach_from_pressure(p9, P9, k_gas)

t9 = static_temperature_from_Mach(T9, M9, k_gas)
a9 = sound_speed(t9, k_gas)
v9 = a9 * M9


# Post-processing
Thrust_target = 70000  # N
Specific_Thrust = (1 + f) * v9 - v0 + (p9 - p0) / (v0 * d0)
mf = Thrust_target / Specific_Thrust
mf_fuel = mf * f


# Print results
print("=== Engine Off-Design Performance ===")
print(f"\nFlight Conditions:")
print(f"  Static pressure (p0): {p0:.2f} Pa")
print(f"  Static temperature (t0): {t0:.2f} K")
print(f"  Mach number (M0): {M0:.3f}")
print(f"  Total temperature (T0): {T0:.2f} K")
print(f"  Total pressure (P0): {P0:.2f} Pa")
print(f"  Velocity (v0): {v0:.2f} m/s")
print(f"  Density (d0): {d0:.6f} kg/m^3")

print(f"\nIntake:")
print(f"  Total pressure (P2): {P2:.2f} Pa")
print(f"  Total temperature (T2): {T2:.2f} K")

print(f"\nCompressor:")
print(f"  Corrected speed (Nc): {Nc:.2f} rpm")
print(f"  Corrected speed (Nc_ad): {Nc_ad:.4f}")
print(f"  Mass flow coefficient (mfc): {mfc:.4f}")
print(f"  Pressure ratio (OPR): {evalOPR:.4f}")
print(f"  Efficiency (eta_comp): {eta_comp:.4f}")
print(f"  Mass flow (mf): {mf:.4f} kg/s")
print(f"  Outlet pressure (P3): {P3:.2f} Pa")
print(f"  Isentropic outlet temp (T3_ise): {T3_ise:.2f} K")
print(f"  Actual outlet temp (T3): {T3:.2f} K")
print(f"  Power (Power_C): {Power_C:.2f} W")

print(f"\nCombustor:")
print(f"  Inlet temperature (T4): {T4:.2f} K")
print(f"  Outlet pressure (P4): {P4:.2f} Pa")
print(f"  Fuel-air ratio (f): {f:.6f}")
print(f"  Fuel mass flow (mf_fuel): {mf_fuel:.4f} kg/s")

print(f"\nTurbine:")
print(f"  Corrected speed (Nc): {Nc:.2f} rpm")
print(f"  Corrected speed (Nc_ad): {Nc_ad:.4f}")
print(f"  Mass flow coefficient (mfc_t): {mfc_t:.4f}")
print(f"  Pressure ratio (PR): {PR:.4f}")
print(f"  Efficiency (eta_turb): {eta_turb:.4f}")
print(f"  Mass flow (mf_t): {mf_t:.4f} kg/s")
print(f"  Outlet pressure (P5): {P5:.2f} Pa")
print(f"  Isentropic outlet temp (T5_ise): {T5_ise:.2f} K")
print(f"  Temp from efficiency (T5_t): {T5_t:.2f} K")
print(f"  Actual outlet temp (T5): {T5:.2f} K")
print(f"  Power (Power_T): {Power_T:.2f} W")

print(f"\nNozzle:")
print(f"  Total temperature (T9): {T9:.2f} K")
print(f"  Total pressure (P9): {P9:.2f} Pa")
print(f"  Sonic pressure (p9_sonic): {p9_sonic:.2f} Pa")
print(f"  Static pressure (p9): {p9:.2f} Pa")
print(f"  Mach number (M9): {M9:.4f}")
print(f"  Static temperature (t9): {t9:.2f} K")
print(f"  Speed of sound (a9): {a9:.2f} m/s")
print(f"  Exit velocity (v9): {v9:.2f} m/s")

print(f"\nPerformance:")
print(f"  Specific thrust: {Specific_Thrust:.2f} N·s/kg")
print(f"  Thrust target: {Thrust_target:.2f} N")
print(f"  Required mass flow (mf): {mf:.4f} kg/s")
print(f"  Required fuel flow (mf_fuel): {mf_fuel:.4f} kg/s")
