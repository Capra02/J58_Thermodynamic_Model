# %% Imports and inputs
from pathlib import Path

import numpy as np
import pandas as pd

import thrust_calculation
from Design import rotors_design, stators_design

# Gas  Data
k_air = 1.4 # for dry air
k_gas = 1.33 # for combustion products

# Flight conditions
# The design condition is takeoff condition
p0 = 101325 # Ambient pressure
t0 = 288.15
M0 = 0.32
fuel_mass = 34019 # kg
number_engines = 1
# Intake parameters
p_ratio_intake = 0.97 # subsonic design point
M2 = 0.3  # Desired Mach at compressor inlet
# Compressor parameters
OPR_max = 10
OPR_min = 7
eta_comp = 0.87 # polytropic efficiency
M3 = 0.25
# Combustor parameters
T4_max = 1366.5 #K
LHV = 43.5e6 # J/kg
p_ratio_combustor = 0.95 # pressure losses
eta_comb = 0.97 # non-perfect combustion
T4 = T4_max
M4 = 0.3
# Turbine parameters
eta_turb = 0.85 # isoentropic efficiency
eta_mech = 0.99 # mechanical efficiency
M5 = 0.4 # turbine discharge Mach
# Mixer turned off in design condition, no bypass
# Afterburner
eta_afterburner = 0.9
p_ratio_afterburner = 0.95
T7_max = 2033
T7_min = 1700
M7 = 0.25
# Nozzle parameters
nozzle_efficiency = 0.97 # isoentropic

# %% DataFrames for properties and performance
fluid_df = pd.DataFrame({
    'station': pd.Series(dtype='str'),
    'T [K]': pd.Series(dtype='float64'),
    'P [Pa]': pd.Series(dtype='float64'),
    'H [J/kg]': pd.Series(dtype='float64'),
    't [K]': pd.Series(dtype='float64'),
    'p [Pa]': pd.Series(dtype='float64'),
    'h [J/kg]': pd.Series(dtype='float64'),
    'd [kg/m^3]': pd.Series(dtype='float64'),
    'M': pd.Series(dtype='float64'),
    'a [m/s]': pd.Series(dtype='float64'),
    'v [m/s]': pd.Series(dtype='float64')
})
perf_df = pd.DataFrame(columns=['station', 'Enthalpic jump', 'Isoentropic efficiency', 'f'])

def add_fluid(station, result):
    global fluid_df
    new_row = pd.DataFrame([{
        'station': station,
        'T [K]': result.T,
        'P [Pa]': result.P,
        'H [J/kg]': result.H,
        't [K]': result.t,
        'p [Pa]': result.p,
        'h [J/kg]': result.h,
        'd [kg/m^3]': result.d,
        'M': result.M,
        'a [m/s]': result.a,
        'v [m/s]': result.v
    }])
    fluid_df = pd.concat([fluid_df, new_row], ignore_index=True)

def add_perf(station, result):
    row = {'station': station}
    if hasattr(result, 'dH'):
        row['Enthalpic jump'] = result.dH
    if hasattr(result,'eta_is'):
        row['Isoentropic efficiency'] = result.eta_is
    if hasattr(result, 'f'):
        row['f'] = result.f
    perf_df.loc[len(perf_df)] = row

# %% Cycle function
def run_cycle(OPR, T7):
    """Design-point cycle for a given OPR and afterburner exit temperature T7 [K]."""
    # Free stream ###############################
    result_0 = stators_design.free_stream(t0, p0, M0, k_air)
    # Intake ############
    result_2 = stators_design.intake(result_0.T, result_0.P, k_air, p_ratio_intake, M2)
    # Compressor ##############
    result_3 = rotors_design.compressor(result_2.T, result_2.P, k_air, OPR, eta_comp, M3)
    # Combustor
    result_4 = stators_design.combustor(T4, result_3.P, k_gas, result_3.H,
                                        p_ratio_combustor, LHV, eta_comb, M4)
    # Turbine ##############
    result_5 = rotors_design.turbine(result_4.T, result_4.P, k_gas, result_3.dH, eta_mech, eta_turb, M5)
    # Afterburner
    result_7 = stators_design.combustor(T7, result_5.P, k_gas, result_5.H, p_ratio_afterburner,
                                        LHV, eta_afterburner, M7)
    # Nozzle ###############
    result_9 = stators_design.nozzle(result_7.T, result_7.P, k_gas, nozzle_efficiency, p0)
    # Performance ##################
    f = result_4.f + result_7.f
    ST = (1 + f) * result_9.v - result_0.v + (result_9.p - p0) / (result_9.d * result_9.v) # Specific Thrust
    TSFC = (f / ST) * 1000 * 3600 # g/(N*h) Thrust Specific Fuel Consumption
    return {'0': result_0, '2': result_2, '3': result_3, '4': result_4, '5': result_5,
            '7': result_7, '9': result_9, 'f': f, 'ST': ST, 'TSFC': TSFC}

# %% Performance and cycle search
# Minimize TSFC over the OPR and T7 ranges with a grid search
OPR_grid = np.linspace(OPR_min, OPR_max, 31) # 0.1 step
T7_grid = np.linspace(T7_min, T7_max, 34) # ~10 K step
best_TSFC = float('inf')
for opr in OPR_grid:
    for t7 in T7_grid:
        tsfc = run_cycle(opr, t7)['TSFC']
        if tsfc < best_TSFC:
            best_TSFC = tsfc
            OPR, T7 = opr, t7
print(f'Minimum TSFC = {best_TSFC:.2f} g/(N*h) at OPR = {OPR:.2f}, T7 = {T7:.1f} K')

# Design point at the optimum
design = run_cycle(OPR, T7)
result_0 = design['0']
result_2 = design['2']
result_3 = design['3']
result_4 = design['4']
result_5 = design['5']
result_7 = design['7']
result_9 = design['9']
f = design['f']
ST = design['ST']
TSFC = design['TSFC']
add_fluid('0', result_0)
add_fluid('2', result_2)
add_fluid('3', result_3)
add_perf('Compressor', result_3)
add_fluid('4', result_4)
add_perf('Combustor', result_4)
add_fluid('5', result_5)
add_perf('Turbine', result_5)
add_fluid('7', result_7)
add_perf('Afterburner', result_7)
add_fluid('9', result_9)
if TSFC > 175:
    print('The TSFC is higher than 175 g/(N*h)')
print(f'The Specific Thrust is {ST:.2f} N*s/kg')

# %% Geometry definition
## Thrust Parameters
climb_angle = 0  # degrees
Thrust_request, angle_of_attack = (
    thrust_calculation.thrust_requirement(M0, climb_angle, result_0.v, result_0.d, fuel_mass, number_engines))
print(f'The required thrust is {Thrust_request:.2f} N')

# Areas
m_air = Thrust_request / ST
mf_fuel = f * m_air
A2 = m_air / (result_2.d * result_2.v)
A3 = m_air / (result_3.d * result_3.v)
A4 = m_air / (result_4.d * result_4.v)
A5 = m_air / (result_5.d * result_5.v)
A7 = m_air / (result_7.d * result_7.v)
A9 = m_air / (result_9.d * result_9.v)

areas = pd.DataFrame({
    'station': ['2', '3', '4', '5', '7', '9'],
    'Area [m^2]': [A2, A3, A4, A5, A7, A9]
})

# Export areas to CSV in the project root for the off-design analysis
areas_csv = Path(__file__).resolve().parent.parent / 'design_areas.csv'
areas.to_csv(areas_csv, index=False)
print(f'Areas exported to {areas_csv}')
