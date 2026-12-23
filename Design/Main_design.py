# %% Imports and inputs
from pathlib import Path

import pandas as pd

from Design import combustors_design, rotors_design, stators_design
from Helpers import corrected_regimes, ideal_gas, thrust_calculation
from Helpers.ideal_gas import R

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

# Mach numbers
M2 = 0.3  # Compressor inlet
M3 = 0.25 # Compressor exit
M4 = 0.3 # Turbine inlet
M5 = 0.4 # Turbine outlet
M7 = 0.25 # Afterburner inlet and outlet

# Efficiencies
p_ratio_intake = 0.97 # Intake efficiency
eta_comp = 0.9 # Compressor polytropic efficiency
p_ratio_combustor = 0.95 # pressure losses inside the combustor
eta_combustor = 0.97 # non-perfect combustion
eta_turb = 0.89 # Turbine isoentropic efficiency
eta_mech = 0.99 # Turbine mechanical efficiency
eta_afterburner = 0.95 # non-perfect combustion
p_ratio_afterburner = 0.95 # pressure losses inside the afterburner
nozzle_efficiency = 0.97 # isoentropic


# Combustors
LHV = 43.5e6 # J/kg
T4 = 1366.5  # T4_max = 1366.5 K

OPR = 9.3 # 7<OPR<10
T7 = 1800  # 1700<T7<2033 [K]
N = 7300 # Rotation speed, assumed from graphics

# Thrust calculation parameters
climb_angle = 15 # degrees
GE = True # Ground effect

# %% DataFrames for properties and performance
fluid_df = pd.DataFrame(columns=['station', 'T [K]', 'P [Pa]', 'H [J/kg]', 't [K]',
                                   'p [Pa]', 'h [J/kg]', 'd [kg/m^3]', 'M', 'a [m/s]', 'v [m/s]'])
perf_df = pd.DataFrame(columns=['station', 'Enthalpic jump', 'Isoentropic efficiency', 'f'])

def add_fluid(station, result):
    fluid_df.loc[len(fluid_df)] = {
        'station': station,
        'T [K]': float(result.T),
        'P [Pa]': float(result.P),
        'H [J/kg]': float(result.H),
        't [K]': float(result.t),
        'p [Pa]': float(result.p),
        'h [J/kg]': float(result.h),
        'd [kg/m^3]': float(result.d),
        'M': float(result.M),
        'a [m/s]': float(result.a),
        'v [m/s]': float(result.v)
    }

def add_perf(station, result):
    row = {'station': station}
    if hasattr(result, 'dH'):
        row['Enthalpic jump'] = float(result.dH)
    if hasattr(result, 'eta_is'):
        row['Isoentropic efficiency'] = float(result.eta_is)
    if hasattr(result, 'f'):
        row['f'] = float(result.f)
    perf_df.loc[len(perf_df)] = row

# %% Cycle
# Free stream ###############################
result_0 = ideal_gas.free_stream(t0, p0, M0, k_air)
# Intake ############
result_2 = stators_design.intake(result_0.T, result_0.P, k_air, p_ratio_intake, M2)
# Compressor ##############
result_3 = rotors_design.compressor(result_2.T, result_2.P, k_air, OPR, eta_comp, M3)
# Combustor
result_4 = combustors_design.combustor(T4, result_3.P, k_gas, result_3.H,
                                        p_ratio_combustor, LHV, eta_combustor, M4)
# Turbine ##############
result_5 = rotors_design.turbine(result_4.T, result_4.P, k_gas, result_3.dH, eta_mech, eta_turb, M5)
# Afterburner
result_7 = combustors_design.combustor(T7, result_5.P, k_gas, result_5.H, p_ratio_afterburner,
                                        LHV, eta_afterburner, M7)
# Nozzle ###############
result_9 = stators_design.nozzle(result_7.T, result_7.P, k_gas, nozzle_efficiency, p0)
# Performance ##################
f = result_4.f + result_7.f
ST = (1 + f) * result_9.v - result_0.v + R * result_9.T * (1 + f) / result_9.v * (1 - p0/result_9.p) # Specific Thrust
TSFC = (f / ST) * 1000 * 3600 # g/(N*h) Thrust Specific Fuel Consumption


# %% Performance
print(f'The TSFC is {TSFC:.2f} g /(N*h)')
if TSFC > 175:
    print('The TSFC is higher than 175 g/(N*h)')

# Design point at the optimum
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

print(f'The Specific Thrust is {ST:.2f} N*s/kg')

# %% Thrust Parameters
req = thrust_calculation.thrust_requirement(M0, GE, climb_angle,
                                            result_0.v, result_0.d, fuel_mass, number_engines)
Thrust_request = req.thrust_per_engine
print(f'The required thrust is {Thrust_request:.2f} N')

# %% Geometry definition
m_air = Thrust_request / ST
mf_fuel = f * m_air

# Corrected regimes
m_corr_comp = corrected_regimes.corrected_flow(m_air,result_2.T,result_2.P)
m_corr_turb = corrected_regimes.corrected_flow(m_air*(1+result_4.f),result_4.T,result_4.P)
N_corr_comp = corrected_regimes.corrected_speed(N,result_2.T)
N_corr_turb = corrected_regimes.corrected_speed(N,result_4.T)

# Areas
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

# Export areas to CSV in Engine-parameters/ for the off-design analysis
areas_csv = Path(__file__).resolve().parent.parent / 'Engine-parameters' / 'design_areas.csv'
areas.to_csv(areas_csv, index=False)
print(f'Areas exported to {areas_csv}')

# Export the design-point data needed by the off-design analysis to scale the
# compressor and turbine maps
design_point = pd.DataFrame({
    'parameter': ['m_air', 'wc2_design', 'N2_design','OPR', 'eta_c',
                 'wc4_design','N4_design', 'PR_t', 'eta_t'],
    'value': [
        m_air,                                     # kg/s
        m_corr_comp,          # compressor map design flow
        N_corr_comp,
        OPR,  # pressure ratio
        result_3.eta_is,                      # compressor map design PR and eta
        m_corr_turb,  # turbine map design flow
        N_corr_turb,
        result_4.P / result_5.P, result_5.eta_is,  # turbine map design PR and eta
    ],
})
design_point_csv = Path(__file__).resolve().parent.parent / 'Engine-parameters' / 'design_point.csv'
design_point.to_csv(design_point_csv, index=False)
print(f'Design point data exported to {design_point_csv}')

# %% Output tables
print('\nCycle data, design point (take-off):')
print(fluid_df.to_string(index=False, float_format=lambda v: f'{v:.4g}'))

# Table C: aircraft data assumed/determined
aircraft_df = pd.DataFrame([{
    'Mach': M0,
    'altitude [m]': 0.0,
    'fuel mass [kg]': fuel_mass,
    'engines': number_engines,
    'AoA [deg]': req.angle_of_attack,
    'AoC [deg]': req.angle_of_climb,
    'L/D': req.L_over_D,
    'CL': req.lift_coefficient,
    'required thrust/engine [N]': req.thrust_per_engine,
}])
print('\nTable C - aircraft data, take-off design:')
print(aircraft_df.to_string(index=False, float_format=lambda v: f'{v:.4g}'))
