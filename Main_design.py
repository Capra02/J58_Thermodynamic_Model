import stators
import rotors
import math
import pandas as pd
from dataclasses import asdict

#%% Common data
# Gas Data
k_air = 1.4 # for dry air
k_gas = 1.33

# Flight conditions, takeoff condition
p0 = 101325 # Ambient pressure
t0 = 300
M0 = 0.32

#%% Engine Parameters
# Intake parameters
p_ratio_intake = 0.97 # subsonic design point
M2 = 0.3  # Desired Mach at compressor inlet
# Compressor parameters
OPR_low = 3
eta_comp_low = 0.87 # polytropic efficiency
M25 = 0.3
OPR_high = 3
eta_comp_high = 0.87 # polytropic efficiency
M3 = 0.1
# Combustor parameters
T4_max = 1366.5 #K
p_ratio_combustor = 0.95 # pressure losses
LHV = 43.1e6 # J/kg
eta_comb = 0.98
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
p_ratio_nozzle = 0.97

Thrust_request = 70000 # N  ## Placeholder number

#%% Engine Cycle
# Engine stages dict
engine = dict()

## Free stream ###############################
engine['0'] = stators.free_stream(t0, p0, M0, k_air)

## Intake ############
engine['2'] = stators.intake(engine['0'].T, engine['0'].P, k_air, p_ratio_intake, M2)

## Compressor ##############
# Low Pressure Compressor
engine['25'] = rotors.compressor(engine['2'].T, engine['2'].P, k_air, OPR_low, eta_comp_low, M25)
# No bypass at design point
# High Pressure Compressor
engine['3'] = rotors.compressor(engine['25'].T, engine['25'].P, k_air, OPR_high, eta_comp_high, M3)
dH_compressor = engine['25'].dH + engine['3'].dH

# Combustor
engine['4'] = stators.combustor(T4_max, engine['3'].P, k_gas, engine['3'].H, p_ratio_combustor, LHV, eta_comb, M4)

## Turbine ##############
engine['5'] = rotors.turbine(engine['4'].T, engine['4'].P, k_gas, dH_compressor, eta_mech, eta_turb, M5)

## Mixer not needed since there is no bypass
engine['6'] = engine['5']

## Afterburner
engine['7'] = stators.combustor(engine['6'].T, engine['6'].P, k_gas, engine['6'].H, p_ratio_afterburner, LHV, eta_afterburner, M5)

## Nozzle ###############
engine['9'] = stators.nozzle(engine['7'].T, engine['7'].P, k_gas, p_ratio_nozzle, p0)

#%% Performance ##################
# we calculate mass flows from specific thrust
f = engine['4'].f + engine['7'].f
ST = (1+f) * engine['9'].v - engine['0'].v + (engine['9'].p - p0) / (engine['9'].d * engine['9'].v)
m_air = Thrust_request / ST
mf_fuel = f * m_air

## Areas
A2 = m_air / (engine['2'].d * engine['2'].v)
# TODO Calculate areas

#%% Formatting and exporting
def sigfig(x, n):
    """Round x to n significant figures."""
    if x == 0:
        return 0
    return round(x, -int(math.floor(math.log10(abs(x)))) + (n - 1))

df = pd.DataFrame.from_dict(
    {k: {kk: sigfig(vv, 4) if isinstance(vv, (int, float)) else vv
          for kk, vv in asdict(v).items()}
     for k, v in engine.items()},
    orient='index'
)
print(df)
pd.DataFrame.from_dict(
    {k: asdict(v) for k, v in engine.items()},
    orient='index'
).to_csv('stations_design.csv')