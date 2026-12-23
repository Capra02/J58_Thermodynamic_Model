import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import pandas as pd

from Off_design import stators_off_design, rotors_off_design, combustors_off_design
from import_maps_off_design import load_compressor_map, load_turbine_map

from Helpers import ideal_gas, corrected_regimes
#from  Off_design import stators_off_design, rotors_off_design
from Helpers.ideal_gas import R

# %% Gas data
k_air = 1.4  # dry air
k_gas = 1.33  # combustion products
cp_air = ideal_gas.specific_heat_capacity(k_air)
cp_gas = ideal_gas.specific_heat_capacity(k_gas)


# %% Flight conditions
M0 = 1.53
altitude = 15298 # m
fuel_mass = 15377 # kg
number_engines = 2
climb_angle = 4.0  # degrees, assumed
afterburner = True
# TODO inserisci variabile libera di ricerca che definisce la manetta del pilota, parametrizzare f ed f_ab in funzione della manetta?

# %% Standard atmosphere (ISA)
def isa(h):
    """Static temperature [K] and pressure [Pa] at altitude h [m]."""
    g, R_air, L = 9.80665, R, 0.0065
    t11 = 288.15 - L * 11000
    p11 = 101325 * (t11 / 288.15) ** (g / (R_air * L))
    if h <= 11000:
        t = 288.15 - L * h
        p = 101325 * (t / 288.15) ** (g / (R_air * L))
    else:
        t = t11
        p = p11 * math.exp(-g * (h - 11000) / (R_air * t11))
    return t, p

t0, p0 = isa(altitude)
print(f"ISA at {altitude:.0f} m: T = {t0:.2f} K, P = {p0:.1f} Pa")

# Other quantities calculations
result_0 = ideal_gas.free_stream(t0, p0, M0, k_air)

# %% Fixed geometry and design point exported by the design run
# (Engine-parameters/): design_areas.csv (station areas) and design_point.csv
# (map-scaling data). The off-design does NOT re-run the design cycle.

dp_df = pd.read_csv(ROOT / "Engine-parameters" / "design_point.csv")
print(    "Design point read from Engine-parameters/design_point.csv")

areas_df = pd.read_csv(ROOT / "Engine-parameters" / "design_areas.csv")
print("Areas Imported from Engine-parameters/design_areas.csv"
)

# %% Engine parameters (geometry-independent, same as design)
# Operating limits
T2_min = 233 # K
T2_max = 700 # K
M2_max = 0.5
T4_max = 1366.5  # K (2000 degF limit)
T7_max = 2033  # K (3200 degF limit)

# Assumed Efficiencies
p_ratio_intake = (
    1 - 0.075 * (M0 - 1) ** 1.35 if M0 >= 1 else 0.97
)  # supersonic intake recovery
p_ratio_combustor = 0.95
eta_comb = 0.97
eta_mech = 0.99
eta_afterburner = 0.95
p_ratio_afterburner = 0.95
nozzle_efficiency = 0.97

# Fuel properties
LHV = 43.5e6  # J/kg

# regime di rotazione da assumere: le eq che chiudono sono bilancio di portata in uscita da combustore=turbina
# uscita turbina = uscita ugello
# beta comp da assumere, la t4 da assumere e beta in turbina da assumere o regime di rotazione
# si suppone beta di design / ultimo beta calcolato, si esegue ciclo while
# %% Maps scaled to the design point read from design_point.csv (they reproduce
# it exactly at Nc = 1)
comp_map = load_compressor_map().scaled(
    design_flow=dp_df["wc2_design"],
    design_pr=dp_df["OPR"],
    design_eta=dp_df["eta_c"],
    beta=0.6,
)
# definire regime di rotazione corretto di design, assumerlo da funzione caricata, sia per compressore che per turbina
turb_map = load_turbine_map().scaled(
    design_flow=dp_df["wc4_design"],
    design_pr=dp_df["PR_t"],
    design_eta=dp_df["eta_t"],
    beta=0.5,
)


# %% Off_design helpers
def bypass_ratio(flight_mach):
    """Percentage of air mass flow that enters the core, first estimate"""
    if flight_mach > 2:
        bypass_ratio = 1 - 0.32 * (flight_mach-2)
        return bypass_ratio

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

# %% Off_design cycle: mass flow fixed by A2, Nc solves the turbine flow matching

# Intake
T2,P2  = stators_off_design.intake(result_0.T, result_0.P, k_air, p_ratio_intake)



# TODO First Compressor

# TODO Bypass
if M0>2:

else:

# TODO Combustor

# TODO Turbine


# TODO insert mixer
if M0>2:

else:

# TODO Afterburner
if afterburner:

else:


# TODO migliora la formattazione


