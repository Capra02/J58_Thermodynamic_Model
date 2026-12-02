"""Off_design analysis of the J58 thermodynamic model, climb condition.

Same structure as Design/Main_design.py, but the engine geometry is fixed.
The off-design does NOT re-run the design cycle: it reads the files exported
by the design run in the project root -- design_areas.csv (station areas) and
design_point.csv (design-point data used to scale the maps: design corrected
flows, pressure ratios and efficiencies of compressor and turbine, plus M2,
m_air, T2, T4). The compressor/turbine pressure ratios and efficiencies at
off-design come from the imported maps (import_maps_off_design.py), scaled to
reproduce the design point exactly.

Flight condition: CLIMB block of Flight-conditions.txt (Mach, altitude, fuel
mass, number of engines), ISA atmosphere. The climb angle is NOT given in the
specs and must be assumed (otherwise the thrust requirement is not determinate):
4 degrees here. The required thrust is computed with thrust_calculation.py and
compared with the thrust produced at each off-design point.

Three climb off-design conditions are analyzed, per the specs table:
  - cond. 3: minimum fuel consumption (minimum fuel mass flow m_fuel)
  - cond. 4: maximum thrust (T4 = T4_max, afterburner ON at T7 = T7_max)
  - cond. 5: minimum TSFC
Conds. 3 and 5 are found by scanning the throttle (T4) with the afterburner OFF
(the flight file says post-combustor "TBD": off is the determination for the
minimum-consumption points). For each condition the script prints the tables
required by the specs: (A) cycle data, (B) performance, (C) aircraft data.

Off_design matching (fixed geometry, single spool):
  - the air mass flow is set by the fixed compressor inlet area A2 (constant)
    at the design inlet Mach M2:  m_air = rho2 * v2 * A2
  - the unknown is the corrected compressor speed Nc; for each Nc the
    compressor map gives beta_c from the corrected flow at station 2 and then
    OPR and eta_c; the turbine map gives beta_t from the power balance and then
    PR_t and eta_t
  - Nc is solved so that the turbine corrected flow matches the physical
    corrected flow at station 4 (turbine work = compressor work / eta_mech
    fixes beta_t)
  - the nozzle is perfectly expanded (variable geometry, per the specs):
    p9 = p0 and the required exit area A9 is an output

Run from the project root:

    python Off_design/Main_off_design.py
"""

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__name__).resolve().parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "Off_design"))

from import_maps_off_design import corrected_flow, load_compressor_map, load_turbine_map

import ideal_gas
import thrust_calculation
from ideal_gas import R
from Off_design.off_design_dataclasses import (
    FlowState,  # This dataclass is valid in off-design as well
)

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

# %% Fixed geometry and design point exported by the design run (project root):
# design_areas.csv (station areas) and design_point.csv (map-scaling data).
# The off-design does NOT re-run the design cycle.
design_point_csv = ROOT / "design_point.csv"
if not design_point_csv.exists():
    raise FileNotFoundError(
        f"{design_point_csv} not found: run the design first "
        "(python -m Design.Main_design) to export it"
    )
dp_df = pd.read_csv(design_point_csv)
print(    "Design point read from design_point.csv")

areas_df = pd.read_csv(ROOT / "design_areas.csv")
print("Areas Imported from design_areas.csv"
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

# %% Maps scaled to the design point read from design_point.csv (they reproduce
# it exactly at Nc = 1)
comp_map = load_compressor_map().scaled(
    design_flow=dp_df["wc2_design"],
    design_pr=dp_df["OPR"],
    design_eta=dp_df["eta_c"],
    beta=0.6,
)
turb_map = load_turbine_map().scaled(
    design_flow=dp_df["wc4_design"],
    design_pr=dp_df["PR_t"],
    design_eta=dp_df["eta_t"],
    beta=0.5,
)


# %% Off_design helpers
def mass_flow_param(M, T, P, A, k):
    """Mass flow [kg/s] through area A at total T, P and Mach M."""
    p = ideal_gas.static_pressure_from_mach(P,M,k)
    t = ideal_gas.static_temperature_from_mach(T,M,k)
    density = p / (R*t)
    a = ideal_gas.sound_speed(M,t)
    return A * density * a * M

def mach_from_mdot(m_dot, T, P, A, k):
    """Subsonic Mach such that mass_flow_param(M, T, P, A, k) == m_dot (bisection)."""
    lo, hi = 1e-4, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if mass_flow_param(mid, T, P, A, k) < m_dot:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# TODO, cosa fa sta roba
def solve_beta(lookup, n, target):
    """Beta in [0, 1] with lookup(n, beta) == target (monotonic in beta)."""
    f0 = lookup(n, 0.0) - target
    f1 = lookup(n, 1.0) - target
    if f0 * f1 > 0:  # target outside the map at this speed: clamp to the nearest edge
        return 0.0 if abs(f0) < abs(f1) else 1.0
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        f_mid = lookup(n, mid) - target
        if (f_mid > 0) == (f0 > 0):
            lo, f0 = mid, f_mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

def station_state(T, P, k, M):
    """FlowState from total conditions and Mach."""
    t = ideal_gas.static_temperature_from_mach(T, M, k)
    p = ideal_gas.static_pressure_from_mach(P, M, k)
    h = ideal_gas.specific_heat_capacity(k) * t
    d = p / (R * t)
    a = ideal_gas.sound_speed(t, k)
    return FlowState(
        T, P, ideal_gas.specific_heat_capacity(k) * T, t, p, h, d, M, a, a * M
    )


# %% Off_design cycle: mass flow fixed by A2, Nc solves the turbine flow matching
def off_design_cycle(m_air, Nc, T4, T7=None):
    """One off-design operating point for given air mass flow, corrected speed Nc,
    combustor exit temperature T4 [K] and afterburner exit temperature T7 [K].
    If T7 is None the afterburner is OFF (T7 = T5, no fuel added)."""
    # TODO definisci tutte le stazioni nel file statori per miglior lettura
    # Free stream and intake (adiabatic, fixed recovery) TODO inserisci nel dataframe FlowState
    T0 = ideal_gas.total_temperature_from_mach(t0, M0, k_air)
    P0 = ideal_gas.total_pressure_from_mach(p0, M0, k_air)
    a0 = ideal_gas.sound_speed(t0, k_air)
    v0 = a0 * M0
    d0 = p0 / (R * t0)
    T2, P2 = T0, P0 * p_ratio_intake

    # TODO capisci come leggere le mappe per capire se fa errori
    # Compressor map: beta from corrected flow, then OPR and efficiency from the map
    wc2 = corrected_flow(m_air, T2, P2)
    beta_c = solve_beta(comp_map.mass_flow, Nc, wc2)
    OPR = comp_map.pressure_ratio(Nc, beta_c)
    eta_c = comp_map.efficiency(Nc, beta_c)
    T3 = T2 * (1 + (OPR ** ((k_air - 1) / k_air) - 1) / eta_c)
    P3 = OPR * P2
    dH_c = cp_air * (T3 - T2)

    # Combustor (T4 prescribed)
    P4 = P3 * p_ratio_combustor
    f = (cp_gas * T4 - cp_air * T3) / (LHV * eta_comb - cp_air * T3)

    # TODO capisci come leggere le mappe per capire se fa errori
    # Turbine map: single spool, Nc_t referred to the design point (Nc_t = 1 at design).
    # The turbine map flow saturates (choked turbine) over most of the beta range, so
    # beta_t is set by the power balance (turbine work = compressor work / eta_mech)
    # and the matching residual is the turbine flow continuity.
    Nc_t = Nc * math.sqrt((T2 / T4) / (dp["T2"] / dp["T4"]))
    T5_req = T4 - dH_c / (
        eta_mech * cp_gas
    )  # turbine exit temperature from the power balance

    def turbine_T5(beta):
        pr = turb_map.pressure_ratio(Nc_t, beta)
        et = turb_map.efficiency(Nc_t, beta)
        return T4 * (1 - et * (1 - (1 / pr) ** ((k_gas - 1) / k_gas)))

    # T5_map decreases with beta: bisection for turbine_T5(beta) = T5_req
    t_lo, t_hi = turbine_T5(0.0), turbine_T5(1.0)
    if T5_req >= t_lo:
        beta_t = 0.0
    elif T5_req <= t_hi:
        beta_t = 1.0
    else:
        lo_b, hi_b = 0.0, 1.0
        for _ in range(60):
            mid = 0.5 * (lo_b + hi_b)
            if turbine_T5(mid) > T5_req:
                lo_b = mid
            else:
                hi_b = mid
        beta_t = 0.5 * (lo_b + hi_b)
    PR_t = turb_map.pressure_ratio(Nc_t, beta_t)
    eta_t = turb_map.efficiency(Nc_t, beta_t)
    P5 = P4 / PR_t
    T5 = turbine_T5(beta_t)
    dH_t = cp_gas * (T4 - T5)

    # Matching residual: turbine corrected flow at the power-balance beta must
    # equal the physical corrected flow at station 4
    wc4 = corrected_flow(m_air * (1 + f), T4, P4)
    res_power = dH_t - dH_c / eta_mech  # ~0 by construction of beta_t
    res_flow = wc4 - turb_map.mass_flow(Nc_t, beta_t)

    # Afterburner: tutto da sistemare

    if not afterburner:
        T7 = T5
    P7 = P5 * p_ratio_afterburner
    # TODO This is wrong, the T7 is an output and f_ab is an input
    f_ab = 0.0 if not afterburner else (cp_gas * T7 - cp_gas * T5) / (LHV * eta_afterburner - cp_gas * T5)
    f_tot = f + f_ab

    # Nozzle: perfectly expanded (variable geometry), p9 = p0
    # TODO migliora la formattazione, definisci la funzione ugello e richiamala
    m9 = m_air * (1 + f_tot)
    if P7 > p0:
        # perfectly expanded nozzle with efficiency (de Saint Venant Wantzel, as in design)
        v9 = math.sqrt(
            nozzle_efficiency
            * 2
            * cp_gas
            * T7
            * (1 - (p0 / P7) ** ((k_gas - 1) / k_gas))
        )
        t9 = T7 - v9**2 / (2 * cp_gas)
        a9 = ideal_gas.sound_speed(t9, k_gas)
        M9 = v9 / a9
        d9 = p0 / (R * t9)
        r9 = FlowState(T7, P7, cp_gas * T7, t9, p0, cp_gas * t9, d9, M9, a9, v9)
        A9 = m9 / (r9.d * r9.v)  # required exit area (variable nozzle)
        # Performance (perfectly expanded: p9 = p0, no pressure term)
        ST = (1 + f_tot) * r9.v - v0
        thrust = m_air * ST
        TSFC = (f_tot / ST) * 1000 * 3600  # g/(N*h)
    else:
        # cannot expand to ambient: not a valid operating point
        r9 = None
        M9, A9, ST, thrust, TSFC = (
            float("nan"),
            float("nan"),
            float("-inf"),
            float("-inf"),
            float("nan"),
        )

    return {
        "T0": T0,
        "P0": P0,
        "v0": v0,
        "d0": d0,
        "T2": T2,
        "P2": P2,
        "Nc": Nc,
        "wc2": wc2,
        "beta_c": beta_c,
        "OPR": OPR,
        "eta_c": eta_c,
        "T3": T3,
        "P3": P3,
        "dH_c": dH_c,
        "T4": T4,
        "P4": P4,
        "f": f,
        "Nc_t": Nc_t,
        "wc4": wc4,
        "beta_t": beta_t,
        "PR_t": PR_t,
        "eta_t": eta_t,
        "T5": T5,
        "P5": P5,
        "dH_t": dH_t,
        "T7": T7,
        "P7": P7,
        "afterburner": afterburner,
        "f_ab": f_ab,
        "f_tot": f_tot,
        "M9": M9,
        "r9": r9,
        "A9": A9,
        "m9": m9,
        "res_power": res_power,
        "res_flow": res_flow,
        "ST": ST,
        "thrust": thrust,
        "TSFC": TSFC,
    }


# %% Air mass flow from the fixed compressor inlet area A2 (constant geometry)
# TODO given the flight conditions and given the output of the intake calculate the properties and then the mach number at compressor inlet
m_air = mass_flow_param(
    M2,
    ideal_gas.total_temperature_from_mach(t0, M0, k_air),
    ideal_gas.total_pressure_from_mach(p0, M0, k_air) * p_ratio_intake,
    A2,
    k_air,
)
print(
    f"\nAir mass flow from A2 = {A2:.4f} m^2 at M2 = {M2}: m_air = {m_air:.2f} kg/s "
    f"(design: {dp['m_air']:.2f} kg/s)"
)


def solve_operating_point(T4, T7=None, n_lo=0.4, n_hi=1.15):
    """Solve the single-spool matching for given T4/T7: Nc such that the turbine
    corrected flow at the power-balance beta equals the physical value at
    station 4. Returns the cycle dict, or None if no root is bracketed."""
    grid = np.linspace(n_lo, n_hi, 26)
    prev_n = grid[0]
    prev_res = off_design_cycle(m_air, prev_n, T4, T7)["res_flow"]
    bracket = None
    for n in grid[1:]:
        res = off_design_cycle(m_air, n, T4, T7)["res_flow"]
        if prev_res == 0.0 or prev_res * res < 0:
            bracket = (prev_n, n, prev_res)
            break
        prev_n, prev_res = n, res
    if bracket is None:
        return None
    lo, hi, f_lo = bracket
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        res = off_design_cycle(m_air, mid, T4, T7)["res_flow"]
        if abs(res) < 1e-6:
            lo = hi = mid
            break
        if (res > 0) == (f_lo > 0):
            lo, f_lo = mid, res
        else:
            hi = mid
    return off_design_cycle(m_air, 0.5 * (lo + hi), T4, T7)


# %% Climb off-design conditions (specs table): cond. 3 min fuel, 4 max thrust, 5 min TSFC
# Cond. 4 - maximum thrust: T4 = T4_max, afterburner ON at T7 = T7_max
cond4 = solve_operating_point(T4_max, T7_max)
if cond4 is None or cond4["thrust"] <= 0:
    raise RuntimeError("No valid matching root for the max-thrust climb point (T4 = T4_max, AB ON)")
print(
    f"Cond. 4 (max thrust): Nc = {cond4['Nc']:.4f}, res_flow = {cond4['res_flow']:.2e}, "
    f"res_power = {cond4['res_power']:.2e} J/kg, OPR = {cond4['OPR']:.3f}, "
    f"eta_c = {cond4['eta_c']:.4f} -> thrust = {cond4['thrust']:.1f} N, "
    f"TSFC = {cond4['TSFC']:.2f} g/(N*h)"
)

# Conds. 3/5 - throttle scan (T4) with afterburner OFF. Valid points: thrust > 0 and
# f_tot > 0 (below T4 ~ 570 K the fuel flow would be negative, non-physical).
# m_air is fixed by A2, so minimum fuel consumption = minimum f_tot.
T4_grid = np.linspace(570.0, T4_max, 60)
scan = []
for t4 in T4_grid:
    cyc = solve_operating_point(float(t4), None)
    if cyc is not None and cyc["thrust"] > 0 and cyc["f_tot"] > 0:
        scan.append(cyc)
if not scan:
    raise RuntimeError("No valid operating point found in the T4 scan (afterburner OFF)")
scan_df = pd.DataFrame([{
    "T4 [K]": c["T4"], "Nc": c["Nc"], "OPR": c["OPR"], "thrust [N]": c["thrust"],
    "TSFC [g/(N h)]": c["TSFC"], "m_fuel [kg/s]": c["f_tot"] * m_air, "f_tot": c["f_tot"],
} for c in scan])
print("\nOff_design operating line, climb, afterburner OFF (throttle scan):")
print(scan_df.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
cond3 = min(scan, key=lambda c: c["f_tot"])  # cond. 3: minimum fuel consumption
cond5 = min(scan, key=lambda c: c["TSFC"])    # cond. 5: minimum TSFC
print(
    f"Cond. 3 (min fuel):   T4 = {cond3['T4']:.0f} K, Nc = {cond3['Nc']:.4f}, "
    f"thrust = {cond3['thrust']:.1f} N, m_fuel = {cond3['f_tot'] * m_air:.4f} kg/s, "
    f"TSFC = {cond3['TSFC']:.2f} g/(N*h)"
)
print(
    f"Cond. 5 (min TSFC):   T4 = {cond5['T4']:.0f} K, Nc = {cond5['Nc']:.4f}, "
    f"thrust = {cond5['thrust']:.1f} N, m_fuel = {cond5['f_tot'] * m_air:.4f} kg/s, "
    f"TSFC = {cond5['TSFC']:.2f} g/(N*h)"
)
print(
    "Note: with fixed geometry m_air is constant, so fuel consumption decreases "
    "monotonically with the throttle: conds. 3 and 5 sit at the lowest T4 with "
    "positive fuel flow."
)

conditions = [
    ("3 climb min fuel", cond3),
    ("4 climb max thrust", cond4),
    ("5 climb min TSFC", cond5),
]


# %% Table B: performance summary of the three climb conditions
def summary_row(name, cyc):
    return {
        "condition": name,
        "T4 [K]": cyc["T4"],
        "afterburner": "ON" if cyc["afterburner"] else "OFF",
        "T7 [K]": cyc["T7"],
        "Nc": cyc["Nc"],
        "beta_c": cyc["beta_c"],
        "OPR": cyc["OPR"],
        "eta_c": cyc["eta_c"],
        "PR_t": cyc["PR_t"],
        "eta_t": cyc["eta_t"],
        "thrust [N]": cyc["thrust"],
        "ST [N s/kg]": cyc["ST"],
        "TSFC [g/(N h)]": cyc["TSFC"],
        "m_fuel [kg/s]": cyc["f_tot"] * m_air,
        "f_tot": cyc["f_tot"],
        "A9 [m^2]": cyc["A9"],
    }


summary_df = pd.DataFrame([summary_row(name, cyc) for name, cyc in conditions])
print("\nTable B - performance summary, climb off-design:")
print(summary_df.to_string(index=False, float_format=lambda v: f"{v:.4g}"))


# %% Table A: station table (with areas) for each condition
def station_table(cyc):
    df = pd.DataFrame(
        columns=[
            "station", "T [K]", "P [Pa]", "t [K]", "p [Pa]", "d [kg/m^3]",
            "M", "a [m/s]", "v [m/s]", "m_dot [kg/s]", "A [m^2]",
        ]
    )

    def add_station(name, T, P, k, A, m_dot):
        M = mach_from_mdot(m_dot, T, P, A, k)
        r = station_state(T, P, k, M)
        df.loc[len(df)] = {
            "station": name, "T [K]": r.T, "P [Pa]": r.P, "t [K]": r.t,
            "p [Pa]": r.p, "d [kg/m^3]": r.d, "M": r.M, "a [m/s]": r.a,
            "v [m/s]": r.v, "m_dot [kg/s]": m_dot, "A [m^2]": A,
        }

    r0 = station_state(cyc["T0"], cyc["P0"], k_air, M0)
    df.loc[len(df)] = {
        "station": "0", "T [K]": r0.T, "P [Pa]": r0.P, "t [K]": r0.t,
        "p [Pa]": r0.p, "d [kg/m^3]": r0.d, "M": r0.M, "a [m/s]": r0.a,
        "v [m/s]": r0.v, "m_dot [kg/s]": m_air,
        "A [m^2]": m_air / (r0.d * r0.v),  # capture streamtube area
    }
    add_station("2", cyc["T2"], cyc["P2"], k_air, A2, m_air)
    add_station("3", cyc["T3"], cyc["P3"], k_air, A3, m_air)
    add_station("4", cyc["T4"], cyc["P4"], k_gas, A4, m_air * (1 + cyc["f"]))
    add_station("5", cyc["T5"], cyc["P5"], k_gas, A5, m_air * (1 + cyc["f"]))
    add_station("7", cyc["T7"], cyc["P7"], k_gas, A7, m_air * (1 + cyc["f_tot"]))
    df.loc[len(df)] = {
        "station": "9", "T [K]": cyc["r9"].T, "P [Pa]": cyc["r9"].P,
        "t [K]": cyc["r9"].t, "p [Pa]": cyc["r9"].p, "d [kg/m^3]": cyc["r9"].d,
        "M": cyc["M9"], "a [m/s]": cyc["r9"].a, "v [m/s]": cyc["r9"].v,
        "m_dot [kg/s]": cyc["m9"], "A [m^2]": cyc["A9"],  # required variable-geometry area
    }
    return df


for name, cyc in conditions:
    print(f"\nTable A - cycle data, climb off-design, cond. {name}:")
    print(station_table(cyc).to_string(index=False, float_format=lambda v: f"{v:.4g}"))

# %% Constraint checks from the specs (T2, M2 identical for all conditions: m_air fixed by A2)
tab4 = station_table(cond4)
M2_off = float(tab4.loc[tab4["station"] == "2", "M"].iloc[0])
print(
    f"\nConstraint checks: T2 = {cond4['T2']:.1f} K (limits 233-700 K), "
    f"M2 = {M2_off:.3f} (limit < 0.5), T4 <= {T4_max:.1f} K (2000 degF), "
    f"T7 <= {T7_max:.0f} K (3200 degF)"
)
print(
    "Required nozzle exit area A9 per condition: "
    + ", ".join(f"{name}: {cyc['A9']:.4f} m^2" for name, cyc in conditions)
    + f" (design A9 = {A9_design:.4f} m^2, variable-geometry exhaust)"
)


# %% Table C: aircraft data + required vs produced thrust
req = thrust_calculation.thrust_requirement(
    M0, climb_angle, cond4["v0"], cond4["d0"], fuel_mass, number_engines
)
aircraft_df = pd.DataFrame([{
    "Mach": M0,
    "altitude [m]": altitude,
    "fuel mass [kg]": fuel_mass,
    "engines": number_engines,
    "climb angle (AoC) [deg]": req.angle_of_climb,
    "AoA [deg]": req.angle_of_attack,
    "L/D": req.L_over_D,
    "CL": req.lift_coefficient,
    "required thrust/engine [N]": req.thrust_per_engine,
}])
print("\nTable C - aircraft data, climb:")
print(aircraft_df.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

print(
    f"\nClimb angle {climb_angle:.0f} deg (assumed) -> AoA = {req.angle_of_attack:.2f} deg, "
    f"L/D = {req.L_over_D:.2f}"
)
print(f"Required thrust per engine: {req.thrust_per_engine:.1f} N")
for name, cyc in conditions:
    margin = 100 * (cyc["thrust"] / req.thrust_per_engine - 1)
    verdict = "adequate" if cyc["thrust"] >= req.thrust_per_engine else "NOT adequate"
    print(
        f"Cond. {name}: produced {cyc['thrust']:.1f} N per engine "
        f"({margin:+.1f}% vs required) -> {verdict}; "
        f"ST {cyc['ST']:.2f} N*s/kg, TSFC {cyc['TSFC']:.2f} g/(N*h), f = {cyc['f_tot']:.4f}"
    )
