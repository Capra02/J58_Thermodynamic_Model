"""Off-design analysis of the J58 thermodynamic model, climb condition.

Same structure as Design/Main_design.py, but the engine geometry is fixed:
the station areas come from design_areas.csv (exported by the design run) and
the compressor/turbine pressure ratios and efficiencies come from the imported
maps (maps_off_design.py), scaled to reproduce the design point exactly.

Flight condition: CLIMB block of Flight-conditions.txt (Mach, altitude, fuel
mass, number of engines), ISA atmosphere, climb angle of 4 degrees. The
required thrust is computed with thrust_calculation.py and compared with the
thrust the engine produces at the off-design point (T4 = T4_max and
afterburner ON at T7 = T7_max, since the file says "TBD" and climb wants
maximum thrust).

Off-design matching (fixed geometry, single spool):
  - the air mass flow is set by the fixed compressor inlet area A2 at the
    design inlet Mach M2:  m_air = rho2 * v2 * A2
  - the unknown is the corrected compressor speed Nc; for each Nc the
    compressor map gives beta_c from the corrected flow at station 2 and then
    OPR and eta_c; the turbine map gives beta_t from the corrected flow at
    station 4 (Nc_t = Nc referred to the design point) and then PR_t and eta_t
  - Nc is solved so that turbine work = compressor work / eta_mech
  - the nozzle is perfectly expanded (variable geometry, per the specs):
    p9 = p0 and the required exit area A9 is an output

Run from the project root:

    python Off-design/Main_off_design.py
"""

import math
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "Off-design"))

from maps_off_design import corrected_flow, load_compressor_map, load_turbine_map

import ideal_gas
import thrust_calculation
from Design import (
    Main_design as design,  # runs the design point, exports design_areas.csv
)
from Design.results_dataclass_design import FlowState
from ideal_gas import R

# %% Gas data
k_air = 1.4  # dry air
k_gas = 1.33  # combustion products
cp_air = ideal_gas.specific_heat_capacity(k_air)
cp_gas = ideal_gas.specific_heat_capacity(k_gas)


# %% Flight conditions from Flight-conditions.txt
def parse_flight_conditions(path):
    """Parse the Flight-conditions.txt blocks into {condition: {key: value}}."""
    blocks = {}
    current = None
    for raw in Path(path).read_text().splitlines():
        line = raw.strip()
        if not line:
            continue
        if ":" not in line and line == line.upper():
            current = line.title()
            blocks[current] = {}
        elif current is not None and ":" in line:
            key, value = (part.strip() for part in line.split(":", 1))
            blocks[current][key] = value
    return blocks


flight = parse_flight_conditions(ROOT / "Flight-conditions.txt")
climb = flight["Climb"]
M0 = float(climb["Mach"])
altitude = float(climb["Altitude"].rstrip("m"))
fuel_mass = float(climb["Fuel mass"].rstrip("kg"))
number_engines = int(climb["Engines"])
climb_angle = 4  # degrees, assumed
print(
    f"Climb condition: Mach {M0}, altitude {altitude:.0f} m, fuel {fuel_mass:.0f} kg, "
    f"{number_engines} engines, post combustor: {climb['Post combustor']} -> ON at T7_max"
)


# %% Standard atmosphere (ISA)
def isa(h):
    """Static temperature [K] and pressure [Pa] at altitude h [m]."""
    g, R_air, L = 9.80665, 287.05, 0.0065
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

# %% Engine parameters (geometry-independent, same as design)
p_ratio_intake = (
    1 - 0.075 * (M0 - 1) ** 1.35 if M0 >= 1 else 0.97
)  # supersonic intake recovery
M2 = design.M2  # fixed-geometry intake: compressor inlet Mach as at design
T4_max = 1366.5  # K (2000 degF limit)
T4 = T4_max
LHV = 43.5e6  # J/kg
p_ratio_combustor = 0.95
eta_comb = 0.97
eta_mech = 0.99
# Afterburner ON at max temperature (climb, "TBD" in the flight conditions)
eta_afterburner = 0.9
p_ratio_afterburner = 0.95
T7 = 2033  # K (3200 degF limit)
nozzle_efficiency = 0.97

# %% Fixed geometry from design_areas.csv
areas_df = pd.read_csv(ROOT / "design_areas.csv")
areas = dict(zip(areas_df["station"].astype(str), areas_df["Area [m^2]"]))
A2, A3, A4, A5, A7, A9_design = (areas[s] for s in ("2", "3", "4", "5", "7", "9"))
print(
    "Fixed areas [m^2]: "
    + ", ".join(f"A{s} = {areas[s]:.4f}" for s in ("2", "3", "4", "5", "7", "9"))
)

# %% Maps scaled to the design point (they reproduce it exactly at Nc = 1)
comp_map = load_compressor_map().scaled(
    design_flow=corrected_flow(design.m_air, design.result_2.T, design.result_2.P),
    design_pr=design.OPR,
    design_eta=design.result_3.eta_is,
    beta=0.6,
)
turb_map = load_turbine_map().scaled(
    design_flow=corrected_flow(
        design.m_air * (1 + design.result_4.f), design.result_4.T, design.result_4.P
    ),
    design_pr=design.result_4.P / design.result_5.P,
    design_eta=design.result_5.eta_is,
    beta=0.5,
)


# %% Off-design helpers
def mass_flow_param(M, T, P, A, k):
    """Mass flow [kg/s] through area A at total T, P and Mach M."""
    return (
        P
        * A
        * M
        * math.sqrt(k / (R * T))
        * (1 + (k - 1) / 2 * M**2) ** (-(k + 1) / (2 * (k - 1)))
    )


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


# %% Off-design cycle: mass flow fixed by A2, Nc solves the power balance
def off_design_cycle(m_air, Nc):
    """One off-design operating point for given air mass flow and corrected speed."""
    # Free stream and intake (adiabatic, fixed recovery)
    T0 = ideal_gas.total_temperature_from_mach(t0, M0, k_air)
    P0 = ideal_gas.total_pressure_from_mach(p0, M0, k_air)
    a0 = ideal_gas.sound_speed(t0, k_air)
    v0 = a0 * M0
    d0 = p0 / (R * t0)
    T2, P2 = T0, P0 * p_ratio_intake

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

    # Turbine map: single spool, Nc_t referred to the design point (Nc_t = 1 at design).
    # The turbine map flow saturates (choked turbine) over most of the beta range, so
    # beta_t is set by the power balance (turbine work = compressor work / eta_mech)
    # and the matching residual is the turbine flow continuity.
    Nc_t = Nc * math.sqrt((T2 / T4) / (design.result_2.T / design.result_4.T))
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

    # Afterburner (T7 prescribed)
    P7 = P5 * p_ratio_afterburner
    f_ab = (cp_gas * T7 - cp_gas * T5) / (LHV * eta_afterburner - cp_gas * T5)
    f_tot = f + f_ab

    # Nozzle: perfectly expanded (variable geometry), p9 = p0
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


# %% Mass flow from the fixed inlet area A2, then solve Nc from the turbine flow matching
m_air = mass_flow_param(
    M2,
    ideal_gas.total_temperature_from_mach(t0, M0, k_air),
    ideal_gas.total_pressure_from_mach(p0, M0, k_air) * p_ratio_intake,
    A2,
    k_air,
)
print(
    f"\nAir mass flow from A2 = {A2:.4f} m^2 at M2 = {M2}: m_air = {m_air:.2f} kg/s "
    f"(design: {design.m_air:.2f} kg/s)"
)

lo, hi = 0.5, 1.1  # compressor map speed range
f_lo = off_design_cycle(m_air, lo)["res_flow"]
f_hi = off_design_cycle(m_air, hi)["res_flow"]
if f_lo * f_hi > 0:
    raise RuntimeError(
        f"No matching root in Nc in [{lo}, {hi}]: "
        f"res({lo}) = {f_lo:.3f}, res({hi}) = {f_hi:.3f}"
    )
Nc = 0.5 * (lo + hi)
for _ in range(80):
    Nc = 0.5 * (lo + hi)
    res = off_design_cycle(m_air, Nc)["res_flow"]
    if abs(res) < 1e-6:
        break
    if (res > 0) == (f_lo > 0):
        lo, f_lo = Nc, res
    else:
        hi = Nc
cyc = off_design_cycle(m_air, Nc)
print(
    f"Matching solved: Nc = {Nc:.4f}, turbine flow residual = {cyc['res_flow']:.2e}, "
    f"power residual = {cyc['res_power']:.2e} J/kg"
)
print(
    f"Compressor map point: Nc = {Nc:.4f}, beta = {cyc['beta_c']:.3f} -> "
    f"OPR = {cyc['OPR']:.3f}, eta_c = {cyc['eta_c']:.4f} (design: OPR = {design.OPR:.2f}, "
    f"eta_c = {design.result_3.eta_is:.4f})"
)
print(
    f"Turbine map point:    Nc_t = {cyc['Nc_t']:.4f}, beta = {cyc['beta_t']:.3f} -> "
    f"PR_t = {cyc['PR_t']:.3f}, eta_t = {cyc['eta_t']:.4f} (design: PR_t = "
    f"{design.result_4.P / design.result_5.P:.3f}, eta_t = {design.result_5.eta_is:.4f})"
)

# %% Station table (Mach at each station from continuity with the fixed areas)
fluid_df = pd.DataFrame(
    columns=[
        "station",
        "T [K]",
        "P [Pa]",
        "t [K]",
        "p [Pa]",
        "d [kg/m^3]",
        "M",
        "a [m/s]",
        "v [m/s]",
        "m_dot [kg/s]",
    ]
)


def add_station(name, T, P, k, A, m_dot):
    M = mach_from_mdot(m_dot, T, P, A, k)
    r = station_state(T, P, k, M)
    fluid_df.loc[len(fluid_df)] = {
        "station": name,
        "T [K]": r.T,
        "P [Pa]": r.P,
        "t [K]": r.t,
        "p [Pa]": r.p,
        "d [kg/m^3]": r.d,
        "M": r.M,
        "a [m/s]": r.a,
        "v [m/s]": r.v,
        "m_dot [kg/s]": m_dot,
    }


r0 = station_state(cyc["T0"], cyc["P0"], k_air, M0)
fluid_df.loc[len(fluid_df)] = {
    "station": "0",
    "T [K]": r0.T,
    "P [Pa]": r0.P,
    "t [K]": r0.t,
    "p [Pa]": r0.p,
    "d [kg/m^3]": r0.d,
    "M": r0.M,
    "a [m/s]": r0.a,
    "v [m/s]": r0.v,
    "m_dot [kg/s]": m_air,
}
add_station("2", cyc["T2"], cyc["P2"], k_air, A2, m_air)
add_station("3", cyc["T3"], cyc["P3"], k_air, A3, m_air)
add_station("4", cyc["T4"], cyc["P4"], k_gas, A4, m_air * (1 + cyc["f"]))
add_station("5", cyc["T5"], cyc["P5"], k_gas, A5, m_air * (1 + cyc["f"]))
add_station("7", cyc["T7"], cyc["P7"], k_gas, A7, m_air * (1 + cyc["f_tot"]))
fluid_df.loc[len(fluid_df)] = {
    "station": "9",
    "T [K]": cyc["r9"].T,
    "P [Pa]": cyc["r9"].P,
    "t [K]": cyc["r9"].t,
    "p [Pa]": cyc["r9"].p,
    "d [kg/m^3]": cyc["r9"].d,
    "M": cyc["M9"],
    "a [m/s]": cyc["r9"].a,
    "v [m/s]": cyc["r9"].v,
    "m_dot [kg/s]": cyc["m9"],
}
print("\nStation table (climb, off-design):")
print(fluid_df.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

# Constraint checks from the specs
M2_off = float(fluid_df.loc[fluid_df["station"] == "2", "M"].iloc[0])
print(
    f"\nConstraint checks: T2 = {cyc['T2']:.1f} K (limits 233-700 K), "
    f"M2 = {M2_off:.3f} (limit < 0.5)"
)
print(
    f"Required nozzle exit area A9 = {cyc['A9']:.4f} m^2 "
    f"(design A9 = {A9_design:.4f} m^2, variable-geometry exhaust)"
)

# %% Thrust required vs produced
Thrust_request, angle_of_attack = thrust_calculation.thrust_requirement(
    M0, climb_angle, cyc["v0"], cyc["d0"], fuel_mass, number_engines
)
Thrust_produced = cyc["thrust"]
print(f"\nClimb angle {climb_angle} deg -> AoA = {angle_of_attack:.2f} deg")
print(f"Required thrust per engine: {Thrust_request:.1f} N")
print(f"Produced thrust per engine: {Thrust_produced:.1f} N")
print(
    f"Specific thrust {cyc['ST']:.2f} N*s/kg, TSFC {cyc['TSFC']:.2f} g/(N*h), f = {cyc['f_tot']:.4f}"
)
if Thrust_produced >= Thrust_request:
    print(
        f"OK: the engine produces {100 * (Thrust_produced / Thrust_request - 1):.1f}% more "
        f"than required -> adequate."
    )
else:
    print(
        f"NOT ADEQUATE: the engine is short by {100 * (1 - Thrust_produced / Thrust_request):.1f}% "
        f"({Thrust_request - Thrust_produced:.0f} N per engine)."
    )
