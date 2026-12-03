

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



# TODO capisci come leggere le mappe per capire se fa errori
# Compressor map: beta from corrected flow, then OPR and efficiency from the map
wc2 = corrected_flow(m_air, T2, P2)
beta_c = solve_beta(comp_map.mass_flow, Nc, wc2)
OPR = comp_map.pressure_ratio(Nc, beta_c)
eta_c = comp_map.efficiency(Nc, beta_c)
T3 = T2 * (1 + (OPR ** ((k_air - 1) / k_air) - 1) / eta_c)
P3 = OPR * P2
dH_c = cp_air * (T3 - T2)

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

