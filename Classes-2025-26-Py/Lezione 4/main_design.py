"""
Main Design - Python conversion of MATLAB jet engine thermodynamic cycle calculation
"""
import gas_ideale
import componenti


# ============================================================
# Pre-processing
# ============================================================

# Dati del gas ideale - aria
gas_ideale.R = 287.05  # J/(kg*K) - Air gas constant
k_air = 1.4
k_gas = 1.33

# Dati di volo
p0 = 22628  # Pa
t0 = 216.7  # K
M0 = 0.8

# Parametri di intake
p_ratio_intake = 0.995
M2 = 0.5
mf = 31.7056  # kg/s

# Parametri del compressore
OPR1 = 3
OPR2 = 3
eta_comp1 = 0.84
eta_comp2 = 0.84
M25 = 0.3
M3 = 0.1

# Parametri del bypass
MFR = 0.9

# Parametri del combustore
T4 = 1400  # K
p_ratio_comb = 0.975
LHV = 43.1e6  # J/kg
eta_comb = 0.999
M4 = 0.2

# Parametri della turbina
eta_turb = 0.89
eta_mech = 0.995
M5 = 0.4

# Parametri dell'ugello
p_ratio_nozzle = 0.98


# ============================================================
# Calcolo del ciclo
# ============================================================

# Free stream
T0, P0, t0, p0, d0, M0_out, a0, v0, k0 = componenti.free_stream(t0, p0, M0, k_air)

# Intake
T2, P2, t2, p2, d2, M2_out, a2, v2, k2, mf2 = componenti.intake(
    T0, P0, k_air, p_ratio_intake, M2, mf
)

# Compressor 1 (Fan)
T25, P25, t25, p25, d25, M25_out, a25, v25, k25, H25, Power1, mf25 = componenti.compressore(
    T2, P2, k_air, OPR1, eta_comp1, M25, mf2
)

# Bypass
T251, P251, t251, p251, d251, M251, a251, v251, k251, mf251 = componenti.bypass(
    T2, P2, mf2, MFR
)

# Compressor 2 (Core)
T3, P3, t3, p3, d3, M3_out, a3, v3, k3, H3, Power2, mf3 = componenti.compressore(
    T251, P251, k_air, OPR2, eta_comp2, M3, mf251
)

# Combustor
T4_out, P4, t4, p4, d4, M4_out, a4, v4, k4, mf_fuel, mf4 = componenti.combustore(
    T4, P3, k_gas, H3, p_ratio_comb, LHV, eta_comb, M4, mf3
)

# Turbine
T5, P5, t5, p5, d5, M5_out, a5, v5, k5, mf5 = componenti.turbina(
    T4_out, P4, k_gas, Power1 + Power2, eta_mech, eta_turb, M5, mf4
)

# Nozzle
T9, P9, t9, p9, d9, M9, a9, v9, k9, mf9 = componenti.nozzle(
    T5, P5, k_gas, p_ratio_nozzle, p0, mf5
)


# ============================================================
# Post-processing
# ============================================================

# Collect results into arrays
P = [P0, P2, P3, P4, P5, P9]
T = [T0, T2, T3, T4_out, T5, T9]
p = [p0, p2, p3, p4, p5, p9]
t = [t0, t2, t3, t4, t5, t9]


# Thrust calculations (commented out in original MATLAB)
Thrust_target = 70000  # N

# Specific_Thrust = mf9*v9 - mf*v0 + (p[-1]-p[0])/(v0*d0)
# mf = Thrust_target/Specific_Thrust
# TSFC = mf_fuel/Thrust_target  # kg/(N*s)
# TSFC = mf_fuel/(Thrust_target/1000)  # kg/(kN*s)


# ============================================================
# Output results
# ============================================================

print("=" * 60)
print("Jet Engine Thermodynamic Cycle Results")
print("=" * 60)
print()

print("Flow Parameters:")
print(f"  Mass flow rate (inlet): {mf:.4f} kg/s")
print(f"  Fuel mass flow rate: {mf_fuel:.4f} kg/s")
print(f"  Exit mass flow rate: {mf9:.4f} kg/s")
print()

print("Station Properties:")
print(f"{'Station':<10} {'P (Pa)':<15} {'T (K)':<15} {'p (Pa)':<15} {'t (K)':<15}")
print("-" * 70)

stations = ['0', '2', '3', '4', '5', '9']
for i, station in enumerate(stations):
    print(f"{station:<10} {P[i]:<15.2f} {T[i]:<15.2f} {p[i]:<15.2f} {t[i]:<15.2f}")

print()
print("Compressor Power:")
print(f"  Power1 (Fan): {Power1:.2f} W")
print(f"  Power2 (Core): {Power2:.2f} W")
print(f"  Total: {Power1 + Power2:.2f} W")
print()

print("Exit Conditions:")
print(f"  Exit velocity (v9): {v9:.2f} m/s")
print(f"  Exit Mach number (M9): {M9:.4f}")
print(f"  Exit static pressure (p9): {p9:.2f} Pa")
print()

# Calculate approximate thrust and TSFC
try:
    specific_thrust = (mf9 * v9 - mf * v0 + (p[-1] - p[0]))
    thrust = specific_thrust  # Simplified - actual thrust would need area calculations
    tsfc = mf_fuel / Thrust_target  # kg/(N*s)
    tsfc_kN = mf_fuel / (Thrust_target / 1000)  # kg/(kN*s)
    
    print("Performance:")
    print(f"  Thrust: {thrust:.2f} N")
    print(f"  TSFC: {tsfc:.6f} kg/(N*s)")
    print(f"  TSFC: {tsfc_kN:.6f} kg/(kN*s)")
except:
    pass

print()
print("=" * 60)
