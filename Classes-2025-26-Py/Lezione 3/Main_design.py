import numpy as np
import matplotlib
matplotlib.use('Agg')  # Use non-interactive backend
import matplotlib.pyplot as plt

# --- Funzioni termodinamiche ---
def total_temperature_from_Mach(t: float, M: float, k: float) -> float:
    """Calcola la temperatura totale da Mach, temperatura statica e k."""
    return t * (1 + (k - 1) / 2 * M**2)

def total_pressure_from_Mach(p: float, M: float, k: float) -> float:
    """Calcola la pressione totale da Mach, pressione statica e k."""
    return p * (1 + (k - 1) / 2 * M**2) ** (k / (k - 1))

def sound_speed(t: float, k: float, R: float) -> float:
    """Calcola la velocità del suono [m/s] da temperatura, k e R."""
    return np.sqrt(k * R * t)

def heat_capacity_at_constant_pressure(k: float, R: float) -> float:
    """Calcola il calore specifico a pressione costante [J/(kg·K)]."""
    return R * k / (k - 1)

def static_pressure_from_Mach(P: float, M: float, k: float) -> float:
    """Calcola la pressione statica da pressione totale, Mach e k."""
    return P * (1 + (k - 1) / 2 * M**2) ** (-k / (k - 1))

def static_temperature_from_Mach(T: float, M: float, k: float) -> float:
    """Calcola la temperatura statica da temperatura totale, Mach e k."""
    return T * (1 + (k - 1) / 2 * M**2) ** (-1)

def Mach_from_pressure(p: float, P: float, k: float) -> float:
    """Calcola il numero di Mach da pressione statica, pressione totale e k."""
    ratio = (P / p) ** ((k - 1) / k)
    return np.sqrt(2 / (k - 1) * (ratio - 1))

# --- Dati globali ---
R = 287.05  # J/(kg·K) - aria
k_air = 1.4
k_gas = 1.33

# --- Condizioni di volo (free stream) ---
p0 = 22628.0  # Pa
t0 = 216.7    # K
M0 = 0.8

# Calcolo grandezze totali al free stream
T0 = total_temperature_from_Mach(t0, M0, k_air)
P0 = total_pressure_from_Mach(p0, M0, k_air)
a0 = sound_speed(t0, k_air, R)
v0 = a0 * M0
d0 = p0 / (R * t0)

# --- Parametri dei componenti ---
p_ratio_intake = 0.995
eta_comp = 0.88
T4 = 1400.0      # K
p_ratio_comb = 0.975
LHV = 43.1e6     # J/kg
eta_comb = 0.999
eta_turb = 0.89
eta_mech = 0.995
p_ratio_nozzle = 0.98
Thrust_target = 70000.0  # N

# --- Array per i risultati ---
OPR_range = np.arange(1, 26)  # 1..25
mf = np.zeros(25)
mf_fuel = np.zeros(25)
TSFC = np.zeros(25)

# --- Loop su OPR ---
for i, OPR in enumerate(OPR_range):
    # --- Intake ---
    P2 = P0 * p_ratio_intake
    T2 = T0

    # --- Compressore ---
    P3 = OPR * P2
    TR_compr = OPR ** ((k_air - 1) / k_air)
    T3_ise = TR_compr * T2
    T3 = (T3_ise - T2) / eta_comp + T2

    # Salto entalpico
    cp_air = heat_capacity_at_constant_pressure(k_air, R)
    H2 = cp_air * T2
    H3 = cp_air * T3
    dH_compr = H3 - H2

    # --- Combustore ---
    P4 = P3 * p_ratio_comb
    cp_gas = heat_capacity_at_constant_pressure(k_gas, R)
    H4 = cp_gas * T4
    f = (H4 - H3) / (LHV * eta_comb - H4)

    # --- Turbina ---
    dH_turb = dH_compr / eta_mech
    T5 = T4 - dH_turb / cp_gas
    T5_ise = (T5 - T4) / eta_turb + T4
    TR_ise_turb = T5_ise / T4
    PR_turb = TR_ise_turb ** (k_gas / (k_gas - 1))
    P5 = P4 / PR_turb  # Nota: PR_turb > 1 → P5 < P4

    # --- Ugello ---
    T9 = T5
    P9 = P5 * p_ratio_nozzle

    # Condizioni statiche all'uscita
    p9_sonic = static_pressure_from_Mach(P9, 1.0, k_gas)
    if p9_sonic > p0:
        # Ugello choked (sonico)
        M9 = 1.0
        p9 = p9_sonic
    else:
        # Ugello subsonico
        p9 = p0
        M9 = Mach_from_pressure(p9, P9, k_gas)

    t9 = static_temperature_from_Mach(T9, M9, k_gas)
    a9 = sound_speed(t9, k_gas, R)
    v9 = a9 * M9

    # --- Post-processing ---
    Specific_Thrust = (1 + f) * v9 - v0 + (p9 - p0) / (v0 * d0)
    mf[i] = Thrust_target / Specific_Thrust
    mf_fuel[i] = mf[i] * f
    TSFC[i] = mf_fuel[i] / (Thrust_target / 1000)  # kg/(kN·s)

# --- Plotting ---
plt.figure(figsize=(15, 5))

# 1. Portata d'aria
plt.subplot(1, 3, 1)
plt.plot(OPR_range, mf, 'k')
plt.grid(True)
plt.xlabel('OPR [-]')
plt.ylabel('Portata d\'aria ingerita [kg/s]')

# 2. Portata di carburante
plt.subplot(1, 3, 2)
plt.plot(OPR_range, mf_fuel, 'g', label='Portata di carburante [kg/s]')
plt.grid(True)
plt.xlabel('OPR [-]')
plt.legend('Portata di carburante [kg/s]')

# 3. TSFC
plt.subplot(1, 3, 3)
plt.plot(OPR_range, TSFC, 'b', label='TSFC [kg/(kN·s)]')
plt.grid(True)
plt.xlabel('OPR [-]')
plt.legend('TSFC [kg/(kN·s)]')

plt.tight_layout()
plt.savefig('design_plots.png', dpi=300, bbox_inches='tight')
print("Plots saved to 'design_plots.png'")
print("Design analysis complete. Results for OPR range 1-25 have been generated.")