import numpy as np
import ideal_gas
import stators
import rotors


M0 = 1.2
# Intake
if M0>1:
    p_ratio_intake = 1 - 0.0075*(M0-1)**1.35
else:
    p_ratio_intake = 0.97


## Free stream ###############################
T0, P0, _, _, _, a0, v0 = stators.free_stream(t0, p0, M0, k_air)

## Intake ############
T2, P2, _, _, _, _, v2 = stators.intake(T0, P0, k_air, p_ratio_intake, M2)
if not 233 < T2 < 700:
    print("Warning: the temperature entering the compressor is outside of operating range")
if M2>0.5:
    print("Warning: the Mach entering the compressor is outside of operating range")


## Compressor ##############
# Low Pressure Compressor
T25, P25, _, _, _, _, _, dH25 = rotors.compressor(T2, P2, k_air, OPR_low, eta_comp_low, M25)

## Bypass # to be implemented

# High Pressure Compressor
T3, P3, _, _, _, _, _, dH3 = rotors.compressor(T25, P25, k_air, OPR_high, eta_comp_high, M3)
H3 = ideal_gas.specific_heat_capacity(k_air) * T3

dH_compressor = dH25 + dH3

# Combustor
T4, P4, _, _, _, _, _, H4, f = stators.combustor(T4, P3, k_gas, H3, p_ratio_combustor, LHV, eta_comb, M4)


## Turbine ##############
T5, P5, t5, p5, d5, a5, v5 = rotors.turbine(T4,P4,k_gas,dH_compressor,eta_mech,eta_turb,M5)

## Mixer ################
# implement mixer function

## Post-combustor
T7, P7, _, _, _, _, _, H7, f = stators.combustor(T6, P6, k_gas, H6, p_ratio_post_combustor, LHV, eta_post-comb, M6)


## Nozzle ###############
T9, P9, t9, p9, d9, a9, v9 = stators.nozzle(T7, P7, k_mix, p_ratio_nozzle,p0)