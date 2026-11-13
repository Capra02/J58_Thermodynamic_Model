clear all
close all
clc

addpath('GasIdeale')
addpath('Componenti')

%% Pre-processing

% Dati del gas ideale - aria
global R
R = 287.05;
k_air = 1.4;
k_gas = 1.33;

% Dati di volo
p0 = 22628; % Pa
t0 = 216.7; % K 
M0 = 0.8;

% Parametri di intake
p_ratio_intake = 0.995;
M2=0.5;
mf = 31.7056;

% Parametri del compressore
OPR1 = 3;
OPR2 = 3;
eta_comp1 = 0.84;
eta_comp2 = 0.84;
M25=0.3;
M3=0.1;

% Parametri del bypass
MFR = 0.9;

% Parametri del combustore
T4 = 1400;
p_ratio_comb = 0.975;
LHV = 43.1e6; % J/kg
eta_comb = 0.999;
M4=0.2;

% Parametri della turbina
eta_turb = 0.89;
eta_mech = 0.995;
M5=0.4;

% Parametri dell'ugello
p_ratio_nozzle = 0.98;

%% Calcolo del ciclo

[T0, P0, t0, p0, d0, M0, a0, v0, k0] = free_stream(t0, p0, M0, k_air);
[T2, P2, t2, p2, d2, M2, a2, v2, k2, mf2] = intake(T0, P0, k_air, p_ratio_intake, M2, mf);
[T25, P25, t25, p25, d25, M25, a25, v25, k25, H25, Power1, mf25] = ...
    compressore(T2, P2, k_air, OPR1, eta_comp1, M25, mf2);
[T251, P251, t251, p251, d251, M251, a251, v251, k251, mf251] = bypass(T2, P2, mf2, MFR);
[T3, P3, t3, p3, d3, M3, a3, v3, k3, H3, Power2, mf3] = ...
    compressore(T251, P251, k_air, OPR2, eta_comp2, M3, mf251);
[T4, P4, t4, p4, d4, M4, a4, v4, k4, mf_fuel, mf4] = ...
    combustore(T4, P3, k_gas, H3, p_ratio_comb, LHV, eta_comb, M4, mf3);
[T5, P5, t5, p5, d5, M5, a5, v5, k5, mf5] = turbina(T4, P4, k_gas, Power1+Power2, eta_mech, eta_turb, M5, mf4);
[T9, P9, t9, p9, d9, M9, a9, v9, k9, mf9] = nozzle(T5, P5, k_gas, p_ratio_nozzle, p0, mf5);

P = [P0 P2 P3 P4 P5 P9]; clear P0 P2 P3 P4 P5 P9
T = [T0 T2 T3 T4 T5 T9]; clear T0 T2 T3 T4 T5 T9
p = [p0 p2 p3 p4 p5 p9]; clear p0 p2 p3 p4 p5 p9
t = [t0 t2 t3 t4 t5 t9]; clear t0 t2 t3 t4 t5 t9

%% Post-processing

Thrust_target = 70000; %N
%Specific_Thrust = mf9*v9 - mf*v0 + (p(end)-p(1))*/(v0*d0);
%mf = Thrust_target/Specific_Thrust;
% TSFC = mf_fuel/Thrust_target; %kg/(N*s)
%TSFC = mf_fuel/(Thrust_target/1000); %kg/(kN*s);

rmpath('GasIdeale')
rmpath('Componenti')