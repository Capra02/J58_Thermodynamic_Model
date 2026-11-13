clear all
close all
clc

%% Free stream

% Dati del gas ideale - aria
global R
R = 287.05;
k_air = 1.4;
k_gas = 1.33;

% Dati di volo
p0 = 22628; % Pa
t0 = 216.7; % K 
M0 = 0.8;

% Calcolo grandezze totali al free stream
T0 = total_temperature_from_Mach(t0,M0,k_air);
P0 = total_pressure_from_Mach(p0,M0,k_air);
a0 = sound_speed(t0,k_air);
v0 = a0 * M0;
d0 = p0/(R*t0);

for OPR = 1:25
    %% Intake
    
    % Parametri di intake
    p_ratio_intake = 0.995;
    
    % Calcolo delle grandezze di intake
    P2 = P0*p_ratio_intake;
    T2 = T0;
    
    %% Compressore
    
    % Parametri del compressore
    % OPR = 25;
    eta_comp = 0.88;
    
    % Calcolo delle grandezze del compressore
    P3 = OPR*P2;
    TR_compr = OPR ^ ((k_air-1)/k_air);
    T3_ise = TR_compr*T2;
    T3 = (T3_ise-T2)/eta_comp + T2;
    
    % Calcolo del salto entalpico del compressore
    cp_air = heat_capacity_at_constant_pressure(k_air);
    H2 = cp_air*T2;
    H3 = cp_air*T3;
    dH_compr=H3-H2;
    
    %% Combustore
    
    % Parametri del combustore
    T4 = 1400;
    p_ratio_comb = 0.975;
    LHV = 43.1e6; % J/kg
    eta_comb = 0.999;
    
    % Calcolo delle grandezze del combustore
    P4 = P3*p_ratio_comb;
    cp_gas = heat_capacity_at_constant_pressure(k_gas);
    H4 = cp_gas*T4;
    f = (H4 - H3)/ (LHV*eta_comb - H4);
    
    %% Turbina
    
    % Parametri della turbina
    eta_turb = 0.89;
    eta_mech = 0.995;
    
    % Calcolo della grandezze della turbina
    dH_turb = dH_compr/eta_mech;
    T5 = T4 - dH_turb/cp_gas;
    T5_ise = (T5 - T4)/eta_turb + T4;
    TR_ise_turb = T5_ise/T4;
    PR_turb = TR_ise_turb ^ (k_gas/(k_gas-1));
    P5 = P4 * PR_turb;
    
    %% Ugello
    
    % Parametri dell'ugello
    p_ratio_nozzle = 0.98;
    
    % Calcolo delle grandezze dell'ugello
    T9 = T5;
    P9 = P5*p_ratio_nozzle;
    
    % Calcolo delle grandezze statiche dell'ugello
    p9_sonic = static_pressure_from_Mach(P9,1,k_gas);
    if p9_sonic>p0
        % Ugello in condizioni soniche
        M9 = 1;
        p9 = p9_sonic;
    else
        % Ugello in condizioni subsoniche
        p9 = p0;
        M9 = Mach_from_pressure(p9, P9, k_gas);
    end
    t9 = static_temperature_from_Mach(T9,M9,k_gas);
    a9 = sound_speed(t9, k_gas);
    v9 = a9 * M9;
    
    %% Post-processing
    
    Thrust_target = 70000; %N
    Specific_Thrust = (1+f)*v9 - v0 + (p9-p0)/(v0*d0);
    mf(OPR) = Thrust_target/Specific_Thrust;
    mf_fuel(OPR) = mf(OPR) *f;
    % TSFC = mf_fuel/Thrust_target; %kg/(N*s)
    TSFC(OPR) = mf_fuel(OPR)/(Thrust_target/1000); %kg/(kN*s);
end

subplot(1,3,1)
plot(1:25,mf,'k')
grid on, xlabel('OPR [-]'), ylabel('Portata d''aria ingerita [kg/s]')
subplot(1,3,2), grid on, legend(), xlabel('OPR [-]')
plot(1:25,mf_fuel,'g','DisplayName','Portata di carburante [kg/s]')
subplot(1,3,3), grid on, legend(), xlabel('OPR [-]')
plot(1:25,TSFC,'b','DisplayName','TSFC [kg/(kN*s)]')
