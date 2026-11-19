clear all
% close all
clc

%% Grandezze di input

% Dati del gas ideale - aria
global R
R = 287.05;
k_air = 1.4;
k_gas = 1.33;

% Dati di volo
p0 = 22628; % Pa
t0 = 216.7; % K 
M0 = 0.55;

% Parametri di intake
p_ratio_intake = 0.995;

% Parametri del compressore
filename = 'CompressorMap.txt';
N_Design = 1;
Beta_Design = 0.6;
N_cycle_design = 19535;
massflow_cycle_design = 139.4;
p_ratio_cycle_design = 25;
efficiency_cycle_design = 0.88;
[N_c, mf_func, pr_func, ef_func, surge] = Import_Compressor_Map(filename, N_Design, Beta_Design, ...
    massflow_cycle_design, p_ratio_cycle_design, efficiency_cycle_design);
N = 16000;

% Parametri del combustore
p_ratio_comb = 0.975;
LHV = 43.1e6; % J/kg
eta_comb = 0.999;

% Parametri della turbina
eta_mech = 0.995;

filename = 'TurbineMap.txt';
N_Design = 1;
Beta_Design = 0.5;
N_cycle_design_t = 8166;
massflow_cycle_design = 13.98;
p_ratio_cycle_design = 1/0.2465;
efficiency_cycle_design = 0.89;
[N_t, mf_func_t, pr_func_t, ef_func_t] = Import_Turbine_Map(filename, N_Design, Beta_Design, ...
    massflow_cycle_design, p_ratio_cycle_design, efficiency_cycle_design);

% Parametri dell'ugello
p_ratio_nozzle = 0.98;
A9 = 0.2051;

%% Free stream

% Calcolo grandezze totali al free stream
T0 = total_temperature_from_Mach(t0,M0,k_air);
P0 = total_pressure_from_Mach(p0,M0,k_air);
a0 = sound_speed(t0,k_air);
v0 = a0 * M0;
d0 = p0/(R*t0);

%% Intake

% Calcolo delle grandezze di intake
P2 = P0*p_ratio_intake;
T2 = T0;

%% Compressore

Beta_C = 0.6;
err_comp = 1;
while abs(err_comp)>1e-3
    % Parametri del compressore
    theta = T2/288.15;
    delta = P2/101325;
    Nc = N/sqrt(theta);
    Nc_ad = Nc/N_cycle_design;
    
    mfc = mf_func(Nc_ad, Beta_C);
    OPR = pr_func(Nc_ad, Beta_C);
    eta_comp = ef_func(Nc_ad, Beta_C);
    mf = mfc*delta/sqrt(theta);
    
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
    Power_C = dH_compr* mf;
    
    %% Combustore
    
    T4 = 1400;
    err_comb = 1;
    while abs(err_comb)>1e-5
        % Calcolo delle grandezze del combustore
        P4 = P3*p_ratio_comb;
        cp_gas = heat_capacity_at_constant_pressure(k_gas);
        H4 = cp_gas*T4;
        f = (H4 - H3)/ (LHV*eta_comb - H4);
        mf_fuel = mf*f;
        mf4 = mf + mf_fuel;
        
        %% Turbina
        err_turb = 1;
        Beta_T = 0.4;
        while abs(err_turb)>1e-5
            % Parametri della turbina
            theta = T4/288.15;
            delta = P4/101325;
            Nc = N/sqrt(theta);
            Nc_ad_t = Nc/N_cycle_design_t;
            mfc_t = mf_func_t(Nc_ad_t, Beta_T);
            PR = pr_func_t(Nc_ad_t, Beta_T);
            eta_turb = ef_func_t(Nc_ad_t, Beta_T);
            mf_t = mfc_t*delta/sqrt(theta);
            
            % Calcolo della grandezze della turbina
            P5 = P4 * (1/PR);
            TR_ise_turb = PR ^ ((k_gas-1)/k_gas);
            T5_ise = T4/TR_ise_turb;
            T5_t = (T5_ise - T4)*eta_turb + T4;
            
            Power_T = Power_C/eta_mech;
            dH_turb = Power_T/mf_t;
            T5 = T4 - dH_turb/cp_gas;
            
            err_turb = 1-T5_t/T5;
            Beta_T = Beta_T*(1-err_turb);
        end
        
        err_comb = 1-mf4/mf_t;
        T4 = T4*(1+err_comb);
    end
    %% Ugello
    
    % Calcolo delle grandezze dell'ugello
    T9 = T5;
    P9 = P5*p_ratio_nozzle;
    
    % Calcolo delle grandezze statiche dell'ugello
    p9_sonic = static_pressure_from_Mach(P9,1,k_gas);
    if p9_sonic>p0
        % ugello soffocato
        M9 = 1;
        p9 = p9_sonic;
    else
        % ugello non soffocato
        p9 = p0;
        M9 = mach_from_Pressure(P9, p9, k_gas);
    end
    t9 = static_temperature_from_Mach(T9, M9, k_gas);
    a9 = sound_speed(t9,k_gas);
    v9 = a9*M9;
    d9 = p9/(R*t9);
    mf9 = A9*d9*v9;
   
    err_comp = 1-(mf9/mf4);
    Beta_C = Beta_C*(1+err_comp);          
end

figure(1)
scatter(mfc,OPR,'b')

figure(2)
scatter(mfc_t*Nc_ad_t,PR,'b')
%% Post-processing

Thrust_target = 70000; %N
Specific_Thrust = (1+f)*v9 - v0 + (p9-p0)/(v0*d0);
mf = Thrust_target/Specific_Thrust;
mf_fuel = mf *f;

