function [T6, P6, t6, p6, d6, M6, a6, v6, k6, mf6] = ...
    mixer(T1, P1, k1, mf1, T3, P3, k3, mf3, p_ratio_hot, p_ratio_cold)
%INTAKE Calcolo delle grandezze in uscita dall'intake
global R

% Calcolo delle grandezze totali - lato caldo in ingresso al mixer
T2 = T1;
P2 = P1*p_ratio_hot;
mf2 = mf1;
k2 = k1;

% Calcolo delle grandezze totali - lato freddo in ingresso al mixer
T4 = T3;
P4 = P3*p_ratio_cold;
mf4 = mf3;
k4 = k3;

% Calcolo delle grandezze totali in uscita al mixer
mf5 = mf2 + mf4;
T5 = (mf2*T2 + mf4*T4)/mf5;
k5 = (mf2*k2 + mf4*k4)/mf5;
p5 = p4;

toll=1;
while toll>1e-4
    M2 = Mach_from_pressure(p5,P2,k2);
    M4 = Mach_from_pressure(p5,P4,k4);
    
    t2 = static_temperature_from_Mach(T2,M2,k2);
    t4 = static_temperature_from_Mach(T4,M4,k4);
    t5 = static_temperature_from_Mach(T5,M5,k5);
    
    v2 = M2 * sound_speed(t2, k2);
    v4 = M4 * sound_speed(t4, k4);
    v5 = M5 * sound_speed(t5, k5);
    
    d2 = p2/(R*t2);
    d4 = p4/(R*t4);
    d5 = p5/(R*t5);
    
    A2 = mf2/(d2*v2);
    A4 = mf4/(d4*v4);
    A5 = A2 + A5;
    
    I2 = mf2*v2 + p2*A2
    I4 = mf4*v4 + p4*v4;
    I5 = I2 + I4;
    
    p6_new = (I5 - mf5*v5)/A5;
    toll = (p6_new/p6-1);
    p6 = p6_new;
end

% Calcolo delle grandezze totali
P2 = P1*p_ratio;
T2 = T1;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% DA AGGIORNARE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% calcolo delle grandezze statiche e cinetiche
p2 = static_pressure_from_Mach(P2,M2,k1);
t2 = static_temperature_from_Mach(T2,M2,k1);
a2 = sound_speed(t2, k1);
v2 = a2 * M2;
d2 = p2/(R*t2);
k2 = k1;
mf2 = mf1;
end

