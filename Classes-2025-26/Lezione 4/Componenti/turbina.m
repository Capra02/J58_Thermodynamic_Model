function [T2, P2, t2, p2, d2, M2, a2, v2, k2, mf2] = turbina(T1, P1, k1, Power, eta_mech, eta_turb, M2, mf1)
%TURBINA Calcolo delle grandezze in uscita dalla turbina 
global R
% Calcolo della grandezze della turbina
dH = Power/mf1;
dH_turb = dH/eta_mech;
cp = heat_capacity_at_constant_pressure(k1);
T2 = T1 - dH_turb/cp;
T2_ise = (T2 - T1)/eta_turb + T1;
TR_ise_turb = T2_ise/T1;
PR_turb = TR_ise_turb ^ (k1/(k1-1));
P2 = P1 * PR_turb;

% calcolo delle grandezze statiche e cinetiche
p2 = static_pressure_from_Mach(P2,M2,k1);
t2 = static_temperature_from_Mach(T2,M2,k1);
a2 = sound_speed(t2, k1);
v2 = a2 * M2;
d2 = p2/(R*t2);
k2 = k1;
mf2 = mf1;
end

