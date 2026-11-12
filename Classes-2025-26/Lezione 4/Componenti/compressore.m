function [T2, P2, t2, p2, d2, M2, a2, v2, k2, H2, Power, mf2] = compressore(T1, P1, k1, OPR, eta_comp, M2, mf1)
%COMPRESSORE Calcolo delle grandezze in uscita dal compressore 
global R
% Calcolo delle grandezze totali
P2 = OPR*P1;
TR_compr = OPR ^ ((k1-1)/k1);
T2_ise = TR_compr*T1;
T2 = (T2_ise-T1)/eta_comp + T1;

% Calcolo del salto entalpico del compressore
cp = heat_capacity_at_constant_pressure(k1);
H1 = cp*T1;
H2 = cp*T2;
dH=H2-H1;
Power = dH*mf1;

p2 = static_pressure_from_Mach(P2,M2,k1);
t2 = static_temperature_from_Mach(T2,M2,k1);
a2 = sound_speed(t2, k1);
v2 = a2 * M2;
d2 = p2/(R*t2);

mf2 = mf1;
k2 = k1;
end

