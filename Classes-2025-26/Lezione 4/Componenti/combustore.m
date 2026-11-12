function [T2, P2, t2, p2, d2, M2, a2, v2, k2, f, mf2] = combustore(T2, P1, k1, H1, p_ratio, LHV, eta, M2, mf1)
%COMBUSTORE Calcolo delle grandezze in uscita dal combustore 
global R
% Calcolo delle grandezze totali
P2 = P1*p_ratio;
cp = heat_capacity_at_constant_pressure(k1);
H2 = cp*T2;
f = (H2 - H1)/ (LHV*eta - H1);

% calcolo delle grandezze statiche e cinetiche
p2 = static_pressure_from_Mach(P2,M2,k1);
t2 = static_temperature_from_Mach(T2,M2,k1);
a2 = sound_speed(t2, k1);
v2 = a2 * M2;
d2 = p2/(R*t2);
k2 = k1;
mf2 = mf1*(1+f);
end

