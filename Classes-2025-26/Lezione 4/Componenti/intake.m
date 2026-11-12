function [T2, P2, t2, p2, d2, M2, a2, v2, k2, mf2] = intake(T1, P1, k1, p_ratio, M2, mf1)
%INTAKE Calcolo delle grandezze in uscita dall'intake
global R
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

