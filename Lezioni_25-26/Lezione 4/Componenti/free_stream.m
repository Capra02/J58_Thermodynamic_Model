function [T, P, t, p, d, M, a, v, k] = free_stream(t, p, M, k)
%FREE_STREAM Calcolo grandezze al free stream
global R
T = total_temperature_from_Mach(t,M,k);
P = total_pressure_from_Mach(p,M,k);
a = sound_speed(t,k);
v = a * M;
d = p/(R*t);
end

