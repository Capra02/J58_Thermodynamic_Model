function [T2, P2, t2, p2, d2, M2, a2, v2, k2, mf2] = nozzle(T1, P1, k1, p_ratio, p0, mf1)
%NOZZLE Calcolo delle grandezze in uscita dall'ugello
global R
% Calcolo delle grandezze totali
T2 = T1;
P2 = P1*p_ratio;

% Calcolo delle grandezze statiche dell'ugello
p2_sonic = static_pressure_from_Mach(P2,1,k1);
if p2_sonic>p0
    % Ugello in condizioni soniche
    M2 = 1;
    p2 = p2_sonic;
else
    % Ugello in condizioni subsoniche
    p2 = p0;
    M2 = Mach_from_pressure(p2, P2, k1);
end
t2 = static_temperature_from_Mach(T2,M2,k1);
a2 = sound_speed(t2, k1);
v2 = a2 * M2;
d2 = p2/(R*t2);
k2 = k1;
mf2 = mf1;
end

