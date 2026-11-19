function t = static_temperature_from_Mach(T,M,k)
%STATIC_TEMPERATURE_FROM_MACH Calcola la temperatura statica da quella
%totale e dal Mach.
coeff = 1 + (k-1)/2 * M^2;
t = T / coeff;
end

