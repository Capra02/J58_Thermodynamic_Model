function T = total_temperature_from_Mach(t,M,k)
%TOTAL_TEMPERATURE_FROM_MACH Calcola la temperatura totale da quella
%statica e dal Mach.
coeff = 1 + (k-1)/2 * M^2;
T = t * coeff;
end

