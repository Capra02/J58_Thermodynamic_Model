function P = total_pressure_from_Mach(p,M,k)
%TOTAL_PRESSURE_FROM_MACH Calcola la pressione totale da quella statica e
%dal Mach.
coeff = 1 + (k-1)/2 * M^2;
esponente = k/(k-1);
P = p * coeff^esponente;
end

