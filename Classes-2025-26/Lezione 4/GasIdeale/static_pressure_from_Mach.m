function p = static_pressure_from_Mach(P,M,k)
%STATIC_PRESSURE_FROM_MACH Calcola la pressione statica da quella totale e
%dal Mach.
coeff = 1 + (k-1)/2 * M^2;
esponente = k/(k-1);
p = P / coeff^esponente;
end

