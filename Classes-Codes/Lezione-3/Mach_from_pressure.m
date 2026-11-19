function M = Mach_from_pressure(p,P,k)
%MACH_FROM_PRESSURE Calcola il Mach dalla pressione statica e totale.
esponente = k/(k-1);
coeff = (P/p)^(1/esponente);
M = sqrt((coeff-1)*2/(k-1));
end

