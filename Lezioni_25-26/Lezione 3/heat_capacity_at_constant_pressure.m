function cp = heat_capacity_at_constant_pressure(k)
%HEAT_CAPACITY_AT_CONSTANT_PRESSURE Calcolo del capacità termica a
%pressione costante
global R
cp = R*k/(k-1);
end

