function [psi,psi_derivative,pressure] = pseudopotential( ...
    rho,reduced_temperature,k_eos,gas_constant,attraction_a, ...
    covolume_b,acentric_factor,critical_temperature,cs2,G)
%PSEUDOPOTENTIAL 由Peng-Robinson状态方程计算平方根伪势。

[pressure,pressure_derivative] = peng_robinson_pressure( ...
    rho,reduced_temperature,k_eos,gas_constant,attraction_a, ...
    covolume_b,acentric_factor,critical_temperature);
psi = sqrt(2*(pressure-rho*cs2)/G);

if nargout > 1
    psi_derivative = (pressure_derivative-cs2)./(G*psi);
end
end
