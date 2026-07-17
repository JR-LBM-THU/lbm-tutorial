function [rho_vapor,rho_liquid,p_bulk,residual] = ...
    maxwell_coexistence(reduced_temperature,k_eos,gas_constant, ...
    attraction_a,covolume_b,acentric_factor,critical_temperature)
%MAXWELL_COEXISTENCE 用Maxwell等面积条件求PR状态方程共存密度。

[spinodal_1,spinodal_2] = spinodal_densities( ...
    reduced_temperature,k_eos,gas_constant,attraction_a, ...
    covolume_b,acentric_factor,critical_temperature);
p_high = pressure(spinodal_1);
p_low = pressure(spinodal_2);
p_search_low = max(p_low,0);
margin = 1.0e-9*(p_high-p_search_low);

p_bulk = fzero(@area_residual, ...
    [p_search_low+margin,p_high-margin]);
[rho_vapor,rho_liquid] = outer_roots(p_bulk);
pressure_error = abs(pressure(rho_liquid)-pressure(rho_vapor));
residual = max(pressure_error,abs(area_residual(p_bulk)));

    function value = pressure(rho)
        value = peng_robinson_pressure( ...
            rho,reduced_temperature,k_eos,gas_constant, ...
            attraction_a,covolume_b,acentric_factor, ...
            critical_temperature);
    end

    function [rho_gas,rho_liq] = outer_roots(trial_pressure)
        equation = @(rho) pressure(rho)-trial_pressure;
        rho_gas = fzero(equation,[1.0e-10,spinodal_1]);
        rho_liq = fzero(equation, ...
            [spinodal_2,0.999/covolume_b]);
    end

    function area = area_residual(trial_pressure)
        [rho_gas,rho_liq] = outer_roots(trial_pressure);
        integrand = @(rho) ...
            (pressure(rho)-trial_pressure)./rho.^2;
        area = integral(integrand,rho_gas,rho_liq, ...
            'AbsTol',1.0e-12,'RelTol',1.0e-11);
    end
end
