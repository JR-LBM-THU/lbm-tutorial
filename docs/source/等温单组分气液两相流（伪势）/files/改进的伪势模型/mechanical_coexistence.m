function [rho_vapor,rho_liquid,p_normal,residual] = ...
    mechanical_coexistence(reduced_temperature,epsilon_ms, ...
    k_eos,gas_constant,attraction_a,covolume_b, ...
    acentric_factor,critical_temperature,cs2,G)
%MECHANICAL_COEXISTENCE 用机械稳定性条件求改进模型共存密度。

[spinodal_1,spinodal_2] = spinodal_densities( ...
    reduced_temperature,k_eos,gas_constant,attraction_a, ...
    covolume_b,acentric_factor,critical_temperature);
p_high = pressure(spinodal_1);
p_low = pressure(spinodal_2);
p_search_low = max(p_low,0);
margin = 1.0e-9*(p_high-p_search_low);

p_normal = fzero(@stability_residual, ...
    [p_search_low+margin,p_high-margin]);
[rho_vapor,rho_liquid] = outer_roots(p_normal);
pressure_error = abs(pressure(rho_liquid)-pressure(rho_vapor));
residual = max(pressure_error,abs(stability_residual(p_normal)));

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

    function value = stability_residual(trial_pressure)
        [rho_gas,rho_liq] = outer_roots(trial_pressure);
        integrand = @(rho) stability_integrand(rho,trial_pressure);
        value = integral(integrand,rho_gas,rho_liq, ...
            'AbsTol',1.0e-12,'RelTol',1.0e-10);
    end

    function value = stability_integrand(rho,trial_pressure)
        [psi,psi_derivative,p_eos] = pseudopotential( ...
            rho,reduced_temperature,k_eos,gas_constant, ...
            attraction_a,covolume_b,acentric_factor, ...
            critical_temperature,cs2,G);
        value = (trial_pressure-p_eos) ...
            .*psi_derivative./psi.^(1+epsilon_ms);
    end
end
