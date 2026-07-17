function [rho_gas,rho_liquid,p_bulk,residual] = maxwell_coexistence(G,cs2,cc)
%MAXWELL_COEXISTENCE 用Maxwell等面积条件求原始SC状态方程的共存密度。

spinodal_term = -cs2/(G*cc^2);
root_term = sqrt(1-4*spinodal_term);
turning_1 = -log((1+root_term)/2);
turning_2 = -log((1-root_term)/2);

p_high = sc_pressure(turning_1,G,cs2,cc);
p_low = sc_pressure(turning_2,G,cs2,cc);
p_search_low = max(p_low,0);
margin = 1.0e-7*(p_high-p_search_low);

p_bulk = fzero(@(p) equal_area_residual( ...
    p,G,cs2,cc,turning_1,turning_2), ...
    [p_search_low+margin,p_high-margin]);
[rho_gas,rho_liquid] = outer_roots( ...
    p_bulk,G,cs2,cc,turning_1,turning_2);

pressure_error = abs(sc_pressure(rho_liquid,G,cs2,cc) ...
    -sc_pressure(rho_gas,G,cs2,cc));
area_error = abs(equal_area_residual( ...
    p_bulk,G,cs2,cc,turning_1,turning_2));
residual = max(pressure_error,area_error);
end

function area = equal_area_residual( ...
    p_bulk,G,cs2,cc,turning_1,turning_2)
[rho_gas,rho_liquid] = outer_roots( ...
    p_bulk,G,cs2,cc,turning_1,turning_2);
integrand = @(rho) (sc_pressure(rho,G,cs2,cc)-p_bulk)./rho.^2;
area = integral(integrand,rho_gas,rho_liquid, ...
    'AbsTol',1.0e-13,'RelTol',1.0e-12);
end

function [rho_gas,rho_liquid] = outer_roots( ...
    p_bulk,G,cs2,cc,turning_1,turning_2)
equation = @(rho) sc_pressure(rho,G,cs2,cc)-p_bulk;
rho_gas = fzero(equation,[1.0e-12,turning_1]);
rho_liquid = fzero(equation,[turning_2,8]);
end
