function [rho_gas,rho_liquid] = measure_bulk_density(rho)
%MEASURE_BULK_DENSITY 从双平面界面的体相平台区读取共存密度。

nx = size(rho,1);
gas_width = round(0.1*nx);
liquid_left = round(0.4*nx);
liquid_right = round(0.6*nx);

gas = [rho(1:gas_width,:);rho(nx-gas_width+1:nx,:)];
liquid = rho(liquid_left:liquid_right,:);
rho_gas = median(gas(:));
rho_liquid = median(liquid(:));
end
