function [rho_vapor,rho_liquid] = measure_bulk_density(rho)
%MEASURE_BULK_DENSITY 从双平面界面的体相平台读取共存密度。

nx = size(rho,1);
vapor_width = round(0.1*nx);
liquid_left = round(0.4*nx);
liquid_right = round(0.6*nx);

vapor = [rho(1:vapor_width,:); ...
    rho(nx-vapor_width+1:nx,:)];
liquid = rho(liquid_left:liquid_right,:);
rho_vapor = median(vapor(:));
rho_liquid = median(liquid(:));
end
