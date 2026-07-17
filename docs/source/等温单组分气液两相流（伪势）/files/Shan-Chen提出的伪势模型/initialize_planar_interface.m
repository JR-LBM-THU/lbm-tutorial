function [rho,u,v,f] = initialize_planar_interface( ...
    nx,ny,rho_gas,rho_liquid,w,e,cs2)
%INITIALIZE_PLANAR_INTERFACE 初始化沿x方向的液-气-液双平面界面。

interface_width = 4;
x = (1:nx)';
liquid_fraction = 0.5*( ...
    tanh((x-nx/4)/interface_width) ...
    -tanh((x-3*nx/4)/interface_width));
rho_line = rho_gas+(rho_liquid-rho_gas)*liquid_fraction;

rho = repmat(rho_line,1,ny);
u = zeros(nx,ny);
v = zeros(nx,ny);
f = initialize_distribution(rho,u,v,w,e,cs2);
end
