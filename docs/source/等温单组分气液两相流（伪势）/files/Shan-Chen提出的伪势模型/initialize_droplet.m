function [rho,u,v,f,radial_distance] = initialize_droplet( ...
    nx,ny,radius,rho_gas,rho_liquid,w,e,cs2)
%INITIALIZE_DROPLET 在计算域中心初始化平滑圆形液滴。

interface_width = 4;
[x,y] = ndgrid(1:nx,1:ny);
radial_distance = sqrt( ...
    (x-(nx+1)/2).^2+(y-(ny+1)/2).^2);
liquid_fraction = 0.5*(1+tanh( ...
    (radius-radial_distance)/interface_width));

rho = rho_gas+(rho_liquid-rho_gas)*liquid_fraction;
u = zeros(nx,ny);
v = zeros(nx,ny);
f = initialize_distribution(rho,u,v,w,e,cs2);
end
