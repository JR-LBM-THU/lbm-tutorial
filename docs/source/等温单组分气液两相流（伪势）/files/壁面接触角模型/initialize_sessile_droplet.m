function [rho,u,v,f] = initialize_sessile_droplet( ...
    nx,ny,radius,rho_vapor,rho_liquid,x_profile,rho_profile,w,e,cs2)
%INITIALIZE_SESSILE_DROPLET 在y=0.5半格壁面上初始化同质量半圆液滴。

[x,y] = ndgrid(1:nx,1:ny);
x_center = (nx+1)/2;
wall_y = 0.5;
distance = sqrt((x-x_center).^2+(y-wall_y).^2);
profile_coordinate = radius-distance;
rho = interp1(x_profile,rho_profile,profile_coordinate,'linear');
rho(profile_coordinate<=x_profile(1)) = rho_vapor;
rho(profile_coordinate>=x_profile(end)) = rho_liquid;
u = zeros(nx,ny);
v = zeros(nx,ny);
f = initialize_distribution(rho,u,v,w,e,cs2);
end
