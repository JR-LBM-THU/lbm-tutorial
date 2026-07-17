function [rho,u,v,f] = initialize_falling_droplet( ...
    nx,ny,radius,center,impact_velocity,rho_vapor,rho_liquid, ...
    x_profile,rho_profile,w,e,cs2)
%INITIALIZE_FALLING_DROPLET 初始化向下运动的圆形液滴。

[x,y] = ndgrid(1:nx,1:ny);
profile_coordinate = radius-sqrt( ...
    (x-center(1)).^2+(y-center(2)).^2);
rho = interp1(x_profile,rho_profile,profile_coordinate,'linear');
rho(profile_coordinate<=x_profile(1)) = rho_vapor;
rho(profile_coordinate>=x_profile(end)) = rho_liquid;
liquid_fraction = min(max( ...
    (rho-rho_vapor)/(rho_liquid-rho_vapor),0),1);
u = zeros(nx,ny);
v = -impact_velocity*liquid_fraction;
f = initialize_distribution(rho,u,v,w,e,cs2);
end
