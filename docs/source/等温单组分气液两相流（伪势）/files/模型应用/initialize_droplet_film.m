function [rho,u,v,f] = initialize_droplet_film( ...
    nx,ny,radius,center,film_thickness,impact_velocity, ...
    rho_vapor,rho_liquid,x_profile,rho_profile,w,e,cs2)
%INITIALIZE_DROPLET_FILM 初始化静止液膜及其上方的下落液滴。

[x,y] = ndgrid(1:nx,1:ny);
droplet_coordinate = radius-sqrt( ...
    (x-center(1)).^2+(y-center(2)).^2);
film_coordinate = film_thickness+0.5-y;
profile_coordinate = max(droplet_coordinate,film_coordinate);
rho = interp1(x_profile,rho_profile,profile_coordinate,'linear');
rho(profile_coordinate<=x_profile(1)) = rho_vapor;
rho(profile_coordinate>=x_profile(end)) = rho_liquid;

rho_droplet = interp1( ...
    x_profile,rho_profile,droplet_coordinate,'linear');
rho_droplet(droplet_coordinate<=x_profile(1)) = rho_vapor;
rho_droplet(droplet_coordinate>=x_profile(end)) = rho_liquid;
droplet_fraction = min(max( ...
    (rho_droplet-rho_vapor)/(rho_liquid-rho_vapor),0),1);
u = zeros(nx,ny);
v = -impact_velocity*droplet_fraction;
f = initialize_distribution(rho,u,v,w,e,cs2);
end
