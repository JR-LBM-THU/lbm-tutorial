function [rho,u,v,f,radial_distance] = initialize_droplet( ...
    nx,ny,radius,rho_vapor,rho_liquid,x_profile,rho_profile,w,e,cs2)
%INITIALIZE_DROPLET 用平面界面理论剖面初始化圆形液滴。

[x,y] = ndgrid(1:nx,1:ny);
radial_distance = sqrt( ...
    (x-(nx+1)/2).^2+(y-(ny+1)/2).^2);
profile_coordinate = radius-radial_distance;
rho = interp1(x_profile,rho_profile,profile_coordinate,'linear');
rho(profile_coordinate<=x_profile(1)) = rho_vapor;
rho(profile_coordinate>=x_profile(end)) = rho_liquid;
u = zeros(nx,ny);
v = zeros(nx,ny);
f = initialize_distribution(rho,u,v,w,e,cs2);
end
