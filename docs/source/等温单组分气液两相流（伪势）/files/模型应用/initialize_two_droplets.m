function [rho,u,v,f] = initialize_two_droplets( ...
    nx,ny,radius,centers,velocities,rho_vapor,rho_liquid, ...
    x_profile,rho_profile,w,e,cs2)
%INITIALIZE_TWO_DROPLETS 初始化两个具有独立平移速度的圆形液滴。

[x,y] = ndgrid(1:nx,1:ny);
profile_1 = radius-sqrt( ...
    (x-centers(1,1)).^2+(y-centers(1,2)).^2);
profile_2 = radius-sqrt( ...
    (x-centers(2,1)).^2+(y-centers(2,2)).^2);
rho_1 = profile_density(profile_1);
rho_2 = profile_density(profile_2);
rho = profile_density(max(profile_1,profile_2));
fraction_1 = min(max((rho_1-rho_vapor)/(rho_liquid-rho_vapor),0),1);
fraction_2 = min(max((rho_2-rho_vapor)/(rho_liquid-rho_vapor),0),1);
u = velocities(1,1)*fraction_1+velocities(2,1)*fraction_2;
v = velocities(1,2)*fraction_1+velocities(2,2)*fraction_2;
f = initialize_distribution(rho,u,v,w,e,cs2);

    function density = profile_density(coordinate)
        density = interp1(x_profile,rho_profile,coordinate,'linear');
        density(coordinate<=x_profile(1)) = rho_vapor;
        density(coordinate>=x_profile(end)) = rho_liquid;
    end
end
