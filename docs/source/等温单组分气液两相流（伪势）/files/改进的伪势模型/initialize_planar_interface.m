function [rho,u,v,f] = initialize_planar_interface( ...
    nx,ny,rho_vapor,rho_liquid,x_profile,rho_profile,w,e,cs2)
%INITIALIZE_PLANAR_INTERFACE 用理论剖面初始化液-气-液双平面界面。

x = (1:nx)';
rising_1 = interface_value(x-nx/4);
rising_2 = interface_value(x-3*nx/4);
rho_line = rho_vapor+(rising_1-rho_vapor) ...
    -(rising_2-rho_vapor);

rho = repmat(rho_line,1,ny);
u = zeros(nx,ny);
v = zeros(nx,ny);
f = initialize_distribution(rho,u,v,w,e,cs2);

    function value = interface_value(coordinate)
        value = interp1(x_profile,rho_profile,coordinate,'linear');
        value(coordinate<=x_profile(1)) = rho_vapor;
        value(coordinate>=x_profile(end)) = rho_liquid;
    end
end
