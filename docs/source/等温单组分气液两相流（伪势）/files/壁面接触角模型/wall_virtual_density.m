function [rho_bottom,rho_top] = wall_virtual_density( ...
    rho,Gw,rho_vapor,rho_liquid,w)
%WALL_VIRTUAL_DENSITY 计算上下固体节点的界面选择性虚拟密度。

weight_sum = w(3)+w(6)+w(7);
rho_bottom_average = (w(3)*rho(:,1) ...
    +w(6)*circshift(rho(:,1),-1) ...
    +w(7)*circshift(rho(:,1),1))/weight_sum;
rho_top_average = (w(5)*rho(:,end) ...
    +w(8)*circshift(rho(:,end),1) ...
    +w(9)*circshift(rho(:,end),-1))/weight_sum;

rho_minimum = 0.1*rho_liquid+0.9*rho_vapor;
rho_maximum = 0.9*rho_liquid+0.1*rho_vapor;
rho_bottom = apply_wetting(rho_bottom_average);
rho_top = apply_wetting(rho_top_average);

    function rho_wall = apply_wetting(rho_average)
        rho_wall = rho_average;
        interface = rho_average>rho_minimum ...
            &rho_average<rho_maximum;
        if Gw>0
            rho_wall(interface) = min( ...
                (1+Gw)*rho_average(interface),rho_liquid);
        elseif Gw<0
            % Tex负支的减号与单调润湿关系矛盾；这里采用符号自洽的+3Gw。
            rho_wall(interface) = max( ...
                rho_average(interface)+3*Gw,rho_vapor);
        end
    end
end
