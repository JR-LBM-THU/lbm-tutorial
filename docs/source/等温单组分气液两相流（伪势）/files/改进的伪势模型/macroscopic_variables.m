function [rho,u,v] = macroscopic_variables(f,e)
%MACROSCOPIC_VARIABLES 计算密度和不含半步力修正的原始矩速度。

rho = squeeze(sum(f,1));
momentum_x = zeros(size(rho));
momentum_y = zeros(size(rho));

for direction = 1:9
    distribution = squeeze(f(direction,:,:));
    momentum_x = momentum_x+distribution*e(direction,1);
    momentum_y = momentum_y+distribution*e(direction,2);
end

u = momentum_x./rho;
v = momentum_y./rho;
end
