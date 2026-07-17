function [rho,u,v] = macroscopic_variables(f,e)
%MACROSCOPIC_VARIABLES 由分布函数计算密度和原始矩速度。

rho = squeeze(sum(f,1));
momentum_x = zeros(size(rho));
momentum_y = zeros(size(rho));

for k = 1:9
    distribution = squeeze(f(k,:,:));
    momentum_x = momentum_x+distribution*e(k,1);
    momentum_y = momentum_y+distribution*e(k,2);
end

u = momentum_x./rho;
v = momentum_y./rho;
end
