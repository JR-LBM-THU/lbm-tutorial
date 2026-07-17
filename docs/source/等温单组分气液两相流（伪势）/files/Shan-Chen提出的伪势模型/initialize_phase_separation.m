function [rho,u,v,f] = initialize_phase_separation( ...
    nx,ny,rho_c,random_seed,w,e,cs2)
%INITIALIZE_PHASE_SEPARATION 在临界密度附近加入固定随机扰动。

rng(random_seed,'twister');
rho = rho_c*(1+0.01*(2*rand(nx,ny)-1));
u = zeros(nx,ny);
v = zeros(nx,ny);
f = initialize_distribution(rho,u,v,w,e,cs2);
end
