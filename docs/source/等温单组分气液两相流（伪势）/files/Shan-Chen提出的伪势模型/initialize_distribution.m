function f = initialize_distribution(rho,u,v,w,e,cs2)
%INITIALIZE_DISTRIBUTION 用平衡分布函数初始化D2Q9分布函数。

[nx,ny] = size(rho);
f = zeros(9,nx,ny);
for k = 1:9
    equilibrium = feq_D2Q9(k,rho,u,v,w,e,cs2);
    f(k,:,:) = reshape(equilibrium,1,nx,ny);
end
end
