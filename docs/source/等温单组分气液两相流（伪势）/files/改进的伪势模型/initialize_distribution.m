function f = initialize_distribution(rho,u,v,w,e,cs2)
%INITIALIZE_DISTRIBUTION 用局部平衡态初始化D2Q9分布函数。

[nx,ny] = size(rho);
f = zeros(9,nx,ny);
for direction = 1:9
    equilibrium = feq_D2Q9(direction,rho,u,v,w,e,cs2);
    f(direction,:,:) = reshape(equilibrium,1,nx,ny);
end
end
