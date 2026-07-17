function f = collision_SRT(f,rho,u,v,Fx,Fy,tau,w,e,cs2)
%COLLISION_SRT 用平移平衡态速度的SC-SRT格式完成碰撞。

[nx,ny] = size(rho);
omega = 1/tau;
u_equilibrium = u+tau*Fx./rho;
v_equilibrium = v+tau*Fy./rho;

for k = 1:9
    equilibrium = feq_D2Q9( ...
        k,rho,u_equilibrium,v_equilibrium,w,e,cs2);
    distribution = squeeze(f(k,:,:));
    distribution = omega*equilibrium+(1-omega)*distribution;
    f(k,:,:) = reshape(distribution,1,nx,ny);
end
end
