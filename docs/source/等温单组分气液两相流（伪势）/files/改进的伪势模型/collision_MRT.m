function f = collision_MRT( ...
    f,rho,u,v,Fx,Fy,M,Minv,relaxation_rates,cc)
%COLLISION_MRT 使用D2Q9正交MRT和Guo型矩空间力项完成碰撞。

[nx,ny] = size(rho);
point_number = nx*ny;
moment = M*reshape(f,9,point_number);
rho_row = reshape(rho,1,point_number);

% u和v是原始矩速度，平衡矩与力矩使用半步力修正后的物理速度。
u_row = reshape(u+Fx./(2*rho),1,point_number);
v_row = reshape(v+Fy./(2*rho),1,point_number);
Fx_row = reshape(Fx,1,point_number);
Fy_row = reshape(Fy,1,point_number);

velocity_square = u_row.^2+v_row.^2;
equilibrium_moment = zeros(9,point_number);
equilibrium_moment(1,:) = rho_row;
equilibrium_moment(2,:) = ...
    (-2+3*velocity_square/cc^2).*rho_row;
equilibrium_moment(3,:) = ...
    (1-3*velocity_square/cc^2).*rho_row;
equilibrium_moment(4,:) = rho_row.*u_row/cc;
equilibrium_moment(5,:) = -rho_row.*u_row/cc;
equilibrium_moment(6,:) = rho_row.*v_row/cc;
equilibrium_moment(7,:) = -rho_row.*v_row/cc;
equilibrium_moment(8,:) = ...
    rho_row.*(u_row.^2-v_row.^2)/cc^2;
equilibrium_moment(9,:) = rho_row.*u_row.*v_row/cc^2;

velocity_force = u_row.*Fx_row+v_row.*Fy_row;
force_moment = zeros(9,point_number);
force_moment(2,:) = 6*velocity_force/cc^2;
force_moment(3,:) = -6*velocity_force/cc^2;
force_moment(4,:) = Fx_row/cc;
force_moment(5,:) = -Fx_row/cc;
force_moment(6,:) = Fy_row/cc;
force_moment(7,:) = -Fy_row/cc;
force_moment(8,:) = ...
    2*(Fx_row.*u_row-Fy_row.*v_row)/cc^2;
force_moment(9,:) = ...
    (Fx_row.*v_row+Fy_row.*u_row)/cc^2;

moment = moment-relaxation_rates.*(moment-equilibrium_moment) ...
    +(1-relaxation_rates/2).*force_moment;
f = reshape(Minv*moment,9,nx,ny);
end
