function feq = feq_D2Q9(k,rho,u,v,w,e,cs2)
%FEQ_D2Q9 第k个方向的D2Q9二阶平衡分布函数。

velocity_square = u.^2+v.^2;
velocity_dot_e = u*e(k,1)+v*e(k,2);
feq = rho.*w(k).*(1+velocity_dot_e/cs2 ...
    +velocity_dot_e.^2/(2*cs2^2)-velocity_square/(2*cs2));
end
