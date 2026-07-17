function [Fx,Fy] = pseudopotential_force(rho,G,w_force,e)
%PSEUDOPOTENTIAL_FORCE 计算原始Shan-Chen伪势相互作用力。

psi = 1-exp(-rho);
Fx = zeros(size(rho));
Fy = zeros(size(rho));

for k = 2:9
    psi_neighbor = circshift(psi,-round(e(k,:)));
    Fx = Fx-G*w_force(k)*psi.*psi_neighbor*e(k,1);
    Fy = Fy-G*w_force(k)*psi.*psi_neighbor*e(k,2);
end
end
