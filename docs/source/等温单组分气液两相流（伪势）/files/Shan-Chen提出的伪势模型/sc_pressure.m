function pressure = sc_pressure(rho,G,cs2,cc)
%SC_PRESSURE 原始伪势对应的体相状态方程。

psi = 1-exp(-rho);
pressure = rho*cs2+0.5*G*cc^2.*psi.^2;
end

