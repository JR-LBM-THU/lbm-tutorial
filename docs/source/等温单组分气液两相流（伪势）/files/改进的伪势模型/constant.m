% D2Q9格子、Peng-Robinson状态方程与正交MRT常量
cc = 1;
cs2 = cc^2/3;

% 离散速度顺序：静止、东、北、西、南、东北、西北、西南、东南
e = [ 0  0;
      1  0;
      0  1;
     -1  0;
      0 -1;
      1  1;
     -1  1;
     -1 -1;
      1 -1]*cc;

w = [4/9;1/9;1/9;1/9;1/9;1/36;1/36;1/36;1/36];

% D2Q9正交矩变换矩阵
M = [ 1  1  1  1  1  1  1  1  1;
     -4 -1 -1 -1 -1  2  2  2  2;
      4 -2 -2 -2 -2  1  1  1  1;
      0  1  0 -1  0  1 -1 -1  1;
      0 -2  0  2  0  1 -1 -1  1;
      0  0  1  0 -1  1  1 -1 -1;
      0  0 -2  0  2  1  1 -1 -1;
      0  1 -1  1 -1  0  0  0  0;
      0  0  0  0  0  1 -1  1 -1];
Minv = inv(M);

% Peng-Robinson状态方程参数
gas_constant = 1;
attraction_a = 2/49;
covolume_b = 2/21;
acentric_factor = 0.344;
critical_temperature = 0.0778/0.45724 ...
    *attraction_a/(covolume_b*gas_constant);

% 改进伪势模型参数
G = -1;
k_eos = 0.25;
kappa = G/6;
kinematic_viscosity = 0.1;
tau_nu = kinematic_viscosity/cs2+0.5;
relaxation_rates = [1;1.5;1.5;1;1.5;1;1.5; ...
    1/tau_nu;1/tau_nu];
