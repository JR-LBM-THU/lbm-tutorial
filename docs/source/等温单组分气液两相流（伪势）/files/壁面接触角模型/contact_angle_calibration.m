%% 改进壁面接触角模型：静态液滴标定
clear;
clc;

script_directory = fileparts(mfilename('fullpath'));
core_directory = fullfile(script_directory,'..','改进的伪势模型');
addpath(script_directory,core_directory);
data_directory = fullfile(script_directory,'data_plot','contact_angle');
if ~exist(data_directory,'dir')
    mkdir(data_directory);
end

constant;
nx = 100;
ny = 50;
radius = 25;
reduced_temperature = 0.7;
epsilon_ms = 2.0;
C_sigma = 1.0;
beta_force = 3/2+3*epsilon_ms/4-C_sigma/2;
gamma_force = 3/4+3*epsilon_ms/8-3*C_sigma/4;
maximum_step = 12000;
check_interval = 200;
convergence_tolerance = 1.0e-5;

% 默认只计算上下限和中性壁面；需要完整曲线时改为-0.2:0.05:0.2。
% 教材默认只计算两个端点和中性壁面；绘制完整标定曲线时可改为 -0.2:0.05:0.6。
Gw_values = [-0.3, -0.4, 0.6, 0.7];
theory = calculate_equilibrium_state( ...
    reduced_temperature,epsilon_ms);

for case_index = 1:numel(Gw_values)
    Gw = Gw_values(case_index);
    [rho,u,v,f] = initialize_sessile_droplet( ...
        nx,ny,radius,theory.rho_vapor,theory.rho_liquid, ...
        theory.x_profile,theory.rho_profile,w,e,cs2);
    initial_mass = sum(rho,'all');
    rho_previous = rho;

    fprintf('\n接触角：Gw=%+.2f\n',Gw);
    for step = 1:maximum_step
        [Fx,Fy] = improved_pseudopotential_force_wall( ...
            rho,reduced_temperature,beta_force,gamma_force, ...
            G,kappa,w,e,k_eos,gas_constant,attraction_a, ...
            covolume_b,acentric_factor,critical_temperature, ...
            cs2,Gw,theory.rho_vapor,theory.rho_liquid);
        f = collision_MRT(f,rho,u,v,Fx,Fy,M,Minv, ...
            relaxation_rates,cc);
        f = evolution_halfway_wall(f,e);
        [rho,u,v] = macroscopic_variables(f,e);

        if mod(step,check_interval)==0
            maximum_change = max(abs(rho(:)-rho_previous(:)));
            rho_previous = rho;
            fprintf('step=%5d, change=%.3e\n',step,maximum_change);
            if maximum_change<convergence_tolerance
                break;
            end
        end
    end

    mass_drift = abs(sum(rho,'all')-initial_mass)/initial_mass;
    steps = step;
    rho_vapor = theory.rho_vapor;
    rho_liquid = theory.rho_liquid;
    case_file = fullfile(data_directory,sprintf('Gw%+.2f.mat',Gw));
    save(case_file,'Gw','reduced_temperature','epsilon_ms', ...
        'C_sigma','beta_force','gamma_force','radius','rho', ...
        'rho_vapor','rho_liquid','steps','mass_drift','-v7');
end

fprintf('\n接触角标定完成，共保存%d个case。\n',numel(Gw_values));
