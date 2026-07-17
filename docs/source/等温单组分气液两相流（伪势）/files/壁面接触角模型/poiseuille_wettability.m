%% 改进壁面接触角模型：不同润湿参数下的泊肃叶流动
clear;
clc;

script_directory = fileparts(mfilename('fullpath'));
core_directory = fullfile(script_directory,'..','改进的伪势模型');
addpath(script_directory,core_directory);
data_directory = fullfile(script_directory,'data_plot','poiseuille');
if ~exist(data_directory,'dir')
    mkdir(data_directory);
end

constant;
nx = 100;
ny = 50;
reduced_temperature = 0.80;
epsilon_ms = 2.0;
C_sigma = 1.0;
beta_force = 3/2+3*epsilon_ms/4-C_sigma/2;
gamma_force = 3/4+3*epsilon_ms/8-3*C_sigma/4;
body_acceleration = 1.0e-6;
Gw_values = [-0.5,0,0.5];
maximum_step = 50000;
check_interval = 500;
convergence_tolerance = 1.0e-10;
theory = calculate_equilibrium_state( ...
    reduced_temperature,epsilon_ms);

for case_index = 1:numel(Gw_values)
    Gw = Gw_values(case_index);
    rho = theory.rho_vapor*ones(nx,ny);
    u = zeros(nx,ny);
    v = zeros(nx,ny);
    f = initialize_distribution(rho,u,v,w,e,cs2);
    initial_mass = sum(rho,'all');
    physical_u_previous = zeros(nx,ny);

    fprintf('\n泊肃叶流动：Gw=%+.2f\n',Gw);
    for step = 1:maximum_step
        [Fx,Fy] = improved_pseudopotential_force_wall( ...
            rho,reduced_temperature,beta_force,gamma_force, ...
            G,kappa,w,e,k_eos,gas_constant,attraction_a, ...
            covolume_b,acentric_factor,critical_temperature, ...
            cs2,Gw,theory.rho_vapor,theory.rho_liquid);
        Fx = Fx+rho*body_acceleration;
        f = collision_MRT(f,rho,u,v,Fx,Fy,M,Minv, ...
            relaxation_rates,cc);
        f = evolution_halfway_wall(f,e);
        [rho,u,v] = macroscopic_variables(f,e);

        if mod(step,check_interval)==0
            physical_u = u+Fx./(2*rho);
            velocity_change = max(abs( ...
                physical_u(:)-physical_u_previous(:))) ...
                /max(abs(physical_u(:)));
            physical_u_previous = physical_u;
            fprintf('step=%5d, change=%.3e\n',step,velocity_change);
            if velocity_change<convergence_tolerance
                break;
            end
        end
    end

    [Fx,Fy] = improved_pseudopotential_force_wall( ...
        rho,reduced_temperature,beta_force,gamma_force, ...
        G,kappa,w,e,k_eos,gas_constant,attraction_a, ...
        covolume_b,acentric_factor,critical_temperature, ...
        cs2,Gw,theory.rho_vapor,theory.rho_liquid);
    Fx = Fx+rho*body_acceleration;
    physical_u = u+Fx./(2*rho);
    physical_v = v+Fy./(2*rho);
    mass_drift = abs(sum(rho,'all')-initial_mass)/initial_mass;
    steps = step;
    rho_vapor = theory.rho_vapor;
    rho_liquid = theory.rho_liquid;
    case_file = fullfile(data_directory,sprintf('Gw%+.2f.mat',Gw));
    save(case_file,'Gw','reduced_temperature','epsilon_ms', ...
        'C_sigma','kinematic_viscosity','body_acceleration', ...
        'rho','physical_u', ...
        'physical_v','rho_vapor','rho_liquid','steps', ...
        'mass_drift','-v7');
end

fprintf('\n泊肃叶流动完成，共保存%d个case。\n',numel(Gw_values));
