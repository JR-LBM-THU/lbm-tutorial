%% 模型应用：液滴撞击亲水与疏水壁面
clear;
clc;

script_directory = fileparts(mfilename('fullpath'));
core_directory = fullfile(script_directory,'..','改进的伪势模型');
wall_directory = fullfile(script_directory,'..','壁面接触角模型');
addpath(script_directory,core_directory,wall_directory);
data_directory = fullfile(script_directory,'data_plot','wall_impact');
if ~exist(data_directory,'dir')
    mkdir(data_directory);
end

constant;
nx = 160;
ny = 100;
radius = 20;
center = [80,60];
impact_velocity = 0.08;
reduced_temperature = 0.70;
epsilon_ms = 2.0;
C_sigma = 1.0;
beta_force = 3/2+3*epsilon_ms/4-C_sigma/2;
gamma_force = 3/4+3*epsilon_ms/8-3*C_sigma/4;
kinematic_viscosity = 0.05;
tau_nu = kinematic_viscosity/cs2+0.5;
relaxation_rates = [1;1.5;1.5;1;1.5;1;1.5; ...
    1/tau_nu;1/tau_nu];
Gw_values = [0.6,-0.3];
snapshot_times = [0,650,1000,1500,2200,3000];
maximum_step = snapshot_times(end);
theory = calculate_equilibrium_state( ...
    reduced_temperature,epsilon_ms);

for case_index = 1:numel(Gw_values)
    Gw = Gw_values(case_index);
    [rho,u,v,f] = initialize_falling_droplet( ...
        nx,ny,radius,center,impact_velocity, ...
        theory.rho_vapor,theory.rho_liquid, ...
        theory.x_profile,theory.rho_profile,w,e,cs2);
    initial_mass = sum(rho,'all');
    rho_snapshots = zeros(nx,ny,numel(snapshot_times));
    rho_snapshots(:,:,1) = rho;
    snapshot_index = 2;

    fprintf('\n壁面撞击：Gw=%+.2f\n',Gw);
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
        if snapshot_index<=numel(snapshot_times) ...
                &&step==snapshot_times(snapshot_index)
            rho_snapshots(:,:,snapshot_index) = rho;
            snapshot_index = snapshot_index+1;
        end
        if mod(step,200)==0
            fprintf('step=%4d\n',step);
        end
    end

    mass_drift = abs(sum(rho,'all')-initial_mass)/initial_mass;
    save(fullfile(data_directory,sprintf('Gw%+.2f.mat',Gw)), ...
        'rho_snapshots','snapshot_times','Gw','center', ...
        'impact_velocity','radius','reduced_temperature', ...
        'epsilon_ms','C_sigma','kinematic_viscosity', ...
        'mass_drift','-v7');
end

fprintf('\n亲水、疏水壁面撞击完成。\n');
