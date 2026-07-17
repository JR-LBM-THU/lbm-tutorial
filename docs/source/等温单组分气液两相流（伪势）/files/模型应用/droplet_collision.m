%% 模型应用：两个等径液滴的正碰和偏心碰撞
clear;
clc;

script_directory = fileparts(mfilename('fullpath'));
core_directory = fullfile(script_directory,'..','改进的伪势模型');
addpath(script_directory,core_directory);
data_directory = fullfile( ...
    script_directory,'data_plot','droplet_collision');
if ~exist(data_directory,'dir')
    mkdir(data_directory);
end

constant;
nx = 200;
ny = 200;
radius = 20;
reduced_temperature = 0.70;
epsilon_ms = 2.0;
C_sigma = 1.0;
beta_force = 3/2+3*epsilon_ms/4-C_sigma/2;
gamma_force = 3/4+3*epsilon_ms/8-3*C_sigma/4;
kinematic_viscosity = 0.05;
tau_nu = kinematic_viscosity/cs2+0.5;
relaxation_rates = [1;1.5;1.5;1;1.5;1;1.5; ...
    1/tau_nu;1/tau_nu];
snapshot_times = [0,600,900,2200,3000,4000];
maximum_step = snapshot_times(end);
theory = calculate_equilibrium_state( ...
    reduced_temperature,epsilon_ms);

case_names = {'head_on','off_center'};
center_sets = cat(3,[50,80;150,80],[50,65;150,95]);
velocities = [0.06,0;-0.06,0];

for case_index = 1:numel(case_names)
    centers = center_sets(:,:,case_index);
    [rho,u,v,f] = initialize_two_droplets( ...
        nx,ny,radius,centers,velocities, ...
        theory.rho_vapor,theory.rho_liquid, ...
        theory.x_profile,theory.rho_profile,w,e,cs2);
    initial_mass = sum(rho,'all');
    rho_snapshots = zeros(nx,ny,numel(snapshot_times));
    rho_snapshots(:,:,1) = rho;
    snapshot_index = 2;

    fprintf('\n液滴碰撞：%s\n',case_names{case_index});
    for step = 1:maximum_step
        [Fx,Fy] = improved_pseudopotential_force( ...
            rho,reduced_temperature,beta_force,gamma_force, ...
            G,kappa,w,e,k_eos,gas_constant,attraction_a, ...
            covolume_b,acentric_factor,critical_temperature,cs2);
        f = collision_MRT(f,rho,u,v,Fx,Fy,M,Minv, ...
            relaxation_rates,cc);
        f = evolution(f,e);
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
    save(fullfile(data_directory,[case_names{case_index},'.mat']), ...
        'rho_snapshots','snapshot_times','centers','velocities', ...
        'radius','reduced_temperature','epsilon_ms','C_sigma', ...
        'kinematic_viscosity','mass_drift','-v7');
end

fprintf('\n两个液滴碰撞完成。\n');
