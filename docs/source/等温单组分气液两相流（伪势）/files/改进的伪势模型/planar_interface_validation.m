%% 改进伪势模型：平面界面共存密度与密度剖面验证
clear;
clc;

script_directory = fileparts(mfilename('fullpath'));
addpath(script_directory);
data_directory = fullfile( ...
    script_directory,'data_plot','planar_interface');
if ~exist(data_directory,'dir')
    mkdir(data_directory);
end

constant;
nx = 100;
ny = 10;
maximum_step = 12000;
check_interval = 200;
convergence_tolerance = 1.0e-6;

temperature_cases = [ ...
    0.65 2.0 1.0;
    0.70 2.0 1.0;
    0.75 2.0 1.0;
    0.80 2.0 1.0;
    0.85 2.0 1.0;
    0.90 2.0 1.0];
epsilon_cases = [ ...
    0.80 1.0 1.0;
    0.80 1.5 1.0;
    0.80 2.0 1.0;
    0.80 2.5 1.0];
surface_cases = [ ...
    0.80 2.0 0.5;
    0.80 2.0 1.0;
    0.80 2.0 2.0];
cases = unique([temperature_cases;epsilon_cases;surface_cases], ...
    'rows','stable');

for case_index = 1:size(cases,1)
    reduced_temperature = cases(case_index,1);
    epsilon_ms = cases(case_index,2);
    C_sigma = cases(case_index,3);
    beta_force = 3/2+3*epsilon_ms/4-C_sigma/2;
    gamma_force = 3/4+3*epsilon_ms/8-3*C_sigma/4;

    [x_profile_theory,rho_profile_theory,~, ...
        rho_vapor_theory,rho_liquid_theory,p_normal, ...
        theory_residual] = theoretical_density_profile( ...
        reduced_temperature,epsilon_ms,k_eos,gas_constant, ...
        attraction_a,covolume_b,acentric_factor, ...
        critical_temperature,cs2,G,kappa);
    [rho,u,v,f] = initialize_planar_interface( ...
        nx,ny,rho_vapor_theory,rho_liquid_theory, ...
        x_profile_theory,rho_profile_theory,w,e,cs2);
    initial_mass = sum(rho,'all');
    rho_previous = rho;

    fprintf('\n平面界面：Tr=%.2f, epsilon=%.2f, C_sigma=%.2f\n', ...
        reduced_temperature,epsilon_ms,C_sigma);
    for step = 1:maximum_step
        [Fx,Fy] = improved_pseudopotential_force( ...
            rho,reduced_temperature,beta_force,gamma_force, ...
            G,kappa,w,e,k_eos,gas_constant,attraction_a, ...
            covolume_b,acentric_factor,critical_temperature,cs2);
        f = collision_MRT(f,rho,u,v,Fx,Fy,M,Minv, ...
            relaxation_rates,cc);
        f = evolution(f,e);
        [rho,u,v] = macroscopic_variables(f,e);

        if mod(step,check_interval) == 0
            maximum_change = max(abs(rho(:)-rho_previous(:)));
            rho_previous = rho;
            fprintf('step=%5d, change=%.3e\n',step,maximum_change);
            if maximum_change < convergence_tolerance
                break;
            end
        end
    end

    [rho_vapor,rho_liquid] = measure_bulk_density(rho);
    mass_drift = abs(sum(rho,'all')-initial_mass)/initial_mass;
    steps = step;
    case_file = fullfile(data_directory,sprintf( ...
        'Tr%.2f_eps%.2f_Cs%.2f.mat', ...
        reduced_temperature,epsilon_ms,C_sigma));
    save(case_file,'reduced_temperature','epsilon_ms','C_sigma', ...
        'beta_force','gamma_force','rho','rho_vapor','rho_liquid', ...
        'rho_vapor_theory','rho_liquid_theory','p_normal', ...
        'theory_residual','mass_drift','steps','-v7');
end

fprintf('\n平面界面验证完成，共保存%d个case。\n',size(cases,1));
