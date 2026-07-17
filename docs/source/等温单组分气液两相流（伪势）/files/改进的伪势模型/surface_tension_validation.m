%% 改进伪势模型：二维Yang-Laplace与表面张力独立调节
clear;
clc;

script_directory = fileparts(mfilename('fullpath'));
addpath(script_directory);
data_directory = fullfile(script_directory,'data_plot','droplet');
planar_directory = fullfile( ...
    script_directory,'data_plot','planar_interface');
if ~exist(data_directory,'dir')
    mkdir(data_directory);
end

constant;
nx = 100;
ny = 100;
reduced_temperature = 0.80;
epsilon_ms = 2.0;
C_sigma_values = [0.5,1.0,2.0];
initial_radii = [18,21,24,27,30];
maximum_step = 12000;
check_interval = 200;
convergence_tolerance = 1.0e-4;
theory = load(fullfile(script_directory,'data_plot','theory', ...
    'density_profile.mat'),'x_profile','rho_profile');

for surface_index = 1:numel(C_sigma_values)
    C_sigma = C_sigma_values(surface_index);
    beta_force = 3/2+3*epsilon_ms/4-C_sigma/2;
    gamma_force = 3/4+3*epsilon_ms/8-3*C_sigma/4;
    planar_file = fullfile(planar_directory,sprintf( ...
        'Tr%.2f_eps%.2f_Cs%.2f.mat', ...
        reduced_temperature,epsilon_ms,C_sigma));
    planar = load(planar_file,'rho_vapor','rho_liquid');
    rho_vapor_planar = planar.rho_vapor;
    rho_liquid_planar = planar.rho_liquid;

    for radius_index = 1:numel(initial_radii)
        initial_radius = initial_radii(radius_index);
        [rho,u,v,f,radial_distance] = initialize_droplet( ...
            nx,ny,initial_radius,rho_vapor_planar, ...
            rho_liquid_planar,theory.x_profile, ...
            theory.rho_profile,w,e,cs2);
        initial_mass = sum(rho,'all');
        rho_previous = rho;

        fprintf('\n液滴：C_sigma=%.2f, R0=%d\n', ...
            C_sigma,initial_radius);
        for step = 1:maximum_step
            [Fx,Fy] = improved_pseudopotential_force( ...
                rho,reduced_temperature,beta_force,gamma_force, ...
                G,kappa,w,e,k_eos,gas_constant,attraction_a, ...
                covolume_b,acentric_factor, ...
                critical_temperature,cs2);
            f = collision_MRT(f,rho,u,v,Fx,Fy,M,Minv, ...
                relaxation_rates,cc);
            f = evolution(f,e);
            [rho,u,v] = macroscopic_variables(f,e);

            if mod(step,check_interval) == 0
                maximum_change = max(abs(rho(:)-rho_previous(:)));
                rho_previous = rho;
                fprintf('step=%5d, change=%.3e\n', ...
                    step,maximum_change);
                if maximum_change < convergence_tolerance
                    break;
                end
            end
        end

        density_threshold = ...
            0.5*(rho_vapor_planar+rho_liquid_planar);
        droplet_area = nnz(rho>=density_threshold);
        effective_radius = sqrt(droplet_area/pi);
        inner_mask = radial_distance<effective_radius-6;
        outer_mask = radial_distance>effective_radius+6;
        rho_inside = median(rho(inner_mask));
        rho_outside = median(rho(outer_mask));
        pressure_inside = peng_robinson_pressure( ...
            rho_inside,reduced_temperature,k_eos,gas_constant, ...
            attraction_a,covolume_b,acentric_factor, ...
            critical_temperature);
        pressure_outside = peng_robinson_pressure( ...
            rho_outside,reduced_temperature,k_eos,gas_constant, ...
            attraction_a,covolume_b,acentric_factor, ...
            critical_temperature);
        pressure_difference = pressure_inside-pressure_outside;
        mass_drift = abs(sum(rho,'all')-initial_mass)/initial_mass;
        steps = step;

        case_file = fullfile(data_directory,sprintf( ...
            'Tr%.2f_eps%.2f_Cs%.2f_R%d.mat', ...
            reduced_temperature,epsilon_ms,C_sigma,initial_radius));
        save(case_file,'reduced_temperature','epsilon_ms','C_sigma', ...
            'beta_force','gamma_force','initial_radius','rho', ...
            'rho_vapor_planar','rho_liquid_planar', ...
            'rho_inside','rho_outside','effective_radius', ...
            'pressure_difference','mass_drift','steps','-v7');
    end
end

fprintf('\n表面张力验证完成，共保存15个case。\n');
