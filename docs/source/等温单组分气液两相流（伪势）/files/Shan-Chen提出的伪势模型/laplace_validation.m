%% 原始 Shan-Chen 伪势模型：二维 Yang-Laplace 验证
clear;
clc;

script_directory = fileparts(mfilename('fullpath'));
addpath(script_directory);
data_directory = fullfile( ...
    script_directory,'data_plot','laplace_validation');
coexistence_directory = fullfile( ...
    script_directory,'data_plot','thermodynamic_consistency');

constant;
nx = 100;
ny = 100;
G_ratios = [1.10,1.15,1.20];
initial_radii = [12,15,18,21,24];
tau = 1.0;
maximum_step = 12000;
check_interval = 200;
convergence_tolerance = 1.0e-4;

for G_index = 1:numel(G_ratios)
    G_ratio = G_ratios(G_index);
    G = G_ratio*G_c;
    coexistence_file = fullfile(coexistence_directory, ...
        sprintf('G%.2f_tau1.00.mat',G_ratio));
    coexistence = load(coexistence_file,'rho_gas','rho_liquid');
    rho_gas = coexistence.rho_gas;
    rho_liquid = coexistence.rho_liquid;

    for radius_index = 1:numel(initial_radii)
        initial_radius = initial_radii(radius_index);
        [rho,u,v,f,radial_distance] = initialize_droplet( ...
            nx,ny,initial_radius,rho_gas,rho_liquid,w,e,cs2);
        rho_previous = rho;
        fprintf('\n液滴：G/Gc=%.2f, R0=%d\n', ...
            G_ratio,initial_radius);

        for step = 1:maximum_step
            [Fx,Fy] = pseudopotential_force(rho,G,w_force,e);
            f = collision_SRT(f,rho,u,v,Fx,Fy,tau,w,e,cs2);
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

        density_threshold = 0.5*(rho_gas+rho_liquid);
        droplet_area = nnz(rho>=density_threshold);
        effective_radius = sqrt(droplet_area/pi);

        bulk_pressure = sc_pressure(rho,G,cs2,cc);
        inner_mask = radial_distance<effective_radius-6;
        outer_mask = radial_distance>effective_radius+6;
        pressure_inside = median(bulk_pressure(inner_mask));
        pressure_outside = median(bulk_pressure(outer_mask));
        pressure_difference = pressure_inside-pressure_outside;
        steps = step;

        case_file = fullfile(data_directory, ...
            sprintf('G%.2f_R%d.mat',G_ratio,initial_radius));
        save(case_file,'G_ratio','tau','initial_radius','rho', ...
            'rho_gas','rho_liquid','effective_radius', ...
            'pressure_difference','steps','-v7');
    end
end

fprintf('\nYang-Laplace算例完成，共保存15个case。\n');
