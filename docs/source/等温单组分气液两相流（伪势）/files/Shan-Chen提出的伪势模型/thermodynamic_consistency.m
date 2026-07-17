%% 原始 Shan-Chen 伪势模型：Maxwell等面积条件与热力学一致性
clear;
clc;

script_directory = fileparts(mfilename('fullpath'));
addpath(script_directory);
data_directory = fullfile( ...
    script_directory,'data_plot','thermodynamic_consistency');

constant;
nx = 100;
ny = 10;
G_ratios = [1.05,1.10,1.15,1.20,1.25];
tau_values = [0.7,1.0,1.5];
maximum_step = 12000;
check_interval = 200;
convergence_tolerance = 1.0e-8;

% 理论曲线：临界点加上临界点以下200个相互作用强度。
G_ratio_curve = [1,linspace(1.002,1.25,200)];
rho_gas_curve = zeros(size(G_ratio_curve));
rho_liquid_curve = zeros(size(G_ratio_curve));
p_bulk_curve = zeros(size(G_ratio_curve));
maxwell_residual_curve = zeros(size(G_ratio_curve));
rho_gas_curve(1) = rho_c;
rho_liquid_curve(1) = rho_c;
p_bulk_curve(1) = sc_pressure(rho_c,G_c,cs2,cc);

for curve_index = 2:numel(G_ratio_curve)
    G = G_ratio_curve(curve_index)*G_c;
    [rho_gas_curve(curve_index),rho_liquid_curve(curve_index), ...
        p_bulk_curve(curve_index),maxwell_residual_curve(curve_index)] = ...
        maxwell_coexistence(G,cs2,cc);
end
save(fullfile(data_directory,'maxwell_curve.mat'), ...
    'G_ratio_curve','rho_gas_curve','rho_liquid_curve', ...
    'p_bulk_curve','maxwell_residual_curve','-v7');

for G_index = 1:numel(G_ratios)
    G = G_ratios(G_index)*G_c;
    [rho_gas_maxwell,rho_liquid_maxwell, ...
        p_bulk,maxwell_residual] = ...
        maxwell_coexistence(G,cs2,cc);

    for tau_index = 1:numel(tau_values)
        tau = tau_values(tau_index);
        [rho,u,v,f] = initialize_planar_interface( ...
            nx,ny,rho_gas_maxwell,rho_liquid_maxwell,w,e,cs2);

        rho_previous = rho;
        fprintf('\n平面界面：G/Gc=%.2f, tau=%.2f\n', ...
            G_ratios(G_index),tau);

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

        [rho_gas,rho_liquid] = measure_bulk_density(rho);
        steps = step;
        G_ratio = G_ratios(G_index);
        case_file = fullfile(data_directory, ...
            sprintf('G%.2f_tau%.2f.mat',G_ratio,tau));
        save(case_file,'G_ratio','tau','rho','rho_gas','rho_liquid', ...
            'rho_gas_maxwell','rho_liquid_maxwell','p_bulk', ...
            'maxwell_residual','steps','-v7');
    end
end

fprintf('\n热力学一致性算例完成，共保存15个case。\n');
