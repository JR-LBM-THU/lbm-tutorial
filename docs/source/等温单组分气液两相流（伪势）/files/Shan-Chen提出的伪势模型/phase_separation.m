%% 原始 Shan-Chen 伪势模型：自发相分离
clear;
clc;

script_directory = fileparts(mfilename('fullpath'));
addpath(script_directory);
data_directory = fullfile( ...
    script_directory,'data_plot','phase_separation');

constant;
nx = 100;
ny = 100;
tau = 1.0;
G_ratio = 1.15;
G = G_ratio*G_c;
maximum_step = 6000;
record_interval = 200;

[rho,u,v,f] = initialize_phase_separation( ...
    nx,ny,rho_c,2026,w,e,cs2);

snapshot_steps = [0,200,1000,3000,maximum_step];
density_snapshots = zeros(nx,ny,numel(snapshot_steps));
density_snapshots(:,:,1) = rho;
snapshot_index = 2;

rho_previous = rho;

fprintf('开始自发相分离算例：G/Gc=%.2f, tau=%.2f\n',G_ratio,tau);
for step = 1:maximum_step
    [Fx,Fy] = pseudopotential_force(rho,G,w_force,e);
    f = collision_SRT(f,rho,u,v,Fx,Fy,tau,w,e,cs2);
    f = evolution(f,e);
    [rho,u,v] = macroscopic_variables(f,e);

    if snapshot_index <= numel(snapshot_steps) ...
            && step == snapshot_steps(snapshot_index)
        density_snapshots(:,:,snapshot_index) = rho;
        snapshot_index = snapshot_index+1;
    end

    if mod(step,record_interval) == 0
        maximum_change = max(abs(rho(:)-rho_previous(:)));
        rho_previous = rho;
        fprintf('step=%5d, rho=[%.6f, %.6f], change=%.3e\n', ...
            step,min(rho(:)),max(rho(:)),maximum_change);
    end
end

case_file = fullfile(data_directory, ...
    sprintf('G%.2f_tau%.2f.mat',G_ratio,tau));
save(case_file,'density_snapshots','snapshot_steps', ...
    'rho','G_ratio','tau','rho_c','-v7');
fprintf('完成：%s\n',case_file);
