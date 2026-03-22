%% Precompute_Z_Database.m
% 预计算声辐射阻抗矩阵库
% 功能: 分别计算 空气(Air) 和 水(Water) 下的 Z 矩阵并存储到文件
% 运行频率: 仅需运行一次 (除非改变了板尺寸、网格密度或频率范围)
clc; clear; close all;

%% 1. 定义计算参数 (必须与主程序 Main_Analysis 一致)
% --- 几何与网格 ---
p.Lx = 0.8;
p.Ly = 0.6;
sim.M = 12;
sim.N = 12;
sim.n_grid = 31;      % 积分网格密度
% sim.freq = logspace(log10(1), log10(300), 600); %1:0.5:300;   % 频率范围
sim.freq = linspace(1, 150, 300); %1:0.5:300;   % 频率范围
% --- 流体参数 ---
fluids.Air.rho0 = 1.21;   fluids.Air.c0 = 343;
fluids.Water.rho0 = 1000; fluids.Water.c0 = 1500;

%% 2. 准备网格与基函数 (几何相关，只算一次)
fprintf('>>> 正在初始化几何网格与基函数...\n');
xv = linspace(0, p.Lx, sim.n_grid);
yv = linspace(0, p.Ly, sim.n_grid);
[Xg, Yg] = meshgrid(xv, yv);
pts = [Xg(:), Yg(:)];
dA = (p.Lx/(sim.n_grid-1)) * (p.Ly/(sim.n_grid-1));

% 计算模态在网格点上的值 [N_pts x N_modes]
[Phi_grid, ~, ~, ~, ~, ~] = compute_basis_all(pts(:,1), pts(:,2), sim.M, sim.N, p.Lx, p.Ly);

%% 3. 循环计算不同流体介质
fluid_names = fieldnames(fluids);

for k = 1:length(fluid_names)
    fname = fluid_names{k};
    fparams = fluids.(fname);
    save_name = sprintf('Z_Database_%s.mat', fname);
    
    fprintf('\n======================================\n');
    fprintf('正在计算 [%s] 介质的 Z 矩阵...\n', fname);
    fprintf('  密度: %.1f, 声速: %.1f\n', fparams.rho0, fparams.c0);
    
    n_freq = length(sim.freq);
    Ndof = size(Phi_grid, 2);
    
    % 预分配三维矩阵: [Ndof x Ndof x n_freq]
    Z_all = zeros(Ndof, Ndof, n_freq);
    
    t_start = tic;
    
    % 开启并行计算 (如果可用)
    % parfor i = 1:n_freq 
    for i = 1:n_freq
        freq = sim.freq(i);
        
        % 调用核心计算函数
        [Z, ~, ~] = radiation_impedance_Z(freq, Phi_grid, pts, dA, fparams.rho0, fparams.c0);
        Z_all(:, :, i) = Z;
        
        if mod(i, 10) == 0
            fprintf('  进度: %d / %d (%.1f%%)\n', i, n_freq, i/n_freq*100);
        end
    end
    
    elapsed = toc(t_start);
    fprintf('计算完成! 耗时: %.2f 秒\n', elapsed);
    
    % --- 保存数据 ---
    % 存储 Key Parameters 以便读取时校验
    key_params.M = sim.M;
    key_params.N = sim.N;
    key_params.Lx = p.Lx;
    key_params.Ly = p.Ly;
    key_params.freq = sim.freq;
    key_params.fluid_type = fname;
    
    fprintf('正在保存到 %s ... ', save_name);
    save(save_name, 'Z_all', 'key_params', '-v7.3');
    fprintf('完成。\n');
end

fprintf('\n所有数据库已生成完毕!\n');