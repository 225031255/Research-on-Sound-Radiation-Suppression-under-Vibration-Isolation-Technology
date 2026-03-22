%% Main_Analysis.m
% 准零刚度隔振器-板耦合系统声振特性分析
% 优化版: 读取预计算的 Z 矩阵数据库
clc; clear; close all;

%% 1. 全局参数设置
% --- 板参数 ---
opts.plate.Lx  = 0.8;    opts.plate.Ly  = 0.6;    opts.plate.h   = 0.003;
opts.plate.rho = 2700;   opts.plate.E   = 70e9;  opts.plate.nu  = 0.30;
opts.plate.eta = 0.005;  

% --- 仿真设置 ---
opts.sim.M = 12;           
opts.sim.N = 12;
opts.sim.n_grid = 31;      
% opts.sim.freq =  logspace(log10(1), log10(300), 600);  
opts.sim.freq = linspace(1, 150, 300);

% --- 激励 ---
opts.exc.amp = 20; 
opts.exc.pos = [opts.plate.Lx/2, opts.plate.Ly/2]; 

% --- 边界条件 ---
D_val = opts.plate.E * opts.plate.h^3 / (12*(1-opts.plate.nu^2));
k_hard = 1e8 * D_val; 
K_hard = 15 * D_val;
opts.BCs = struct('kx0',k_hard, 'Kx0',K_hard, 'kxa',k_hard, 'Kxa',K_hard, ...
                  'ky0',k_hard, 'Ky0',K_hard, 'kyb',k_hard, 'Kyb',K_hard);

%% 2. 加载声辐射数据库 
% 这里选择你要计算的流体类型: 'Air' 或 'Water'
target_fluid = 'air'; 
db_file = sprintf('Z_Database_%s.mat', target_fluid);

if isfile(db_file)
    fprintf('>>> 正在加载 [%s] 声辐射阻抗库... ', target_fluid); tic;
    db = load(db_file);
    Z_dataset = db.Z_all; % [Ndof x Ndof x n_freq]
    fprintf('完成 (%.2fs)\n', toc);
    
    % 简单校验参数一致性
    if ~isequal(db.key_params.freq, opts.sim.freq)
        warning('数据库频率范围与当前设置不一致！请重新运行 Precompute_Z_Database。');
    end
    
    % 更新 fluid 参数供绘图用
    opts.fluid.type = target_fluid;
else
    error('未找到数据库文件 %s。\n请先运行 Precompute_Z_Database.m 生成数据！', db_file);
end


%% 3. 计算核心 
fprintf('\n>>> 开始系统响应计算 (基于预计算 Z 矩阵) <<<\n');

% --- Case A: 纯板 ---
fprintf('计算纯板响应... '); tic;
res_bare = solve_plate_model(opts, Z_dataset);
fprintf('完成 (%.2fs)\n', toc);

% --- Case B: 耦合系统 ---
iso_type = 'qzs'; 
opts.iso = get_isolator_params(iso_type, opts.plate);

% 计算湿模态
[wet_freqs, ~] = calc_wet_modes(opts);

fprintf('计算耦合系统 (%s)... ', iso_type); tic;
res_coup = solve_coupled_model(opts, Z_dataset);
fprintf('完成 (%.2fs)\n', toc);

%% 4. 绘图 
figure('Name', ['Response Comparison - ' target_fluid], 'Color', 'w', 'Position', [100, 100, 1000, 700]);

subplot(2, 2, 1);
transmissibility = 20 * log10(abs(res_coup.disp_plate_center ./ res_coup.disp_iso));
plot(res_coup.freq, transmissibility, 'k-', 'LineWidth', 1.5);
hold on; yline(0, 'r--', '0dB'); grid on;
title('Transmissibility'); xlabel('Freq (Hz)'); ylabel('dB'); xlim([1 200])

subplot(2, 2, 2);
loglog(res_coup.freq, abs(res_coup.disp_iso), 'r-.', 'LineWidth', 1.5);
hold on;
semilogy(res_coup.freq, abs(res_coup.disp_plate_center), 'b-', 'LineWidth', 1.5);
grid on; legend('Iso', 'Plate'); title('Displacement'); xlim([1 200])

subplot(2, 2, 3);
plot(res_bare.freq, res_bare.SWL, 'k--', 'LineWidth', 1.5);
hold on;
plot(res_coup.freq, res_coup.SWL, 'r-', 'LineWidth', 1.5);
grid on; legend('Bare', 'Coupled');
title(['SWL - ' opts.fluid.type]); xlabel('Freq (Hz)'); ylabel('dB'); xlim([1 200])

subplot(2, 2, 4);
plot(res_bare.freq, res_bare.SWL-res_coup.SWL, 'r-', 'LineWidth', 1.5);
grid on; title('Insertion Loss'); xlabel('Freq (Hz)'); ylabel('dB'); xlim([1 200])
