%% Analysis_PowerFlow_Mechanism.m
% 功率流与隔振机理分析脚本
% 复现功能: 输入功率、传递功率、耗散功率对比及能量占比分析
clc; clear; close all;

%% 1. 设置与计算

opts.plate.Lx=0.8; opts.plate.Ly=0.6; opts.plate.h=0.003;
opts.plate.rho=2700; opts.plate.E=70e9; opts.plate.nu=0.33; opts.plate.eta=0.005;
opts.fluid.type='air'; opts=get_fluid_params(opts);

D_val = opts.plate.E*opts.plate.h^3/(12*(1-opts.plate.nu^2));
k_hard = 1e8 * D_val; 
K_hard = 1e1 * D_val;
opts.BCs = struct('kx0',k_hard, 'Kx0',K_hard, 'kxa',k_hard, 'Kxa',K_hard, ...
                  'ky0',k_hard, 'Ky0',K_hard, 'kyb',k_hard, 'Kyb',K_hard);

opts.sim.M=12; opts.sim.N=12; opts.sim.n_grid=31; 
opts.sim.freq=linspace(1, 200, 400); % 频率范围

opts.exc.amp=1; opts.exc.pos=[opts.plate.Lx/2, opts.plate.Ly/2];

% 加载数据库
db_file = sprintf('Z_Database_%s.mat', opts.fluid.type);
if isfile(db_file)
    fprintf('>>> 正在加载 [%s] 声辐射阻抗库... ', opts.fluid.type); tic;
    db = load(db_file);
    Z_dataset = db.Z_all; % [Ndof x Ndof x n_freq]
    fprintf('完成 (%.2fs)\n', toc);
    
    % 简单校验参数一致性
    if ~isequal(db.key_params.freq, opts.sim.freq)
        warning('数据库频率范围与当前设置不一致！请重新运行 Precompute_Z_Database。');
    end
    
    % 更新 fluid 参数供绘图用
    opts.fluid.type = opts.fluid.type;
else
    error('未找到数据库文件 %s。\n请先运行 Precompute_Z_Database.m 生成数据！', db_file);
end

% 设定隔振器
iso_type = 'qzs'; 
opts.iso = get_isolator_params(iso_type, opts.plate);

fprintf('正在进行全能量分析计算...\n');
res = solve_coupled_model(opts, Z_dataset);

%% 2. 绘图 A: 动能对比 (Kinetic Energy)
figure('Name','Kinetic Energy Analysis','Color','w','Position',[100,100,800,600]);

% 转换为对数坐标显示 (能量跨度极大)
Ek_iso_dB   = 10*log10(max(res.Energy.Ek_iso, 1e-18));
Ek_plate_dB = 10*log10(max(res.Energy.Ek_plate, 1e-18));

subplot(2,1,1);
plot(res.freq, Ek_iso_dB, 'r-', 'LineWidth', 1.5);
hold on;
plot(res.freq, Ek_plate_dB, 'b-', 'LineWidth', 1.5);
grid on;
title('Kinetic Energy Spectra (Vibration Level)');
ylabel('Energy Level (dB ref 1J)');
legend('Isolator Kinetic Energy (E_{k,iso})', 'Plate Kinetic Energy (E_{k,plate})', 'Location', 'best');

% 动能比 (评估隔振效果的另一种视角: 能量比)
subplot(2,1,2);
Ek_Ratio = Ek_plate_dB - Ek_iso_dB;
plot(res.freq, Ek_Ratio, 'k-', 'LineWidth', 1.5);
hold on; yline(0, 'r--');
grid on;
title('Kinetic Energy Ratio (Plate / Isolator)');
ylabel('Ratio (dB)');
xlabel('Frequency (Hz)');
legend('E_{k,plate} / E_{k,iso}');

%% 3. 绘图 B: 板级功率平衡 (Plate Power Balance)
% 验证: P_tr (来源) vs P_diss + P_rad (去向)
figure('Name','Plate Power Balance','Color','w','Position',[150,150,800,600]);

P_ref = 1e-12;
L_tr   = 10*log10(max(abs(res.Power.P_tr), 1e-18)/P_ref);
L_diss = 10*log10(max(abs(res.Power.P_diss_plate), 1e-18)/P_ref);
L_rad  = 10*log10(max(abs(res.Power.P_rad), 1e-18)/P_ref);

plot(res.freq, L_tr, 'k-', 'LineWidth', 2, 'DisplayName', 'Input to Plate (P_{tr})');
hold on;
plot(res.freq, L_diss, 'b--', 'LineWidth', 1.5, 'DisplayName', 'Structural Dissipation (P_{diss})');
plot(res.freq, L_rad, 'r-.', 'LineWidth', 1.5, 'DisplayName', 'Sound Radiation (P_{rad})');

grid on;
title('Power Balance within the Plate');
xlabel('Frequency (Hz)');
ylabel('Power Level (dB)');
legend('Location', 'best');

% 文字说明
annotation('textbox', [0.15, 0.02, 0.7, 0.05], 'String', ...
    'Check: The Black line (Input) should roughly equal the sum of Blue (Heat) and Red (Sound). Usually Structural Dissipation dominates.', ...
    'EdgeColor', 'none', 'BackgroundColor', [0.95 0.95 0.95]);

%% 4. 绘图 C: 系统功率流全景 (Sankey-like Spectra)
figure('Name','Global Power Flow','Color','w','Position',[200,200,1000,700]);

% 堆叠区域图：展示输入功率最终变成了什么
P_total_out = abs(res.Power.P_diss_iso) + abs(res.Power.P_diss_plate) + abs(res.Power.P_rad);

% 归一化占比
R_iso  = abs(res.Power.P_diss_iso) ./ P_total_out;
R_struc= abs(res.Power.P_diss_plate)./ P_total_out;
R_rad  = abs(res.Power.P_rad)      ./ P_total_out;

% 消除NaN
R_iso(isnan(R_iso))=0; R_struc(isnan(R_struc))=0; R_rad(isnan(R_rad))=0;

subplot(2,1,1);
area(res.freq, [R_iso, R_struc, R_rad]);
colororder([0.2 0.6 0.8; 0.6 0.6 0.6; 0.9 0.3 0.3]); % 蓝(隔振耗散) 灰(板耗散) 红(辐射)
grid on;
title('Global Energy Dissipation Distribution');
ylabel('Ratio');
legend('Dissipated by Isolator', 'Dissipated by Plate Structure', 'Radiated as Sound');
ylim([0 1]);

subplot(2,1,2);
% 绝对值对比
loglog(res.freq, abs(res.Power.P_in), 'k-', 'LineWidth', 2, 'DisplayName', 'Total Input (P_{in})');
hold on;
loglog(res.freq, abs(res.Power.P_diss_iso), 'b--', 'LineWidth', 1.5, 'DisplayName', 'Iso Dissipation');
loglog(res.freq, abs(res.Power.P_diss_plate), 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, 'DisplayName', 'Plate Dissipation');
loglog(res.freq, abs(res.Power.P_rad), 'r-', 'LineWidth', 1.5, 'DisplayName', 'Sound Radiation');
grid on;
title('Absolute Power Components');
xlabel('Frequency (Hz)');
ylabel('Power (W)');
legend('Location', 'best');