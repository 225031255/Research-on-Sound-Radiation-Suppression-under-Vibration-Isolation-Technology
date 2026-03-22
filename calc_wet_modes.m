function [wet_freqs, peak_energies] = calc_wet_modes(opts)
% CALC_WET_MODES_SCAN 通过扫频动能峰值寻找湿模态
% 
% 原理:
%   直接利用已知的 Z(w) 数据库计算系统全频段响应。
%   湿模态频率 = 系统动能 (Kinetic Energy) 的局部极大值点。
%   这种方法不需要任何假设，自动包含了附加质量随频率衰减的特性。
%
% 输出:
%   wet_freqs: 识别到的湿模态频率 (Hz)
%   peak_energies: 对应的峰值动能 (用于判断模态强弱)

    fprintf('=======================================\n');
    fprintf('正在使用 [扫频寻峰法] 确定湿模态 (%s)...\n', opts.fluid.type);

    % 1. 加载数据库
    % 确保加载的是当前流体类型的库
    db_file = sprintf('Z_Database_%s.mat', opts.fluid.type);
    if isfile(db_file)
        db = load(db_file);
        Z_dataset = db.Z_all;
        db_freqs = db.key_params.freq;
        fprintf('  已加载数据库: %s (范围 %.1f-%.1f Hz)\n', db_file, min(db_freqs), max(db_freqs));
    else
        error('未找到数据库 %s，请先运行 Precompute_Z_Database!', db_file);
    end

    % 2. 准备系统矩阵
    p = opts.plate; sim = opts.sim; iso = opts.iso;
    
    [Kp, Mp] = build_structure_matrices(p, opts.BCs, sim.M, sim.N, sim.n_grid);
    [h_vec, ~] = compute_basis_all(iso.pos(1), iso.pos(2), sim.M, sim.N, p.Lx, p.Ly);
    h_vec = h_vec';
    [K_sys, M_sys, C_sys] = build_coupled_matrices(Kp, Mp, h_vec, iso);
    
    Ndof_p = length(Kp);
    Ndof_s = length(K_sys);
    
    % 3. 设置扫频激励
    % 关键技巧: 使用偏心点激励，以激发所有模态 (避免对称激励漏掉反对称模态)
    exc_pos_scan = [p.Lx*0.33, p.Ly*0.66]; 
    [Psi_exc, ~] = compute_basis_all(exc_pos_scan(1), exc_pos_scan(2), sim.M, sim.N, p.Lx, p.Ly);
    
    F_vec = zeros(Ndof_s, 1);
    F_vec(1:Ndof_p) = Psi_exc'; % 直接作用在板上扫频，看得更清楚
    % F_vec(end) = 1; % 或者作用在隔振器上
    
    % 4. 快速扫频计算动能
    n_freq = length(db_freqs);
    Ek_spectrum = zeros(n_freq, 1);
    
    fprintf('  正在扫描全频段响应 (共 %d 个频点)...\n', n_freq);
    
    for i = 1:n_freq
        w = 2*pi*db_freqs(i);
        
        % 获取 Z
        Z_plate = Z_dataset(:, :, i);
        Z_sys = zeros(Ndof_s); Z_sys(1:Ndof_p, 1:Ndof_p) = Z_plate;
        
        % 动力刚度
        D = K_sys - w^2*M_sys + 1i*w*C_sys + 1i*w*Z_sys;
        
        % 求解
        X = D \ F_vec;
        
        % 计算系统总动能 (Ek = 0.5 * v' * M * v)
        v = 1i * w * X;
        Ek_spectrum(i) = 0.5 * real(v' * M_sys * v); % 忽略附加质量的动能，只看结构动能峰值
    end
    
    % 5. 寻峰 (Peak Picking)
    [pks, locs] = find_peaks_simple(Ek_spectrum);
    
    wet_freqs = db_freqs(locs);
    peak_energies = pks;
    
    % 6. 绘图与输出
    figure('Name', 'Wet Modes Identification', 'Color', 'w', 'Position', [200, 200, 800, 500]);
    semilogy(db_freqs, Ek_spectrum, 'b-', 'LineWidth', 1.5);
    hold on;
    semilogy(wet_freqs, peak_energies, 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
    
    grid on;
    xlabel('Frequency (Hz)');
    ylabel('System Kinetic Energy (J)');
    title(['Wet Modes Identification via Kinetic Energy Peak (' opts.fluid.type ')']);
    legend('Kinetic Energy Response', 'Identified Wet Modes');
    
    fprintf('\n  识别结果 (Top Modes):\n');
    fprintf('  ----------------------------\n');
    fprintf('  No. |  Freq (Hz) | Peak Energy\n');
    for k = 1:length(wet_freqs)
        fprintf('  %2d  |  %8.2f  |  %.2e\n', k, wet_freqs(k), peak_energies(k));
    end
    fprintf('  ----------------------------\n');
    fprintf('  提示: 峰值对应的频率即为真实的湿模态频率。\n');
end

function [pks, locs] = find_peaks_simple(x)
    % 简单的寻峰函数 (不依赖 Signal Toolbox)
    % 寻找比左右邻居都大的点
    pks = [];
    locs = [];
    n = length(x);
    if n < 3, return; end
    
    for i = 2:n-1
        if x(i) > x(i-1) && x(i) > x(i+1)
            pks(end+1) = x(i);
            locs(end+1) = i;
        end
    end
end