function Convergence_Coupled_QZS()
%% CONVERGENCE_COUPLED_BASE
% 复现模态收敛性分析图（针对线性 Base 隔振器耦合系统）
%
% 研究对象: 固支板 + 线性隔振器 (Base Case)
% 参数来源: get_isolator_params('Base')

    clc; clear; close all;

    %% 1. 系统参数定义
    % --- 板参数 ---
    p.Lx  = 0.8; p.Ly  = 0.6; p.h   = 0.003;
    p.rho = 2700; p.E   = 70e9; p.nu  = 0.33; p.eta = 0.005; 
    
    % --- 边界条件 (固支 Clamped) ---
    D_val = p.E * p.h^3 / (12 * (1 - p.nu^2));
    k_penalty = 1e8 * D_val;
    K_penalty = 15 * D_val;

    BCs.kx0 = k_penalty; BCs.Kx0 = K_penalty; % x=0
    BCs.kxa = k_penalty; BCs.Kxa = K_penalty; % x=a
    BCs.ky0 = k_penalty; BCs.Ky0 = K_penalty; % y=0
    BCs.kyb = k_penalty; BCs.Kyb = K_penalty; % y=b
    
    % --- 隔振器参数 (Base) ---
    iso_type = 'none';
    iso = get_isolator_params(iso_type, p);
    
    
    fprintf('研究对象: %s 耦合系统\n', iso_type);
    fprintf('  - 隔振器质量: %.2f kg\n', iso.m);
    fprintf('  - 隔振器频率: %.1f Hz\n', iso.f0);
    fprintf('  - 隔振器刚度: %.1f N/m\n', iso.k);

    %% 2. 收敛性循环
    trunc_range = 2:12;  % 扫描截断数 M=N 从 8 到 18
    num_modes = 6;       % 关注前 8 阶耦合模态
    
    Freq_Map = zeros(length(trunc_range), num_modes);
    
    fprintf('开始收敛性分析...\n');
    fprintf('截断数 (M=N): ');
    
    for i = 1:length(trunc_range)
        mn = trunc_range(i);
        fprintf('%d ', mn);
        
        % 1. 构建板的矩阵 (Kp, Mp)
        % F_amp=0, pos=[0,0] 仅为了占位，不影响 K, M
        [Kp_plate, Mp_plate] = build_structure_matrices(p, BCs, mn, mn, 31);
        
        % 2. 计算耦合点向量 h
        [h_vec_row, ~, ~, ~, ~, ~] = compute_basis_all(iso.pos(1), iso.pos(2), mn, mn, p.Lx, p.Ly);
        h_vec = h_vec_row';
        
        % 3. 组装耦合系统矩阵 (K_sys, M_sys)
        [K_sys, M_sys, ~] = build_coupled_matrices(Kp_plate, Mp_plate, h_vec, iso);
        
        % 4. 求解特征值
        % K_sys 是复数(含结构阻尼)，这里取实部求固有频率
        [~, EigVals] = eig(real(K_sys), M_sys);
        omega2 = sort(diag(EigVals));
        
        % 剔除极小值(如果有)并开方
        omega_n = sqrt(abs(omega2));
        freqs = omega_n / (2*pi);
        
        % 存储前 n 阶
        Freq_Map(i, :) = freqs(1:num_modes)';
    end
    fprintf('\n计算完成。\n');

    %% 3. 绘图 (仿照文献风格)
    figure('Color','w', 'Position', [150, 150, 750, 600]);
    
    % 绘制热力图
    imagesc(1:num_modes, trunc_range, Freq_Map);
    
    axis xy; % Y轴向上递增
    colormap('jet'); 
    c = colorbar;
    c.Label.String = 'Frequency (Hz)';
    c.Label.FontSize = 12;
    c.Label.FontWeight = 'bold';
    
    xlabel('Coupled Modal Number', 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('Truncation number (M/N)', 'FontSize', 12, 'FontWeight', 'bold');
    title(['Convergence: Coupled System (' iso_type ')'], 'FontSize', 14, 'FontWeight', 'bold');
    
    set(gca, 'XTick', 1:num_modes);
    set(gca, 'YTick', trunc_range);
    
    % --- 打印最终频率数值 ---
    fprintf('\n收敛结果 (M=N=%d):\n', trunc_range(end));
    for k=1:num_modes
        fprintf('Mode %d: %.2f Hz\n', k, Freq_Map(end, k));
    end
end