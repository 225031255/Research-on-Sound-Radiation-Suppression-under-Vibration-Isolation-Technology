function res = solve_coupled_model(opts, Z_dataset)
% SOLVE_COUPLED_MODEL 求解耦合系统 (含全能量/功率流分析)
% 升级: 增加动能(Ek), 势能(Ep), 板耗散(Pdiss_plate)计算

    p = opts.plate; sim = opts.sim; iso = opts.iso;
    
    % 1. 结构矩阵 (需提取实部刚度用于计算势能)
    [Kp_plate, Mp_plate] = build_structure_matrices(p, opts.BCs, sim.M, sim.N, sim.n_grid);
    Kp_real = real(Kp_plate); % 纯弹性刚度矩阵
    
    % 2. 耦合矩阵
    %iso.pos = [plate.Lx/2, plate.Ly/2]; % 默认居中
    [h_vec, ~] = compute_basis_all(iso.pos(1), iso.pos(2), sim.M, sim.N, p.Lx, p.Ly);
    h_vec = h_vec';
    [K_sys, M_sys, C_sys] = build_coupled_matrices(Kp_plate, Mp_plate, h_vec, iso);
    
    Ndof_p = length(Kp_plate);
    Ndof_s = length(K_sys);
    
    % 3. 初始化结果容器
    n_freq = length(sim.freq);
    res.freq = sim.freq;
    res.disp_iso = zeros(n_freq,1);
    res.disp_plate_center = zeros(n_freq,1);
    res.SWL = zeros(n_freq,1);
    
    % --- 功率流 (Power Flow) ---
    res.Power.P_in         = zeros(n_freq, 1); % 输入功率
    res.Power.P_diss_iso   = zeros(n_freq, 1); % 隔振器耗散
    res.Power.P_tr         = zeros(n_freq, 1); % 传递给板的功率
    res.Power.P_diss_plate = zeros(n_freq, 1); % 板结构阻尼耗散
    res.Power.P_rad        = zeros(n_freq, 1); % 声辐射功率
    
    % --- 系统能量 (System Energy - Time Averaged) ---
    res.Energy.Ek_iso   = zeros(n_freq, 1); % 隔振器动能
    res.Energy.Ek_plate = zeros(n_freq, 1); % 板动能
    res.Energy.Ep_plate = zeros(n_freq, 1); % 板势能
    
    F_vec = zeros(Ndof_s, 1); 
    F_amp = opts.exc.amp;
    F_vec(end) = F_amp; 
    
    for i = 1:n_freq
        w = 2*pi*sim.freq(i);
        
        % A. 阻抗与动力矩阵
        Z_plate = Z_dataset(:, :, i);
        Z_sys = zeros(Ndof_s); Z_sys(1:Ndof_p, 1:Ndof_p) = Z_plate;
        
        D_total = K_sys - w^2*M_sys + 1i*w*C_sys + 1i*w*Z_sys;
        
        % B. 求解
        if rcond(D_total) < 1e-15, X = pinv(D_total)*F_vec; else, X = D_total\F_vec; end
        
        % --- 提取状态变量 ---
        A_plate = X(1:Ndof_p);      % 板模态系数
        z_iso   = X(end);           % 隔振器位移
        w_conn  = h_vec' * A_plate; % 板连接点位移
        
        v_iso   = 1i * w * z_iso;   % 隔振器速度
        v_conn  = 1i * w * w_conn;  % 连接点速度
        v_plate_vec = 1i * w * A_plate; % 板全场速度向量(模态空间)
        
        % --- C. 常规结果 ---
        res.disp_iso(i) = z_iso;
        res.disp_plate_center(i) = w_conn;
        
        P_rad_val = 0.5 * real(v_plate_vec' * Z_plate * v_plate_vec);
        res.SWL(i) = 10*log10(max(P_rad_val, 1e-18)/1e-12);
        
        % --- D. 功率流计算 (Power) ---
        % 1. 输入功率
        res.Power.P_in(i) = 0.5 * real(F_amp * conj(v_iso));
        
        % 2. 隔振器耗散
        v_rel = v_iso - v_conn;
        res.Power.P_diss_iso(i) = 0.5 * iso.c * (abs(v_rel)^2);
        
        % 3. 传递给板的功率
        k_dyn = iso.k + 1i * w * iso.c;
        F_trans = k_dyn * (z_iso - w_conn);
        res.Power.P_tr(i) = 0.5 * real(F_trans * conj(v_conn));
        
        % 4. 板结构耗散 
        % 基于滞回阻尼假定: F_damp = i * eta * K * x -> P = 0.5 * Re(v' * F_damp)
        E_potential = 0.25 * real(A_plate' * Kp_real * A_plate); % 时间平均势能
        res.Power.P_diss_plate(i) = 2 * w * p.eta * E_potential; 
        
        res.Power.P_rad(i) = P_rad_val;
        
        % --- E. 能量计算 (Energy) ---
        % 1. 隔振器动能 (Ek = 1/4 * m * |v|^2) -> 时间平均
        res.Energy.Ek_iso(i) = 0.25 * iso.m * abs(v_iso)^2;
        
        % 2. 板动能 (Ek = 1/4 * v' * M * v)
        res.Energy.Ek_plate(i) = 0.25 * real(v_plate_vec' * Mp_plate * v_plate_vec);
        
        % 3. 板势能
        res.Energy.Ep_plate(i) = E_potential;
    end
end