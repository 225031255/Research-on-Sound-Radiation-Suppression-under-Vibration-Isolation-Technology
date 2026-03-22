%% Interface_PointAcceleration_CenterMass.m
% 输出平板指定点的加速度曲线 + 近场声压级 (SPL)
% 在板中心考虑附加点质量效应
% 支持 model_type: 'bare'（纯板）或 'coupled'（板-隔振器耦合）
clc; clear; close all;

%% 1) 参数设置（与主脚本一致）
opts.plate.Lx  = 0.8;    opts.plate.Ly  = 0.6;    opts.plate.h   = 0.003;
opts.plate.rho = 2700;   opts.plate.E   = 70e9;   opts.plate.nu  = 0.30;
opts.plate.eta = 0.005;

opts.sim.M = 12;
opts.sim.N = 12;
opts.sim.n_grid = 31;
opts.sim.freq = linspace(1, 150, 300);

% 模型开关: 'bare' 或 'coupled'
model_type = 'coupled';
iso_type = 'qzs'; % 当 model_type='coupled' 时生效

opts.exc.amp = 20;
opts.exc.pos = [opts.plate.Lx/2, opts.plate.Ly/2];

% 板中心附加点质量
opts.point_mass.m = 1.4;
opts.point_mass.pos = [opts.plate.Lx/2, opts.plate.Ly/2];

D_val = opts.plate.E * opts.plate.h^3 / (12*(1-opts.plate.nu^2));
k_hard = 1e8 * D_val;
K_hard = 15 * D_val;
opts.BCs = struct('kx0',k_hard, 'Kx0',K_hard, 'kxa',k_hard, 'Kxa',K_hard, ...
                  'ky0',k_hard, 'Ky0',K_hard, 'kyb',k_hard, 'Kyb',K_hard);

%% 2) 加载声辐射阻抗数据库
target_fluid = 'air';
db_file = sprintf('Z_Database_%s.mat', target_fluid);

if ~isfile(db_file)
    error('未找到数据库文件 %s。请先生成对应数据库。', db_file);
end

db = load(db_file);
Z_dataset = db.Z_all;

if ~isequal(db.key_params.freq, opts.sim.freq)
    warning('数据库频率与当前设置不一致，结果可能不匹配。');
end

%% 3) 组装系统（纯板 / 耦合）
[Kp_plate, Mp_plate] = build_structure_matrices(opts.plate, opts.BCs, opts.sim.M, opts.sim.N, opts.sim.n_grid);
[h_mass, ~] = compute_basis_all(opts.point_mass.pos(1), opts.point_mass.pos(2), ...
    opts.sim.M, opts.sim.N, opts.plate.Lx, opts.plate.Ly);
h_mass = h_mass(:);
Mp_plate = Mp_plate + opts.point_mass.m * (h_mass * h_mass.');

Ndof_p = size(Kp_plate, 1);

switch lower(model_type)
    case 'bare'
        K_sys = Kp_plate;
        M_sys = Mp_plate;
        C_sys = zeros(size(Kp_plate));

        [h_exc, ~] = compute_basis_all(opts.exc.pos(1), opts.exc.pos(2), opts.sim.M, opts.sim.N, opts.plate.Lx, opts.plate.Ly);
        F_vec = opts.exc.amp * h_exc';

    case 'coupled'
        opts.iso = get_isolator_params(iso_type, opts.plate);
        [h_conn, ~] = compute_basis_all(opts.iso.pos(1), opts.iso.pos(2), opts.sim.M, opts.sim.N, opts.plate.Lx, opts.plate.Ly);
        h_conn = h_conn';

        [K_sys, M_sys, C_sys] = build_coupled_matrices(Kp_plate, Mp_plate, h_conn, opts.iso);
        Ndof_s = size(K_sys, 1);

        F_vec = zeros(Ndof_s, 1);
        F_vec(end) = opts.exc.amp;

    otherwise
        error('未知 model_type=%s。请使用 ''bare'' 或 ''coupled''。', model_type);
end

%% 4) 流体参数与近场声压观测点设置
switch lower(target_fluid)
    case 'air',   rho0 = 1.21;  c0 = 343;
    case 'water', rho0 = 1000;  c0 = 1500;
    otherwise, error('未知流体类型: %s', target_fluid);
end

% 板上加速度观测点
x_obs = opts.plate.Lx / 3;
y_obs = opts.plate.Ly / 3;

% 近场声压观测点 (板上方 z_f 处)
x_f = opts.plate.Lx / 3;
y_f = opts.plate.Ly / 3;
z_f = 0.05;

[h_obs, ~] = compute_basis_all(x_obs, y_obs, opts.sim.M, opts.sim.N, opts.plate.Lx, opts.plate.Ly);
h_obs = h_obs(:).';

%% 5) Rayleigh 积分预计算
n_gauss = 31;
[xg, wx] = gauss_points(n_gauss, 0, opts.plate.Lx);
[yg, wy] = gauss_points(n_gauss, 0, opts.plate.Ly);
[Xg, Yg] = meshgrid(xg, yg);
Wg = wy * wx';

xg_vec = Xg(:);
yg_vec = Yg(:);
wg_vec = Wg(:);
Rg = sqrt((x_f - xg_vec).^2 + (y_f - yg_vec).^2 + z_f^2);

[Psi_gauss, ~] = compute_basis_all(xg_vec, yg_vec, opts.sim.M, opts.sim.N, opts.plate.Lx, opts.plate.Ly);

%% 6) 频率循环: 加速度 + 近场声压级
n_freq = numel(opts.sim.freq);
acc_point = zeros(n_freq, 1);
SPL_point = zeros(n_freq, 1);
p_ref = 20e-6;

for i = 1:n_freq
    w = 2*pi*opts.sim.freq(i);
    k_wave = w / c0;

    Z_plate = Z_dataset(:, :, i);
    Z_sys = zeros(size(K_sys));
    Z_sys(1:Ndof_p, 1:Ndof_p) = Z_plate;

    D_total = K_sys - w^2*M_sys + 1i*w*C_sys + 1i*w*Z_sys;

    if rcond(D_total) < 1e-15
        X = pinv(D_total) * F_vec;
    else
        X = D_total \ F_vec;
    end

    A_plate = X(1:Ndof_p);

    w_obs = h_obs * A_plate;
    a_obs = -w^2 * w_obs;
    acc_point(i) = abs(a_obs);

    vn_gauss = 1i * w * (Psi_gauss * A_plate);
    green_kernel = exp(-1i * k_wave * Rg) ./ Rg;
    p_field = (1i * w * rho0) / (2*pi) * sum(vn_gauss .* green_kernel .* wg_vec);
    SPL_point(i) = abs(p_field)/20;
    % SPL_point(i) = 20 * log10(max(abs(p_field), 1e-30) / p_ref);
end

%% 7) 输出与绘图
figure('Color', 'w', 'Name', 'Point Acceleration & Near-field SPL with Center Mass', 'Position', [100, 100, 1100, 500]);

subplot(1, 2, 1);
semilogy(opts.sim.freq, acc_point, 'b-', 'LineWidth', 1.6);
grid on;
xlabel('Frequency (Hz)');
ylabel('|a| (m/s^2)');
xlim([opts.sim.freq(1), opts.sim.freq(end)]);
if strcmpi(model_type, 'bare')
    title(sprintf('Acceleration at (%.2f, %.2f) m - BARE + %.1fkg', x_obs, y_obs, opts.point_mass.m));
else
    title(sprintf('Acceleration at (%.2f, %.2f) m - COUPLED + %.1fkg', x_obs, y_obs, opts.point_mass.m));
end

subplot(1, 2, 2);
semilogy(opts.sim.freq, SPL_point, 'r-', 'LineWidth', 1.6);
grid on;
xlabel('Frequency (Hz)');
ylabel('SPL (dB re 20\muPa)');
xlim([opts.sim.freq(1), opts.sim.freq(end)]);
if strcmpi(model_type, 'bare')
    title(sprintf('Near-field SPL at (%.2f, %.2f, %.3f) m - BARE + %.1fkg', x_f, y_f, z_f, opts.point_mass.m));
else
    title(sprintf('Near-field SPL at (%.2f, %.2f, %.3f) m - COUPLED + %.1fkg', x_f, y_f, z_f, opts.point_mass.m));
end

out.freq = opts.sim.freq(:);
out.acc_mag = acc_point;
out.SPL = SPL_point;
out.point_acc = [x_obs, y_obs];
out.point_spl = [x_f, y_f, z_f];
out.model_type = lower(model_type);
out.point_mass = opts.point_mass;
if strcmpi(model_type, 'coupled')
    out.iso_type = lower(iso_type);
end

fprintf('已完成[%s]: 板中心附加点质量 %.2f kg, 加速度观测点 (%.4f, %.4f) m, 声压观测点 (%.4f, %.4f, %.4f) m\n', ...
    upper(model_type), opts.point_mass.m, x_obs, y_obs, x_f, y_f, z_f);