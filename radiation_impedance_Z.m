function [Zjw, Rjw_coup, Xjw_coup] = radiation_impedance_Z(freq, Phi_mat, pts, dA, rho0, c0)
% RADIATION_IMPEDANCE_Z 计算声辐射阻抗矩阵 Z(w) = R(w) + iX(w)
% 基于 Li (JSV 2001) 方法:
%   - 使用 Rayleigh 积分核 e^{-ikr}/r
%   - 自项 (对角线) 使用单元解析平均 (等效圆盘) 避免奇异性
%   - 计算全耦合矩阵 (Full Coupling)
%
% 输入:
%   freq    : 当前计算频率 (Hz) [Scalar]
%   Phi_mat : 模态在网格点上的值 [N_pts x N_modes]
%   pts     : 网格点坐标 [N_pts x 2]
%   dA      : 面元面积
%   rho0, c0: 空气密度与声速
%
% 输出:
%   Zjw      : [N_modes x N_modes] 复阻抗矩阵
%   Rjw_coup : 实部 (辐射阻)
%   Xjw_coup : 虚部 (辐射抗)

    M = size(Phi_mat, 2);
    w = 2 * pi * freq;
    k = w / c0;

    % 1. 距离矩阵
    Dx = pts(:,1) - pts(:,1)'; 
    Dy = pts(:,2) - pts(:,2)'; 
    rr = sqrt(Dx.^2 + Dy.^2 + eps); % eps 防止除零，但主要靠下面的解析修正

    % 2. 单元解析平均 (Analytical Averaging for Self-Term)
    % 等面积圆盘半径 a_e = sqrt(dA / pi)
    ae = sqrt(dA / pi);

    % --- 计算 K_sin (对应辐射阻 R) ---
    % Off-diagonal: sin(kr)/r
    Ksin = sin(k * rr) ./ rr;
    % Diagonal: 2/(ae^2 * k) * (1 - cos(k*ae))
    % Limit k->0: 1/ae (No, wait. sin(x)/x -> 1. 1-cos(x) -> x^2/2. Term -> 2/ae^2/k * k^2*ae^2/2 = k. Correct?)
    diag_sin = (2 / (ae^2 * k)) * (1 - cos(k * ae));
    Ksin(1:size(Ksin,1)+1:end) = diag_sin;

    % --- 计算 K_cos (对应辐射抗 X) ---
    % Off-diagonal: cos(kr)/r
    Kcos = cos(k * rr) ./ rr;
    % Diagonal: 2/(ae^2) * (sin(k*ae)/k)
    diag_cos = (2 / (ae^2)) * (sin(k * ae) / k);
    Kcos(1:size(Kcos,1)+1:end) = diag_cos;

    % 3. 组装阻抗矩阵
    % Coefficient: w * rho0 / (2*pi)
    coeff = w * rho0 / (2 * pi);

    % R (Resistance)
    % SR = Phi' * Ksin * Phi * dA^2
    SR = Phi_mat' * Ksin * Phi_mat * dA^2;
    Rjw_coup = coeff * symm_real(SR);
    % PSD Projection (Optional but good for stability)
    Rjw_coup = project_psd(Rjw_coup);

    % X (Reactance)
    % SX = Phi' * Kcos * Phi * dA^2
    SX = Phi_mat' * Kcos * Phi_mat * dA^2;
    Xjw_coup = coeff * symm_real(SX);

    % Complex Impedance
    Zjw = Rjw_coup + 1i * Xjw_coup;
end

% ---- Helpers ----
function A = symm_real(A)
    A = real((A + A') / 2); 
end

function A = project_psd(A)
    [V, D] = eig((A + A') / 2);
    d = real(diag(D));
    d = max(d, 0); % 强制非负特征值
    A = V * diag(d) * V';
    A = (A + A') / 2;
end