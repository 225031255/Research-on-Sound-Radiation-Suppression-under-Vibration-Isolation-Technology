function [Kp, Mp] = build_structure_matrices(p, BCs, M, N, ng)
% 构建板的刚度与质量矩阵
% 基于高斯积分计算定积分
    [gx, wx] = gauss_points(ng, 0, p.Lx);
    [gy, wy] = gauss_points(ng, 0, p.Ly);
    [Gx, Gy] = meshgrid(gx, gy);

    % 面积微元权重
    W_vec = (wx .* wy')'; W_vec = W_vec(:);
    
    [Psi, ~, ~, Pxx, Pyy, Pxy] = compute_basis_all(Gx(:), Gy(:), M, N, p.Lx, p.Ly);
    
    % Mass  M = rho *h *(Psi)^T *diag(W) *Psi 
    Mp = (p.rho * p.h) * (Psi' * (W_vec .* Psi));
    
    % Stiffness (Bending + Complex Damping)
    D = p.E * p.h^3 / (12*(1-p.nu^2)) * (1 + 1i*p.eta);
    Kp_bend = D * ( (Pxx'*(W_vec.*Pxx)) + (Pyy'*(W_vec.*Pyy)) + ...
        2*p.nu*(Pxx'*(W_vec.*Pyy)) + 2*(1-p.nu)*(Pxy'*(W_vec.*Pxy)) );
    
    % Boundary Stiffness 取四条边线进行线积分上的高斯点。
    Kp_bound = compute_boundary_stiffness(BCs, M, N, p.Lx, p.Ly, ng);
    
    Kp = Kp_bend + Kp_bound;
end