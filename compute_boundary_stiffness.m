function K_bound = compute_boundary_stiffness(BCs, M, N, Lx, Ly, ng)
    num_dof = (M+1)*(N+1) + 4*(M+1) + 4*(N+1);
    K_bound = zeros(num_dof);
    [gx, wx] = gauss_points(ng, 0, Lx); [gy, wy] = gauss_points(ng, 0, Ly);
    
    % Helper to add edge stiffness
    add_edge = @(K, k_t, k_r, P, Pn, w) K + k_t*(P'*(w.*P)) + k_r*(Pn'*(w.*Pn));
    
    % x=0
    [P, Px] = compute_basis_all(zeros(size(gy)), gy, M, N, Lx, Ly);
    K_bound = add_edge(K_bound, BCs.kx0, BCs.Kx0, P, Px, wy);
    % x=Lx
    [P, Px] = compute_basis_all(Lx*ones(size(gy)), gy, M, N, Lx, Ly);
    K_bound = add_edge(K_bound, BCs.kxa, BCs.Kxa, P, Px, wy);
    % y=0
    [P, ~, Py] = compute_basis_all(gx, zeros(size(gx)), M, N, Lx, Ly);
    K_bound = add_edge(K_bound, BCs.ky0, BCs.Ky0, P, Py, wx);
    % y=Ly
    [P, ~, Py] = compute_basis_all(gx, Ly*ones(size(gx)), M, N, Lx, Ly);
    K_bound = add_edge(K_bound, BCs.kyb, BCs.Kyb, P, Py, wx);
end