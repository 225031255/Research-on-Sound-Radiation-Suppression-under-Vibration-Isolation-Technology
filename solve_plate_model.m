function res = solve_plate_model(opts, Z_dataset)
% 输入: opts, Z_dataset

    p = opts.plate; sim = opts.sim; 
    
    [Kp, Mp] = build_structure_matrices(p, opts.BCs, sim.M, sim.N, sim.n_grid);
    [h_vec, ~] = compute_basis_all(opts.exc.pos(1), opts.exc.pos(2), sim.M, sim.N, p.Lx, p.Ly);
    F_vec = opts.exc.amp * h_vec';
    
    n_freq = length(sim.freq);
    res.freq = sim.freq; 
    res.disp_plate_center = zeros(n_freq,1); 
    res.SWL = zeros(n_freq,1);
    
    for i = 1:n_freq
        w = 2*pi*sim.freq(i);
        
        % A. 直接读取 Z 矩阵
        Z_rad = Z_dataset(:, :, i);
        
        D_total = Kp - w^2*Mp + 1i*w*Z_rad;
        
        if rcond(D_total)<1e-15, X=pinv(D_total)*F_vec; else, X=D_total\F_vec; end
        
        res.disp_plate_center(i) = h_vec * X;
        v = 1i*w*X;
        res.SWL(i) = 10*log10(max(0.5*real(v'*Z_rad*v), 1e-18)/1e-12);
    end
end