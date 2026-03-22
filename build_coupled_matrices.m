function [K_sys, M_sys, C_sys] = build_coupled_matrices(Kp, Mp, h, iso)
% 组装板+隔振器总矩阵
    M_sys = blkdiag(Mp, iso.m);
    
    % 耦合项: [k hh' -kh; -kh' k]
    K_couple = iso.k * [h*h', -h; -h', 1];
    K_sys = blkdiag(Kp, 0) + K_couple;
    
    % 阻尼项 (仅隔振器物理阻尼)
    C_couple = iso.c * [h*h', -h; -h', 1];
    C_sys = zeros(size(K_sys));
    C_sys = C_sys + C_couple;
end