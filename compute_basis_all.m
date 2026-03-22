function [Psi, Psi_x, Psi_y, Psi_xx, Psi_yy, Psi_xy] = compute_basis_all(x, y, M, N, a, b)
% COMPUTE_BASIS_ALL 计算所有基函数在点 (x,y) 的值及其一阶、二阶导数
% 
% 输入:
%   x, y : 积分点坐标 (列向量)
%   M, N : 截断数
%   a, b : 板长宽
%
% 输出: [N_points x N_dofs]
%   Psi   : 位移 w 的基函数
%   Psi_x : dw/dx (用于边界旋转弹簧 Kx) 的基函数
%   Psi_y : dw/dy (用于边界旋转弹簧 Ky) 的基函数
%   Psi_xx: d2w/dx2 (用于板弯曲能) 的基函数
%   Psi_yy: d2w/dy2 (用于板弯曲能) 的基函数
%   Psi_xy: d2w/dxdy (用于板弯曲能) 的基函数

    n_pts = length(x);
    
    % --- 1. 双重余弦级数部分 A_mn ---
    m = 0:M; n = 0:N;
    lam_x = m * pi / a; 
    lam_y = n * pi / b;
    
    % 预计算三角函数及其导数
    Cx = cos(x * lam_x);    Sx = -sin(x * lam_x) .* lam_x;    Cxx = -Cx .* (lam_x.^2);
    Cy = cos(y * lam_y);    Sy = -sin(y * lam_y) .* lam_y;    Cyy = -Cy .* (lam_y.^2);
    
    num_A = (M+1)*(N+1);
    
    % 预分配内存
    Psi_A    = zeros(n_pts, num_A);
    Psi_A_x  = zeros(n_pts, num_A);
    Psi_A_y  = zeros(n_pts, num_A);
    Psi_A_xx = zeros(n_pts, num_A);
    Psi_A_yy = zeros(n_pts, num_A);
    Psi_A_xy = zeros(n_pts, num_A);
    
    col = 1;
    for im = 1:length(m)
        for in = 1:length(n)
            % w = X(x)Y(y) -> wx = X'Y, wy = XY', wxx = X''Y ...
            Psi_A(:,col)    = Cx(:,im) .* Cy(:,in);
            Psi_A_x(:,col)  = Sx(:,im) .* Cy(:,in);
            Psi_A_y(:,col)  = Cx(:,im) .* Sy(:,in);
            Psi_A_xx(:,col) = Cxx(:,im) .* Cy(:,in);
            Psi_A_yy(:,col) = Cx(:,im) .* Cyy(:,in);
            Psi_A_xy(:,col) = Sx(:,im) .* Sy(:,in);
            col = col + 1;
        end
    end
    
    % --- 2. 边界辅助项 ---
    % 获取辅助函数 xi 及其一阶、二阶导数
    [xi_a, dxi_a, d2xi_a] = get_xi_funcs(x, a);
    [xi_b, dxi_b, d2xi_b] = get_xi_funcs(y, b);
    
    % --- C项: xi_b^k(y) * cos(lam_x * x) ---
    Psi_C    = []; Psi_C_x  = []; Psi_C_y  = [];
    Psi_C_xx = []; Psi_C_yy = []; Psi_C_xy = [];
    
    for k = 1:4
        base_y   = xi_b(:,k);
        base_dy  = dxi_b(:,k);
        base_ddy = d2xi_b(:,k);
        
        Psi_C    = [Psi_C,    base_y   .* Cx];
        Psi_C_x  = [Psi_C_x,  base_y   .* Sx]; % d/dx
        Psi_C_y  = [Psi_C_y,  base_dy  .* Cx]; % d/dy
        Psi_C_xx = [Psi_C_xx, base_y   .* Cxx];
        Psi_C_yy = [Psi_C_yy, base_ddy .* Cx];
        Psi_C_xy = [Psi_C_xy, base_dy  .* Sx];
    end
    
    % --- D项: xi_a^k(x) * cos(lam_y * y) ---
    Psi_D    = []; Psi_D_x  = []; Psi_D_y  = [];
    Psi_D_xx = []; Psi_D_yy = []; Psi_D_xy = [];
    
    for k = 1:4
        base_x   = xi_a(:,k);
        base_dx  = dxi_a(:,k);
        base_ddx = d2xi_a(:,k);
        
        Psi_D    = [Psi_D,    base_x   .* Cy];
        Psi_D_x  = [Psi_D_x,  base_dx  .* Cy]; % d/dx
        Psi_D_y  = [Psi_D_y,  base_x   .* Sy]; % d/dy
        Psi_D_xx = [Psi_D_xx, base_ddx .* Cy];
        Psi_D_yy = [Psi_D_yy, base_x   .* Cyy];
        Psi_D_xy = [Psi_D_xy, base_dx  .* Sy];
    end
    
    % --- 合并所有项 ---
    Psi    = [Psi_A, Psi_C, Psi_D];
    Psi_x  = [Psi_A_x, Psi_C_x, Psi_D_x];
    Psi_y  = [Psi_A_y, Psi_C_y, Psi_D_y];
    Psi_xx = [Psi_A_xx, Psi_C_xx, Psi_D_xx];
    Psi_yy = [Psi_A_yy, Psi_C_yy, Psi_D_yy];
    Psi_xy = [Psi_A_xy, Psi_C_xy, Psi_D_xy];
end