function [x, w] = gauss_points(N, a, b)
% GAUSS_POINTS 生成 [a, b] 区间上的 Gauss-Legendre 积分点和权重
% N: 积分点数量
% a, b: 积分区间上下限

    % 标准区间 [-1, 1] 的点和权重 (Golub-Welsch algorithm)
    beta = .5 ./ sqrt(1-(2*(1:N-1)).^(-2));
    T = diag(beta,1) + diag(beta,-1);
    [V, D] = eig(T);
    x_iso = diag(D); 
    [x_iso, i] = sort(x_iso);
    w_iso = 2 * V(1,i).^2;
    
    % 映射到 [a, b]
    x = (a+b)/2 + (b-a)/2 * x_iso;
    w = (b-a)/2 * w_iso';
end