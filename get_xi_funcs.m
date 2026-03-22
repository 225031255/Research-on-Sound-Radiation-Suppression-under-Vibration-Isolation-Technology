function [val, d1, d2] = get_xi_funcs(z, L)
% GET_XI_FUNCS 严格依据文献实现的辅助函数 (Image 03305e.png)
% z: 坐标, L: 边长
% 输出: 函数值, 一阶导, 二阶导 [N x 4]

    val = zeros(length(z), 4);
    d1  = zeros(length(z), 4);
    d2  = zeros(length(z), 4);
    
    arg1 = (pi * z) / (2 * L);
    arg2 = (3 * pi * z) / (2 * L);
    k1 = pi/(2*L);   k2 = 3*pi/(2*L);
    
    % k=1: Sine combo
    c1 = 9*L/(4*pi); c2 = -L/(12*pi);
    val(:,1) = c1*sin(arg1) + c2*sin(arg2);
    d1(:,1)  = c1*k1*cos(arg1) + c2*k2*cos(arg2);
    d2(:,1)  = -c1*k1^2*sin(arg1) - c2*k2^2*sin(arg2);
    
    % k=2: Cosine combo
    c1 = -9*L/(4*pi); c2 = -L/(12*pi);
    val(:,2) = c1*cos(arg1) + c2*cos(arg2);
    d1(:,2)  = -c1*k1*sin(arg1) - c2*k2*sin(arg2);
    d2(:,2)  = -c1*k1^2*cos(arg1) - c2*k2^2*cos(arg2);
    
    % k=3: Higher Sine
    c1 = L^3/(pi^3); c2 = -L^3/(3*pi^3);
    val(:,3) = c1*sin(arg1) + c2*sin(arg2);
    d1(:,3)  = c1*k1*cos(arg1) + c2*k2*cos(arg2);
    d2(:,3)  = -c1*k1^2*sin(arg1) - c2*k2^2*sin(arg2);
    
    % k=4: Higher Cosine
    c1 = -L^3/(pi^3); c2 = -L^3/(3*pi^3);
    val(:,4) = c1*cos(arg1) + c2*cos(arg2);
    d1(:,4)  = -c1*k1*sin(arg1) - c2*k2*sin(arg2);
    d2(:,4)  = -c1*k1^2*cos(arg1) - c2*k2^2*cos(arg2);
end