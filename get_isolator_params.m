function iso = get_isolator_params(type, plate)
% 定义隔振器参数
    iso.pos = [plate.Lx/2, plate.Ly/2]; % 默认居中

    switch lower(type)
        case 'qzs'
            iso.m = 1.72; iso.f0 = 8; iso.xi = 0.1;
        case 'liner'
            iso.m = 1.72; iso.f0 = 20; iso.xi = 0.1;
        case 'none' % 纯板对比用
            iso.m = 0; iso.f0 = 0; iso.xi = 0;
        otherwise
            iso.m = 1.0; iso.f0 = 10; iso.xi = 0.05;
    end
    
    % 自动计算 k, c
    iso.k = iso.m * (2 * pi * iso.f0)^2;
    iso.c = 2 * iso.xi * sqrt(iso.k * iso.m);
end