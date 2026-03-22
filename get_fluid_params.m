function opts = get_fluid_params(opts)
% 自动填充流体参数
    switch lower(opts.fluid.type)
        case 'air'
            opts.fluid.rho0 = 1.21;
            opts.fluid.c0   = 343;
        case 'water'
            opts.fluid.rho0 = 1000;
            opts.fluid.c0   = 1500;
        otherwise
            error('Unknown fluid type. Use "Air" or "Water".');
    end
end