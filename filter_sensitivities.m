function dc_dtopo = filter_sensitivities(dc_drho0_phys, x_tilde, H, Hs, beta, eta)
    % FILTER_SENSITIVITIES 通过链式法则，将物理密度敏度推演回设计变量拓扑敏度
    
    % 1. Heaviside 投影层的导数 d(x_phys)/d(x_tilde) (推导自论文Eq 16)
    % tanh(x) 的导数是 sech^2(x) 或者 1 - tanh^2(x)
    dx_phys_dtilde = beta * (1 - tanh(beta * (x_tilde - eta)).^2) ./ ...
                     (tanh(beta * eta) + tanh(beta * (1 - eta)));
                 
    % 当前灵敏度回传至平滑层
    dc_dtilde = dc_drho0_phys .* dx_phys_dtilde;
    
    % 2. 空间密度过滤层的导数 (应用伴随方法反推)
    dc_dtopo_vec = H * (dc_dtilde(:) ./ Hs);
    
    % 恢复为矩阵形式
    dc_dtopo = reshape(dc_dtopo_vec, size(x_tilde));
end