function [v, dv_dtopo, dv_drhoi, dv_dtheta] = compute_volume_constraints(x_phys, x_tilde, H, Hs, beta, eta, m)
    % COMPUTE_VOLUME_CONSTRAINTS 计算当前体积分数及其对所有变量的敏度
    [nely, nelx] = size(x_phys);
    
    % 当前体积分数
    v = mean(x_phys(:)); 
    
    % 1. 对物理密度的敏度
    dv_dphys = ones(nely, nelx) / (nelx * nely);
    
    % 2. 链式反演：通过投影与过滤层 (与柔度敏度逻辑完全一致)
    dx_phys_dtilde = beta * (1 - tanh(beta * (x_tilde - eta)).^2) ./ ...
                     (tanh(beta * eta) + tanh(beta * (1 - eta)));
    dv_dtilde = dv_dphys .* dx_phys_dtilde;
    
    dv_dtopo_vec = H * (dv_dtilde(:) ./ Hs);
    dv_dtopo = reshape(dv_dtopo_vec, nely, nelx);
    
    % 3. 体积与材料方向无关，敏度为 0
    dv_drhoi = zeros(nely, nelx, m);
    dv_dtheta = zeros(nely, nelx);
end