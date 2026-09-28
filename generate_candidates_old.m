function D_candidates = generate_candidates_old(D0, n_sub)
    % GENERATE_CANDIDATES 生成所有离散子区间中点对应的旋转刚度矩阵
    D_candidates = cell(n_sub, 1);
    
    for i = 1:n_sub
        % Eq (6): 确定第 i 个子区间的中心旋转角 (原论文公式的离散部分)
        theta_mid = (2*i - 1 - n_sub) / (2 * n_sub) * pi;
        
        % Eq (2): 转换张量 T(theta)
        T = [cos(theta_mid)^2,      sin(theta_mid)^2,      0.5*sin(2*theta_mid);
             sin(theta_mid)^2,      cos(theta_mid)^2,     -0.5*sin(2*theta_mid);
            -sin(2*theta_mid),      sin(2*theta_mid),      cos(2*theta_mid)];
        
        % 计算该子区间的本构矩阵 (注意此处应用了 T^T * D0 * T)
        D_candidates{i} = T' * D0 * T;
    end
end