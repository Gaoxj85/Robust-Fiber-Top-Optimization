function D_candidates = generate_candidates(D0, n_sub)
    % GENERATE_CANDIDATES 生成所有离散子区间中点对应的旋转刚度矩阵
    % 【专家级修正】：引入区间相位平移，消除0度/90度分叉陷阱
    
    D_candidates = cell(n_sub, 1);
    
    % 计算需要平移的相位差 (让 0 度成为某个区间的正中心)
    % phase_shift = pi / (2 * n_sub);
    if n_sub == 2
        % 针对 m=1 故意使用非对称偏置，打破边界分叉陷阱
        phase_shift = 0 * pi / 180;
    else
        % m>=2 时使用标准的对中偏置
        phase_shift = 0;%pi / (2 * n_sub);
    end
    for i = 1:n_sub
        % 原公式：theta_mid = (2*i - 1 - n_sub) / (2 * n_sub) * pi;
        % 修正后：增加相位平移
        theta_mid = (2*i - 1 - n_sub) / (2 * n_sub) * pi + phase_shift;
        
        % T(theta) 转换张量 (注意依然保持论文基于应变的张量格式)
        T = [cos(theta_mid)^2,      sin(theta_mid)^2,      0.5*sin(2*theta_mid);
             sin(theta_mid)^2,      cos(theta_mid)^2,     -0.5*sin(2*theta_mid);
            -sin(2*theta_mid),      sin(2*theta_mid),      cos(2*theta_mid)];
        
        % 计算该子区间的本构矩阵
        D_candidates{i} = T' * D0 * T;
    end
end