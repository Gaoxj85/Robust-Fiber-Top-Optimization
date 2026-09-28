function [x_topo_new, x_rhoi_new, x_theta_new, mma_state] = update_variables_mma(...
    x_topo, x_rhoi, x_theta, dc_dtopo, dc_drhoi, dc_dtheta, ...
    v, dv_dtopo, dv_drhoi, dv_dtheta, volfrac, n_sub, iter, mma_state,f0val)
    % UPDATE_VARIABLES_MMA 打包变量调用 MMA 并解析返回结果
    
    [nely, nelx, m] = size(x_rhoi);
    N_topo = nely * nelx;
    N_rhoi = nely * nelx * m;
    N_theta = nely * nelx;
    
    % 1. 展平变量
    xval = [x_topo(:); x_rhoi(:); x_theta(:)];
    
    % 2. 目标函数敏度拼装 (MMA求最小化)
    df0dx = [dc_dtopo(:); dc_drhoi(:); dc_dtheta(:)];
    
    % 3. 约束函数及其敏度拼装 (约束格式：g(x) <= 0)
    % 这里是体积约束： v/volfrac - 1 <= 0 (增加缩放以提高数值稳定性)
    fval = v / volfrac - 1.0;
    dfdx = [dv_dtopo(:); dv_drhoi(:); dv_dtheta(:)]' / volfrac;
    
    % 4. 提取或初始化 MMA 状态
    n_mma = length(xval);
    m_mma = 1;
    if iter == 1
        mma_state.xold1 = xval;
        mma_state.xold2 = xval;
        mma_state.low = zeros(n_mma, 1);
        mma_state.upp = zeros(n_mma, 1);
    end
    % ================= 核心修复：定义运动极限 (Move Limits) =================
    move_rho = 0.1; % 拓扑和子区间变量的单步最大变化量
    theta_bound = pi / (2 * n_sub); % 角度的物理绝对边界
    move_theta = 0.2 * theta_bound; % 角度变量的单步最大变化量
    
    % 拼装全向量的单步运动步长
    move_vector = [move_rho * ones(N_topo, 1); 
                   move_rho * ones(N_rhoi, 1); 
                   move_theta * ones(N_theta, 1)];
               
    % 5. 组装变量绝对物理边界 
    abs_min = [zeros(N_topo, 1); zeros(N_rhoi, 1); -theta_bound * ones(N_theta, 1)];
    abs_max = [ones(N_topo, 1);  ones(N_rhoi, 1);   theta_bound * ones(N_theta, 1)];
    
    % 动态计算传递给 MMA 的最终边界 (绝对边界与运动包络的交集)
    xmin = max(abs_min, xval - move_vector);
    xmax = min(abs_max, xval + move_vector);



    % % 5. 组装变量边界 (论文定义角度范围为 [-pi/2n, pi/2n])
    % theta_bound = pi / (2 * n_sub);
    % xmin = [zeros(N_topo, 1); zeros(N_rhoi, 1); -theta_bound * ones(N_theta, 1)];
    % xmax = [ones(N_topo, 1);  ones(N_rhoi, 1);   theta_bound * ones(N_theta, 1)];
    
    % MMA 参数设置
    a0 = 1; a = 0; c_mma = 1000; d = 0;
    
    % 6. 调用核心 mmasub 函数 (需确保 mmasub.m 在路径下)
    [xmma, ~, ~, ~, ~, ~, ~, ~, ~, mma_state.low, mma_state.upp] = ...
        mmasub(m_mma, n_mma, iter, xval, xmin, xmax, ...
               mma_state.xold1, mma_state.xold2, ...
               f0val, df0dx, fval, dfdx, mma_state.low, mma_state.upp, a0, a, c_mma, d);

           
    % 更新历史
    mma_state.xold2 = mma_state.xold1;
    mma_state.xold1 = xval;
    
    % 7. 解析结果，重构矩阵维度
    x_topo_new  = reshape(xmma(1 : N_topo), nely, nelx);
    x_rhoi_new  = reshape(xmma(N_topo + 1 : N_topo + N_rhoi), nely, nelx, m);
    x_theta_new = reshape(xmma(N_topo + N_rhoi + 1 : end), nely, nelx);
end