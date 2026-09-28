 % =========================================================================
% 稳健纤维拓扑优化计算效率研究 (Computational Efficiency Study)
% 算例：悬臂梁 - 不同数量的不确定荷载 (Different Numbers of Uncertain Loads)
% =========================================================================
function RobustDCP_Cantilever_Efficiency()
    clear; clc; close all;
    
    disp('===================================================================');
    disp('      Computational Efficiency Study for Robust Topology Optimization');
    disp('===================================================================');
    
    %% 1. 基本参数设置
    nelx = 200;         % 网格大小，匹配论文的 20,000 设计变量
    nely = 100;          
    volfrac = 0.4;      
    rmin = 6.0;         
    penal = 3.0;        
    penal_rho = 1.0;
    beta = 1.0;
    eta = 0.5;
    alpha = 1.0;        % 稳健因子
    m = 2;              % 纤维子区间数
    n_sub = 2^m;
    
    num_samples = 1e7;  % 蒙特卡洛样本数 (10^7)
    num_runs = 5;       % 敏度分析重复测试次数以获取稳定均值
    
    time_sampling = zeros(4, 1);
    time_sensitivity = zeros(4, 1);
    
    %% 2. 物理与材料初始化
    [D0, D_void] = init_material();
    K_basis = compute_K_basis();
    D_candidates = generate_candidates(D0, n_sub);
    [H, Hs] = prepare_filter(nelx, nely, rmin);
    
    % 初始化设计变量并进行过滤
    x_topo  = 0.5 * ones(nely, nelx);          
    x_rhoi  = 0.5 * ones(nely, nelx, m);       
    x_theta = zeros(nely, nelx);               
    [x_tilde, x_phys] = filter_variables(x_topo, H, Hs, beta, eta);
    
    % 计算刚度矩阵并组装以供后续有限元分析使用
    [sK, ~, ~] = compute_element_stiffness(x_phys, x_rhoi, x_theta, D_candidates, D_void, penal, penal_rho, K_basis);
    
    %% 3. 工况测试循环
    for num_loads = 1:4
        fprintf('\n--- Testing with %d uncertain load(s) ---\n', num_loads);
        
        % ---------------- 3.1 蒙特卡洛抽样计时 ----------------
        fprintf('Running Monte Carlo Sampling (10^7 samples)... ');
        [ximat, ximat4, t_sample] = run_sampling_efficiency(num_loads, num_samples);
        time_sampling(num_loads) = t_sample;
        fprintf('Time: %.4f seconds.\n', t_sample);
        
        % ---------------- 3.2 敏度分析单步计时 ----------------
        % 生成对应的网格和边界条件 (包括 F_basis)
        [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Cantilever_Efficiency(nelx, nely, num_loads);
        K = sparse(Iar(:,1), Iar(:,2), sK, ndof, ndof);
        K = (K + K') / 2;
        
        fprintf('Running Sensitivity Analysis (%d runs average)... ', num_runs);
        t_sens_total = 0;
        for r = 1:num_runs
            tic;
            % 1. 基位移求解 (2*num_loads 列)
            U_basis = zeros(ndof, 2*num_loads);
            U_basis(freedofs, :) = K(freedofs, freedofs) \ F_basis(freedofs, :);
            
            % 2. 基柔顺度矩阵
            C_basis = U_basis' * F_basis;
            
            % 3. 稳健刚度权重矩阵计算
            [~, ~, W_mat] = compute_robust_weights_moments(ximat, ximat4, C_basis, alpha);
            
            % 4. 特征值分解与等效位移合成
            [Q_mat, D_mat] = eig(W_mat);
            lambda = diag(D_mat);
            U_eq = U_basis * Q_mat;
            
            % 5. 各等效载荷的敏度求解与完美加权融合
            dc_drho0_phys = zeros(nely, nelx);
            for i = 1:(2*num_loads)
                [dc_rho, ~, ~] = compute_sensitivities(x_phys, x_rhoi, x_theta, U_eq(:,i), edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
                dc_drho0_phys = dc_drho0_phys + lambda(i) * dc_rho;
            end
            
            % 6. 敏度过滤
            dc_dtopo = filter_sensitivities(dc_drho0_phys, x_tilde, H, Hs, beta, eta);
            
            t_sens_total = t_sens_total + toc;
        end
        t_sens_avg = (t_sens_total / num_runs) * 1000; % 转换为毫秒
        time_sensitivity(num_loads) = t_sens_avg;
        fprintf('Time: %.2f ms.\n', t_sens_avg);
    end
    
    %% 4. 绘制双轴图并保存
    disp('Generating and saving the plot...');
    
    fig = figure('Position', [100, 100, 750, 500], 'Color', 'w', 'Visible', 'off');
    
    % 左轴：敏度分析时间 (ms)
    yyaxis left
    p1 = plot(1:4, time_sensitivity, 'o-', 'Color', [0.85, 0.33, 0.63], ...
        'LineWidth', 2.2, 'MarkerSize', 8, 'MarkerFaceColor', [0.85, 0.33, 0.63]);
    ylabel('wall-clock time [ms] (sensitivity analysis)', 'FontSize', 12, 'FontName', 'Times New Roman');
    ylim([0, 20000]);
    yticks(0:4000:20000);
    ax = gca;
    ax.YAxis(1).Exponent = 0; % 消除 10^4 科学记数法指数，避免与标题重叠
    ax.YAxis(1).Color = [0.85, 0.33, 0.63];
    grid on;
    set(ax, 'GridLineStyle', ':', 'GridAlpha', 0.4);
    
    % 右轴：抽样时间 (s)
    yyaxis right
    p2 = plot(1:4, time_sampling, 's-', 'Color', [0.47, 0.67, 0.19], ...
        'LineWidth', 2.2, 'MarkerSize', 8, 'MarkerFaceColor', [0.47, 0.67, 0.19]);
    ylabel('wall-clock time [s] (sampling)', 'FontSize', 12, 'FontName', 'Times New Roman');
    ylim([0, 14]);
    yticks(0:2:14);
    ax.YAxis(2).Color = [0.47, 0.67, 0.19];
    
    % X轴设置
    xlabel('number of uncertain loads', 'FontSize', 12, 'FontName', 'Times New Roman');
    xlim([0, 5]);
    xticks(0:5);
    
    % 标题：增加垂直间距，彻底消除重叠
    title({'Wall-clock times recorded with different numbers of uncertain loads', ''}, ...
        'FontSize', 13, 'FontWeight', 'bold', 'FontName', 'Times New Roman');
    
    % 图例设置
    legend([p1, p2], {'Sensitivity analysis (left axis)', 'Monte Carlo sampling (right axis)'}, ...
        'Location', 'northwest', 'FontSize', 10.5, 'FontName', 'Times New Roman', 'Box', 'on', 'LineWidth', 1);
    
    % 边距与字体精细微调，防止右侧标签被裁剪
    set(ax, 'FontSize', 11, 'FontName', 'Times New Roman', 'LineWidth', 1.2);
    set(ax, 'Position', [0.14, 0.13, 0.72, 0.72]);
    
    % 保存图片到所有目标文件夹，并保存数据缓存
    dirs = {'pdf_results', '四荷载算例', fullfile('latex', 'english', '结果图修改', '悬臂梁多荷载')};
    for d = 1:length(dirs)
        if ~exist(dirs{d}, 'dir')
            mkdir(dirs{d});
        end
        exportgraphics(fig, fullfile(dirs{d}, 'efficiency_study.png'), 'Resolution', 300);
    end
    save('pdf_results/efficiency_data.mat', 'time_sensitivity', 'time_sampling');
    disp('Figure saved successfully to all target directories.');
end

%% ================= 子函数 1: 专用的网格与边界条件生成函数 ================= %%
function [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Cantilever_Efficiency(nelx, nely, num_loads)
    ndof = 2 * (nelx + 1) * (nely + 1);
    
    % 左侧固定
    fixednodes = 1:(nely+1);
    fixeddofs = [2*fixednodes-1, 2*fixednodes];
    freedofs = setdiff(1:ndof, fixeddofs);
    
    % 定义不同位置 of 受力点
    top_right_node = nelx*(nely+1) + 1;
    bottom_right_node = (nelx+1)*(nely+1);
    top_mid_node = round(nelx/2)*(nely+1) + 1;
    bottom_mid_node = (round(nelx/2)+1)*(nely+1);
    
    load_nodes = [];
    if num_loads >= 1, load_nodes = [load_nodes, top_right_node]; end
    if num_loads >= 2, load_nodes = [load_nodes, bottom_right_node]; end
    if num_loads >= 3, load_nodes = [load_nodes, top_mid_node]; end
    if num_loads >= 4, load_nodes = [load_nodes, bottom_mid_node]; end
    
    % 每一个荷载节点对应 x 和 y 两个自由度，所以共 2*num_loads 列
    row_indices = [];
    col_indices = [];
    vals = [];
    for i = 1:num_loads
        node = load_nodes(i);
        row_indices = [row_indices, 2*node-1, 2*node];
        col_indices = [col_indices, 2*i-1, 2*i];
        vals = [vals, 1, 1];
    end
    
    F_basis = sparse(row_indices, col_indices, vals, ndof, 2*num_loads);
    
    nodenrs = reshape(1:(1+nelx)*(1+nely), 1+nely, 1+nelx);
    edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1, nelx*nely, 1);
    edofMat = repmat(edofVec, 1, 8) + repmat([0 1 2*nely+[2 3 0 1] -2 -1], nelx*nely, 1);
    iK = reshape(kron(edofMat,ones(8,1))', 64*nelx*nely, 1);
    jK = reshape(kron(edofMat,ones(1,8))', 64*nelx*nely, 1);
    Iar = [iK, jK];
end

%% ================= 子函数 2: 高效向量化的蒙特卡洛抽样 ================= %%
function [ximat, ximat4, t_sample] = run_sampling_efficiency(num_loads, num_samples)
    tic;
    % 荷载幅值服从 N(1.0, 0.1^2) 的独立正态分布
    h = normrnd(1.0, 0.1, num_samples, num_loads);
    
    N_vars = 2 * num_loads;
    Xi_mat = zeros(num_samples, N_vars);
    
    % 荷载方向严格对应文献 Fig. 5(a):
    % F1 (右上): 向上 (+Y)
    % F2 (右下): 向下 (-Y)
    % F3 (上中): 向上 (+Y)
    % F4 (下中): 向下 (-Y)
    signs = [1, -1, 1, -1];
    for i = 1:num_loads
        Xi_mat(:, 2*i) = signs(i) * h(:, i); % 偶数列为 Y 自由度
    end
    
    % 计算二阶矩
    ximat = (Xi_mat' * Xi_mat) / num_samples;
    
    % 仅对非零分量（偶数列）计算四阶矩，以节省时间和内存
    active_idx = 2:2:N_vars;
    ximat4 = zeros(N_vars, N_vars, N_vars, N_vars);
    
    for II = active_idx
        val_I = Xi_mat(:, II);
        for JJ = active_idx
            val_IJ = val_I .* Xi_mat(:, JJ);
            for KK = active_idx
                val_IJK = val_IJ .* Xi_mat(:, KK);
                for LL = active_idx
                    ximat4(II, JJ, KK, LL) = sum(val_IJK .* Xi_mat(:, LL));
                end
            end
        end
    end
    ximat4 = ximat4 / num_samples;
    t_sample = toc;
end

%% ================= 子函数 3: 稳健柔顺度权重矩阵计算 ================= %%
function [mean_C, std_C, W_mat] = compute_robust_weights_moments(ximat, ximat4, C_basis, alpha)
    mean_C = sum(sum(ximat .* C_basis));
    
    var_C = 0.0;
    N_vars = size(C_basis, 1);
    W_sigma_temp = zeros(N_vars, N_vars);
    
    for II = 1:N_vars
        for JJ = 1:N_vars
            for KK = 1:N_vars
                for LL = 1:N_vars
                    moment_diff = ximat4(II,JJ,KK,LL) - ximat(II,JJ)*ximat(KK,LL);
                    var_C = var_C + moment_diff * C_basis(II,JJ) * C_basis(KK,LL);
                    W_sigma_temp(II,JJ) = W_sigma_temp(II,JJ) + moment_diff * C_basis(KK,LL);
                end
            end
        end
    end
    
    std_C = sqrt(max(0, var_C));
    if std_C > 1e-8
        W_mat = ximat + (alpha / std_C) * W_sigma_temp;
    else
        W_mat = ximat; 
    end
    W_mat = (W_mat + W_mat') / 2;
end
