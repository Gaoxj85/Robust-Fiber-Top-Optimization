% =========================================================================
% 稳健纤维拓扑优化 (Robust Topology Optimization with Continuous Fibers)
% 四种荷载工况的优化设计求解与图像保存 (Optimized Designs for 4 Load Cases)
% =========================================================================
function RobustDCP_Cantilever_OptimizeAll()
    clear; clc; close all;
    
    disp('===================================================================');
    disp('      Optimizing Cantilever Designs for 4 Load Cases');
    disp('===================================================================');
    
    %% 1. 基本参数设置
    nelx = 200;         % 使用 100x50 网格，兼顾计算精度与收敛速度
    nely = 100;          
    volfrac = 0.4;      
    rmin = 6.0;         
    penal = 3.0;        
    penal_rho = 1.0;
    eta = 0.5;
    alpha = 1.0;        % 稳健因子
    m = 2;              % 纤维子区间数
    n_sub = 2^m;
    max_loop = 250;     % 限制最大迭代步数，保证在合理时间内跑完
    
    num_samples = 1e7;  % 蒙特卡洛样本数 (10^7)
    
    %% 2. 物理与材料初始化
    [D0, D_void] = init_material();
    
    K_basis = compute_K_basis();
    D_candidates = generate_candidates(D0, n_sub);
    [H, Hs] = prepare_filter(nelx, nely, rmin);
    
    % 确保存储文件夹存在
    if ~exist('pdf_results', 'dir')
        mkdir('pdf_results');
    end
    
    % 存储 4 个工况的所有优化结果与图像
    all_results = struct();
    img_smooth = cell(4, 1);
    img_streamline = cell(4, 1);
    
    %% 3. 工况优化循环
    for num_loads = 1:4
        fprintf('\n===================================================\n');
        fprintf('     Starting Optimization for Case with %d Load(s)\n', num_loads);
        fprintf('===================================================\n');
        
        % 3.1 蒙特卡洛抽样计算矩
        fprintf('Step 1: Calculating moments (10^7 samples)... ');
        [ximat, ximat4] = run_sampling_efficiency(num_loads, num_samples);
        fprintf('Done.\n');
        
        % 3.2 生成对应的网格和边界条件 (包括 F_basis)
        [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Cantilever_Efficiency(nelx, nely, num_loads);
        
        % 3.3 初始化设计变量与优化状态
        x_topo  = 0.5 * ones(nely, nelx);          
        x_rhoi  = 0.5 * ones(nely, nelx, m);       
        x_theta = zeros(nely, nelx);               
        c_history   = zeros(max_loop, 1);
        mu_history  = zeros(max_loop, 1);
        std_history = zeros(max_loop, 1);
        vol_history = zeros(max_loop, 1);
        mma_state = struct();
        
        % 3.4 优化主循环
        fprintf('Step 2: Running Topology Optimization...\n');
        final_iter = max_loop;
        for iter = 1:max_loop
            beta = min(8.0, 1.0 + 7.0 * ((iter - 1) / 100));
            
            % 过滤与刚度组装
            [x_tilde, x_phys] = filter_variables(x_topo, H, Hs, beta, eta);
            [sK, ~, ~] = compute_element_stiffness(x_phys, x_rhoi, x_theta, D_candidates, D_void, penal, penal_rho, K_basis);
            
            K = sparse(Iar(:,1), Iar(:,2), sK, ndof, ndof);
            K = (K + K') / 2;
            
            % 基位移求解 (2*num_loads 列)
            N_vars = 2 * num_loads;
            U_basis = zeros(ndof, N_vars);
            U_basis(freedofs, :) = K(freedofs, freedofs) \ F_basis(freedofs, :);
            C_basis = U_basis' * F_basis;
            
            % 稳健刚度权重矩阵计算
            [mean_C, std_C, W_mat] = compute_robust_weights_moments(ximat, ximat4, C_basis, alpha);
            c = mean_C + alpha * std_C; 
            c_history(iter)   = c;
            mu_history(iter)  = mean_C;
            std_history(iter) = std_C;
            
            % 特征值分解与等效位移合成
            [Q_mat, D_mat] = eig(W_mat);
            lambda = diag(D_mat);
            U_eq = U_basis * Q_mat;
            
            % 敏度求解与加权融合
            dc_drho0_phys = zeros(nely, nelx);
            dc_drhoi      = zeros(nely, nelx, m);
            dc_dtheta     = zeros(nely, nelx);
            for i = 1:N_vars
                [dc_rho, dc_rhoi, dc_theta] = compute_sensitivities(x_phys, x_rhoi, x_theta, U_eq(:,i), edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
                dc_drho0_phys = dc_drho0_phys + lambda(i) * dc_rho;
                dc_drhoi      = dc_drhoi      + lambda(i) * dc_rhoi;
                dc_dtheta     = dc_dtheta     + lambda(i) * dc_theta;
            end
            
            % 过滤敏度
            dc_dtopo = filter_sensitivities(dc_drho0_phys, x_tilde, H, Hs, beta, eta);
            [v, dv_dtopo, dv_drhoi, dv_dtheta] = compute_volume_constraints(x_phys, x_tilde, H, Hs, beta, eta, m);
            vol_history(iter) = v;
            
            % MMA 更新
            [x_topo, x_rhoi, x_theta, mma_state] = update_variables_mma(...
                x_topo, x_rhoi, x_theta, dc_dtopo, dc_drhoi, dc_dtheta, ...
                v, dv_dtopo, dv_drhoi, dv_dtheta, volfrac, n_sub, iter, mma_state, c);
            
            [is_converged, err_val] = check_convergence(c_history);
            
            if mod(iter, 20) == 0 || iter == 1 || is_converged
                fprintf('  It.:%3d | Obj.: %8.2f | Vol.: %5.3f | err: %6.4f\n', iter, c, v, err_val);
            end
            
            if is_converged
                fprintf('  Converged at iteration %d.\n', iter);
                final_iter = iter;
                break;
            end
        end
        
        % 3.5 后处理与单独 PDF 导出
        fprintf('Step 3: Post-processing and exporting individual PDF results for Case %d...\n', num_loads);
        label_str = sprintf('Case %d: \\mu(C) = %.2f, \\sigma(C) = %.2f, c = %.2f', num_loads, mean_C, std_C, c);
        
        % (1) 平滑边界图并导出 PDF
        [~, ls_threshold] = post_process_smooth(x_phys, x_rhoi, x_theta, m);
        fig_smooth = gcf;
        hx1 = xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 14, 'FontName', 'Times New Roman', 'Color', 'k');
        set(hx1, 'Visible', 'on');
        drawnow;
        img_smooth{num_loads} = frame2im(getframe(fig_smooth));
        saveas(fig_smooth, sprintf('pdf_results/Cantilever_Case%d_Smooth.png', num_loads));
        exportgraphics(fig_smooth, sprintf('pdf_results/Cantilever_Case%d_Smooth.pdf', num_loads), 'ContentType', 'vector');
        close(fig_smooth);
        
        % (2) 流线提取并导出 PDF
        post_process_streamline(x_phys, x_rhoi, x_theta, m, ls_threshold, num_loads);
        fig_streamline = gcf;
        hx2 = xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 14, 'FontName', 'Times New Roman', 'Color', 'k');
        set(hx2, 'Visible', 'on');
        drawnow;
        img_streamline{num_loads} = frame2im(getframe(fig_streamline));
        saveas(fig_streamline, sprintf('pdf_results/Cantilever_Case%d_Streamline.png', num_loads));
        exportgraphics(fig_streamline, sprintf('pdf_results/Cantilever_Case%d_Streamline.pdf', num_loads), 'ContentType', 'vector');
        close(fig_streamline);
        
        % (3) 该算例的收敛历程图并导出 PDF
        fig_single_conv = figure('Color', 'w', 'Position', [100, 100, 650, 420], 'Visible', 'off');
        yyaxis left
        plot(1:final_iter, c_history(1:final_iter), 'k-', 'LineWidth', 2, 'DisplayName', 'Obj c');
        hold on;
        plot(1:final_iter, mu_history(1:final_iter), 'b--', 'LineWidth', 1.5, 'DisplayName', '\mu(C)');
        plot(1:final_iter, std_history(1:final_iter), 'r-.', 'LineWidth', 1.5, 'DisplayName', '\sigma(C)');
        ylabel('Objective Value', 'FontSize', 11);
        ax_c = gca; ax_c.YAxis(1).Color = 'k';
        yyaxis right
        plot(1:final_iter, vol_history(1:final_iter), 'Color', [0.25, 0.45, 0.10], 'LineWidth', 1.5, 'DisplayName', 'VolFrac');
        ylabel('Volume Fraction', 'FontSize', 11);
        ax_c.YAxis(2).Color = [0.25, 0.45, 0.10];
        xlabel('Iteration Number', 'FontSize', 11);
        title(sprintf('Case %d Convergence History', num_loads), 'FontSize', 12, 'FontWeight', 'bold');
        legend('Location', 'northeast', 'FontSize', 10);
        grid on;
        exportgraphics(fig_single_conv, sprintf('pdf_results/Cantilever_Case%d_Conv.pdf', num_loads), 'ContentType', 'vector');
        saveas(fig_single_conv, sprintf('pdf_results/Cantilever_Case%d_Conv.png', num_loads));
        close(fig_single_conv);
        
        % (4) 该算例的综合结果单页独立 PDF (包含平滑拓扑 + 连续纤维流线)
        fig_case_result = figure('Color', 'w', 'Position', [100, 100, 900, 700], 'Visible', 'off');
        subplot(2, 1, 1);
        imshow(img_smooth{num_loads});
        title(sprintf('Case %d: Optimized Topology & Fiber Directions', num_loads), 'FontSize', 12, 'FontWeight', 'bold');
        subplot(2, 1, 2);
        imshow(img_streamline{num_loads});
        title(sprintf('Case %d: Reconstructed Fiber Streamlines', num_loads), 'FontSize', 12, 'FontWeight', 'bold');
        sgtitle(label_str, 'FontSize', 14, 'FontWeight', 'bold');
        exportgraphics(fig_case_result, sprintf('pdf_results/Cantilever_Case%d.pdf', num_loads), 'ContentType', 'image');
        saveas(fig_case_result, sprintf('pdf_results/Cantilever_Case%d.png', num_loads));
        close(fig_case_result);
        
        % 保存各工况的数据
        all_results(num_loads).x_phys = x_phys;
        all_results(num_loads).x_rhoi = x_rhoi;
        all_results(num_loads).x_theta = x_theta;
        all_results(num_loads).ls_threshold = ls_threshold;
        all_results(num_loads).c_history = c_history(1:final_iter);
        all_results(num_loads).mu_history = mu_history(1:final_iter);
        all_results(num_loads).std_history = std_history(1:final_iter);
        all_results(num_loads).vol_history = vol_history(1:final_iter);
        all_results(num_loads).c_final = c_history(final_iter);
        all_results(num_loads).mean_C = mean_C;
        all_results(num_loads).std_C = std_C;
        
        fprintf('Successfully exported all individual PDFs for Case %d.\n', num_loads);
    end
    
    %% 4. 保存全部计算数据 (.mat)
    save('pdf_results/Cantilever_4Cases_Results.mat', 'all_results', 'nelx', 'nely', 'volfrac', 'rmin');
    disp('All 4 cases results saved to pdf_results/Cantilever_4Cases_Results.mat');
    
    %% 5. 自动生成 2x2 汇总对比图 (完全对照论文 Fig. 5 排版)
    disp('Generating 4-in-1 comparison figures...');
    case_titles = {'(a) Case I: F_1 applied', ...
                   '(b) Case II: F_1 and F_2 applied', ...
                   '(c) Case III: F_1, F_2, and F_3 applied', ...
                   '(d) Case IV: All four loads applied'};
    
    % 5.1 平滑拓扑 + 纤维方向 2x2 对比图
    fig_all_smooth = figure('Color', 'w', 'Position', [100, 100, 1100, 550], 'Name', 'Four Cases Smooth Comparison');
    for i = 1:4
        subplot(2, 2, i);
        imshow(img_smooth{i});
        title(case_titles{i}, 'FontSize', 12, 'FontWeight', 'bold');
    end
    saveas(fig_all_smooth, 'pdf_results/Four_Cases_Smooth_Comparison.png');
    exportgraphics(fig_all_smooth, 'pdf_results/Four_Cases_Smooth_Comparison.pdf', 'ContentType', 'image');
    disp('Saved pdf_results/Four_Cases_Smooth_Comparison.pdf & .png');
    
    % 5.2 连续纤维流线 2x2 对比图
    fig_all_stream = figure('Color', 'w', 'Position', [100, 100, 1100, 550], 'Name', 'Four Cases Streamline Comparison');
    for i = 1:4
        subplot(2, 2, i);
        imshow(img_streamline{i});
        title(case_titles{i}, 'FontSize', 12, 'FontWeight', 'bold');
    end
    saveas(fig_all_stream, 'pdf_results/Four_Cases_Streamline_Comparison.png');
    exportgraphics(fig_all_stream, 'pdf_results/Four_Cases_Streamline_Comparison.pdf', 'ContentType', 'image');
    disp('Saved pdf_results/Four_Cases_Streamline_Comparison.pdf & .png');
    
    % 5.3 收敛曲线对比图
    fig_conv = figure('Color', 'w', 'Position', [100, 100, 700, 480], 'Name', 'Four Cases Convergence Comparison');
    hold on; grid on; box on;
    colors = [0.85 0.33 0.10; 0.00 0.45 0.74; 0.93 0.69 0.13; 0.47 0.67 0.19];
    for i = 1:4
        plot(1:length(all_results(i).c_history), all_results(i).c_history, ...
             'LineWidth', 2, 'Color', colors(i,:), 'DisplayName', case_titles{i});
    end
    xlabel('Iteration', 'FontSize', 12);
    ylabel('Objective c = \mu_c + \alpha \sigma_c', 'FontSize', 12);
    title('Convergence Histories for 4 Load Cases', 'FontSize', 13, 'FontWeight', 'bold');
    legend('Location', 'northeast', 'FontSize', 10);
    saveas(fig_conv, 'pdf_results/Four_Cases_Convergence_Comparison.png');
    exportgraphics(fig_conv, 'pdf_results/Four_Cases_Convergence_Comparison.pdf', 'ContentType', 'vector');
    disp('Saved pdf_results/Four_Cases_Convergence_Comparison.pdf & .png');
    
    disp('===================================================================');
    disp('  All 4 optimized designs and 2x2 comparison figures generated!    ');
    disp('===================================================================');
end

%% ================= 子函数 1: 专用的网格与边界条件生成函数 ================= %%
function [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Cantilever_Efficiency(nelx, nely, num_loads)
    ndof = 2 * (nelx + 1) * (nely + 1);
    
    % 左侧固定
    fixednodes = 1:(nely+1);
    fixeddofs = [2*fixednodes-1, 2*fixednodes];
    freedofs = setdiff(1:ndof, fixeddofs);
    
    % 定义不同位置的受力点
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
function [ximat, ximat4] = run_sampling_efficiency(num_loads, num_samples)
    % 荷载幅值服从独立正态分布 N(mu, sigma^2)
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
