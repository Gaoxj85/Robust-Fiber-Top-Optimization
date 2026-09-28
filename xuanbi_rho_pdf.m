% =========================================================================
% 稳健连续纤维拓扑优化 (Robust Topology Optimization with Continuous Fibers)
% 算例：悬臂梁 - 相关性双荷载 (Correlated Double Loads)
% 核心技术：四维基向量降维法 + 特征值分解等效位移法 (Case 2) + 自动出图导出 PDF
% =========================================================================
clear; clc; close all;

%% ================= 【全局批处理参数设置】 ================= %%
% 参考文献 Fig. 5，测试不同的相关系数 rho 
mu_h = 1.0;                     % 荷载幅值均值 (对应文献中的 mu_h = 1)
sigma_h = 0.1;                  % 荷载幅值标准差 (对应文献中的 sigma_h = 0.1)
rho_list = [-1.0, -0.5, 0.0, 0.5, 0.95, 1.0]; % 相关系数列表
alpha = 1.0;                    % 稳健因子 (对应文献中的 beta = 1)

% 基础有限元参数
nelx = 100;         
nely = 50;          
volfrac = 0.4;      
rmin_start = 6.0;   % 初始过滤半径 (对应文献中的 4.0)
rmin_min = 4.0;     % 最终下限过滤半径 (对应文献中的 2.0)
penal = 3.0;        
max_loop = 600;      
m = 2;              
n_sub = 2^m;        
num_samples = 10000000; 

% 创建输出目录
save_dir = 'pdf结果/悬臂梁相关性';
if ~exist(save_dir, 'dir')
    mkdir(save_dir);
end

% 基础材料与有限元网格初始化
[D0, D_void] = init_material();
[F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Robust_Cantilever(nelx, nely);
K_basis = compute_K_basis();
D_candidates = generate_candidates(D0, n_sub);

% ================= 开始批处理循环 ================= 
for case_idx = 1:length(rho_list)
    rho = rho_list(case_idx);
    rmin_current = rmin_start;
    
    fprintf('\n======================================================\n');
    fprintf('▶ 正在计算第 %d/%d 个工况: mu_h = %.1f, sigma_h = %.2f, rho = %.2f\n', ...
            case_idx, length(rho_list), mu_h, sigma_h, rho);
    fprintf('======================================================\n');
    
    % --- 1. 构建协方差矩阵并进行相关性双荷载抽样 ---
    rng(20260709 + case_idx, 'twister');
    
    % 对角线为方差，非对角线为协方差 (rho * std1 * std2)
    Sigma_mag = [sigma_h^2,             rho * sigma_h^2;
                 rho * sigma_h^2,       sigma_h^2];
             
    % 使用多元正态分布函数 (mvnrnd) 一次性生成包含耦合关系的样本
    F_mag_samples = mvnrnd([mu_h, mu_h], Sigma_mag, num_samples);
    
    % 添加负值截断安全保护
    F_mag_samples = max(F_mag_samples, 0);
    
    % 拆分为右上和右下两个幅值
    F_mag_top = F_mag_samples(:, 1);
    F_mag_bot = F_mag_samples(:, 2);

    % 角度依然保持设定方向 (0 波动，右上向上，右下向下)
    F_ang_top = normrnd(pi/2, 0, num_samples, 1); 
    F_ang_bot = normrnd(-pi/2, 0, num_samples, 1); 

    % 拼接为 4 列 of 独立基向量系数矩阵 (N x 4)
    Xi_mat = [F_mag_top .* cos(F_ang_top), F_mag_top .* sin(F_ang_top), ...
              F_mag_bot .* cos(F_ang_bot), F_mag_bot .* sin(F_ang_bot)]; 

    % --- 2. 4维高阶矩离线计算 ---
    ximat = zeros(4, 4); 
    ximat4 = zeros(4, 4, 4, 4);
    for k = 1:num_samples
        xi = Xi_mat(k, :);
        ximat = ximat + xi' * xi;
        for II = 1:4
            for JJ = 1:4
                for KK = 1:4
                    for LL = 1:4
                        ximat4(II,JJ,KK,LL) = ximat4(II,JJ,KK,LL) + xi(II)*xi(JJ)*xi(KK)*xi(LL);
                    end
                end
            end
        end
    end
    ximat = ximat / num_samples;   
    ximat4 = ximat4 / num_samples; 

    % --- 3. 变量初始化 ---
    x_topo  = 0.5 * ones(nely, nelx);          
    x_rhoi  = 0.5 * ones(nely, nelx, m);       
    x_theta = zeros(nely, nelx);               
    
    c_history = zeros(max_loop,1); 
    mu_history = zeros(max_loop,1); 
    std_history = zeros(max_loop,1); 
    vol_history = zeros(max_loop,1);
    mma_state = struct(); 
    beta = 1.0; 
    eta = 0.5;

    % --- 4. 优化主循环 ---
    for iter = 1:max_loop
        penal_rho = 1.0;
        beta = min(8.0, 1.0 + 7.0 * ((iter - 1) / 100));

        % 过滤半径退火更新
        rmin_current = max(rmin_min, rmin_current * 0.99);
        [H, Hs] = prepare_filter(nelx, nely, rmin_current);
        
        [x_tilde, x_phys] = filter_variables(x_topo, H, Hs, beta, eta);
        [sK, ~, ~] = compute_element_stiffness(x_phys, x_rhoi, x_theta, D_candidates, D_void, penal, penal_rho, K_basis);
        
        K = sparse(Iar(:,1), Iar(:,2), sK, ndof, ndof); 
        K = (K + K') / 2; 
        
        U_basis = zeros(ndof, 4);
        U_basis(freedofs, :) = K(freedofs, freedofs) \ F_basis(freedofs, :);
        C_basis = U_basis' * F_basis; 
        
        [mean_C, std_C, W_mat] = compute_robust_weights_moments(ximat, ximat4, C_basis, alpha);
        c = mean_C + alpha * std_C; 
        c_history(iter) = c; 
        mu_history(iter) = mean_C; 
        std_history(iter) = std_C;
        
        [Q_mat, D_mat] = eig(W_mat); 
        lambda = diag(D_mat); 
        U_eq = U_basis * Q_mat; 
        
        [dc1_rho, dc1_rhoi, dc1_theta] = compute_sensitivities(x_phys, x_rhoi, x_theta, U_eq(:,1), edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
        [dc2_rho, dc2_rhoi, dc2_theta] = compute_sensitivities(x_phys, x_rhoi, x_theta, U_eq(:,2), edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
        [dc3_rho, dc3_rhoi, dc3_theta] = compute_sensitivities(x_phys, x_rhoi, x_theta, U_eq(:,3), edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
        [dc4_rho, dc4_rhoi, dc4_theta] = compute_sensitivities(x_phys, x_rhoi, x_theta, U_eq(:,4), edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
        
        dc_drho0_phys = lambda(1)*dc1_rho + lambda(2)*dc2_rho + lambda(3)*dc3_rho + lambda(4)*dc4_rho;
        dc_drhoi      = lambda(1)*dc1_rhoi + lambda(2)*dc2_rhoi + lambda(3)*dc3_rhoi + lambda(4)*dc4_rhoi;
        dc_dtheta     = lambda(1)*dc1_theta + lambda(2)*dc2_theta + lambda(3)*dc3_theta + lambda(4)*dc4_theta;
        
        dc_dtopo = filter_sensitivities(dc_drho0_phys, x_tilde, H, Hs, beta, eta);
        [v, dv_dtopo, dv_drhoi, dv_dtheta] = compute_volume_constraints(x_phys, x_tilde, H, Hs, beta, eta, m);
        vol_history(iter) = v;
        
        [x_topo, x_rhoi, x_theta, mma_state] = update_variables_mma(...
            x_topo, x_rhoi, x_theta, dc_dtopo, dc_drhoi, dc_dtheta, ...
            v, dv_dtopo, dv_drhoi, dv_dtheta, volfrac, n_sub, iter, mma_state, c);
        
        [is_converged, err_val] = check_convergence(c_history);
        
        if mod(iter, 10) == 0 || is_converged
            fprintf('It.:%3d | Obj: %8.2f (Mu: %8.2f, Std: %8.2f) | Vol: %5.3f | err: %6.4f\n', ...
                    iter, c, mean_C, std_C, v, err_val);
        end
        if is_converged; break; end
    end

    %% ================= 自动化出图与 PDF 导出 ================= %%
    % 动态生成命名前缀并保存至指定子目录
    save_prefix = fullfile(save_dir, sprintf('Cantilever_mu%.1f_sig%.2f_rho%.2f', mu_h, sigma_h, rho));
    
    % 生成文献格式的底部标签文本
    letter = char('a' - 1 + case_idx); 
    label_str = sprintf('(%c) \\mu(C_{\\omega}) = %.2f, \\sigma(C_{\\omega}) = %.2f', letter, mean_C, std_C);

    % --- 1. 绘制并导出收敛曲线 ---
    fig_conv = figure('Name', 'Convergence History', 'Color', 'w');
    yyaxis left
    plot(1:iter, c_history(1:iter), 'k-', 'LineWidth', 2.5, 'DisplayName', 'Robust Obj: J = \mu + \alpha\sigma');
    hold on;
    plot(1:iter, mu_history(1:iter), 'b--', 'LineWidth', 2, 'DisplayName', 'Mean: \mu(C)');
    plot(1:iter, std_history(1:iter), 'r-.', 'LineWidth', 2, 'DisplayName', 'Std: \sigma(C)');
    ylabel('Objective Value (Compliance)', 'FontSize', 12);
    ax = gca;
    ax.YAxis(1).Color = 'k';

    yyaxis right
    plot(1:iter, vol_history(1:iter), 'color', [0.4660, 0.6740, 0.1880], 'LineStyle', '-', 'LineWidth', 2, 'DisplayName', 'Volume Fraction');
    ylabel('Volume Fraction', 'FontSize', 12);
    ax.YAxis(2).Color = [0.4660, 0.6740, 0.1880];

    xlabel('Iteration Number', 'FontSize', 12);
    title(['Convergence (\\rho=', num2str(rho), ')'], 'FontSize', 14);
    legend('Location', 'northeast', 'FontSize', 11);
    legend('boxoff');
    grid on;
    set(gca, 'FontSize', 11, 'LineWidth', 1.2);
    exportgraphics(fig_conv, [save_prefix, '_Conv.pdf'], 'ContentType', 'vector');

    % --- 2. 运行平滑后处理并导出 ---
    disp(['--- 正在生成 rho = ', num2str(rho), ' 的平滑边界图 ---']);
    [ve_smooth, ls_threshold] = post_process_smooth(x_phys, x_rhoi, x_theta, m);
    
    % 强行在图片底部显示带物理量结果的 LaTeX 标签
    hx1 = xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 16, 'FontName', 'Times New Roman', 'Color', 'k');
    set(hx1, 'Visible', 'on'); 
    exportgraphics(gcf, [save_prefix, '_Smooth.pdf'], 'ContentType', 'vector');

    % --- 3. 运行流线积分并导出 ---
    disp(['--- 正在生成 rho = ', num2str(rho), ' 的连续流线图 ---']);
    post_process_streamline(x_phys, x_rhoi, x_theta, m, ls_threshold);
    
    % 强行在流线图底部显示相同的标签
    hx2 = xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 16, 'FontName', 'Times New Roman', 'Color', 'k');
    set(hx2, 'Visible', 'on'); 
    exportgraphics(gcf, [save_prefix, '_Streamline.pdf'], 'ContentType', 'vector');

    disp(['✅ 工况 rho = ', num2str(rho), ' 的所有 PDF 已成功导出！']);
    
    % --- 保存计算结果 ---
    result_filename = [save_prefix, '_results.mat'];
    disp(['--- 正在将计算结果保存至 ', result_filename, ' ---']);
    save(result_filename, 'x_phys', 'x_rhoi', 'x_theta', 'm', ...
         'c_history', 'vol_history', 'mu_history', 'std_history', ...
         'mean_C', 'std_C', 'iter', 'volfrac', 'nelx', 'nely', ...
         'alpha', 'mu_h', 'sigma_h', 'rho', 'save_prefix', 'label_str', 'ls_threshold');
    
    % 清理所有窗口，准备跑下一个相关系数
    close all; 
end

disp('🎉 全部批处理工况计算及带标签 PDF 导出完成！');

%% ================= 附加局部函数 ================= %%

function [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Robust_Cantilever(nelx, nely)
    ndof = 2 * (nelx + 1) * (nely + 1);
    fixednodes = 1:(nely+1);
    fixeddofs = [2*fixednodes-1, 2*fixednodes];
    freedofs = setdiff(1:ndof, fixeddofs);
    
    top_right_node = nelx*(nely+1) + 1;
    bottom_right_node = (nelx+1)*(nely+1);
    
    % 四列对应右上X, 右上Y, 右下X, 右下Y
    F_basis = sparse([2*top_right_node-1, 2*top_right_node, 2*bottom_right_node-1, 2*bottom_right_node], ...
                     [1, 2, 3, 4], [1, 1, 1, 1], ndof, 4);

    nodenrs = reshape(1:(1+nelx)*(1+nely), 1+nely, 1+nelx);
    edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1, nelx*nely, 1);
    edofMat = repmat(edofVec, 1, 8) + repmat([0 1 2*nely+[2 3 0 1] -2 -1], nelx*nely, 1);
    iK = reshape(kron(edofMat,ones(8,1))', 64*nelx*nely, 1);
    jK = reshape(kron(edofMat,ones(1,8))', 64*nelx*nely, 1);
    Iar = [iK, jK];
end

function [mean_C, std_C, W_mat] = compute_robust_weights_moments(ximat, ximat4, C_basis, alpha)
    mean_C = sum(sum(ximat .* C_basis));
    var_C = 0.0;
    W_sigma_temp = zeros(4, 4);
    
    for II = 1:4
        for JJ = 1:4
            for KK = 1:4
                for LL = 1:4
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
