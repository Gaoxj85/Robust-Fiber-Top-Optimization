% =========================================================================
% 稳健连续纤维拓扑优化 (Robust Topology Optimization with Continuous Fibers)
% 算例：文献 5.2节 - 底部固定柱体受顶部集中荷载 (全自动 12 工况批处理版)
% 核心亮点：双重嵌套循环自动遍历，自带文献级 LaTeX 标签与 PDF 无损导出
% =========================================================================
clear; clc; close all;

%% ================= 【全局批处理参数设置】 ================= %%
% 依据要求，测试 3 种方向不确定性和 4 种稳健因子，总计 12 个工况
sigma_theta_list = [pi/18, pi/9, pi/6]; % 角度扰动列表 (10度, 20度, 30度)
alpha_list = [0, 1, 2, 3];              % 稳健因子 beta 列表 (代码中变量名为 alpha)

% 基础有限元参数
nelx = 120;         
nely = 180;         
volfrac = 0.30;     
rmin_min = 4.0;     % 动态过滤半径的最终下限 (用于逼出细枝末节)
penal = 3.0;        
max_loop = 600;     
m = 2;              
n_sub = 2^m;        
num_samples = 1E7; 

[D0, D_void] = init_material();
[F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Column(nelx, nely);
K_basis = compute_K_basis();
D_candidates = generate_candidates(D0, n_sub);

% ================= 开始双重批处理循环 ================= 
case_idx = 1; % 用于自动生成 (a), (b), (c)... 标签

for i_sig = 1:length(sigma_theta_list)
    sigma_theta = sigma_theta_list(i_sig);
    
    % --- 1. 方向不确定性抽样与离线矩计算 (同一种角度只算一次) ---
    F_mag_top = ones(num_samples, 1); 
    F_ang_top = normrnd(-pi/2, sigma_theta, num_samples, 1); 
    Xi_mat = [F_mag_top .* cos(F_ang_top), F_mag_top .* sin(F_ang_top)]; 
    N_dim = 2;
    
    ximat = zeros(N_dim, N_dim); ximat4 = zeros(N_dim, N_dim, N_dim, N_dim);
    for k = 1:num_samples
        xi = Xi_mat(k, :);
        ximat = ximat + xi' * xi;
        for II = 1:N_dim
            for JJ = 1:N_dim
                for KK = 1:N_dim
                    for LL = 1:N_dim
                        ximat4(II,JJ,KK,LL) = ximat4(II,JJ,KK,LL) + xi(II)*xi(JJ)*xi(KK)*xi(LL);
                    end
                end
            end
        end
    end
    ximat = ximat / num_samples;   ximat4 = ximat4 / num_samples; 

    for i_alpha = 1:length(alpha_list)
        alpha = alpha_list(i_alpha);
        
        fprintf('\n======================================================\n');
        fprintf('▶ 正在计算第 %d/12 个工况: Sigma_theta = pi/%.0f, Beta(alpha) = %d\n', ...
                case_idx, pi/sigma_theta, alpha);
        fprintf('======================================================\n');
        
        % --- 3. 变量初始化 (非常重要：每个工况必须彻底重置) ---
        x_topo  = 0.5 * ones(nely, nelx);          
        x_rhoi  = 0.5 * ones(nely, nelx, m);       
        x_theta = zeros(nely, nelx);               
        
        rmin_current = 6.0; % 【核心重置】：恢复初始温水煮青蛙的大半径！
        
        c_history = zeros(max_loop,1); mu_history = zeros(max_loop,1); std_history = zeros(max_loop,1); 
        vol_history = zeros(max_loop,1);
        mma_state = struct(); 

        % --- 4. 优化主循环 ---
        for iter = 1:max_loop
            penal_rho = 1.0;
            % 为了避免与稳健因子 alpha(beta) 混淆，这里 SIMP 的迭代步长命名为 beta_simp
            beta_simp = min(8.0, 1.0 + 7.0 * ((iter - 1) / 100)); 

            % 动态过滤半径策略：每步衰减，直到降至 rmin_min (4.0)
            rmin_current = max(rmin_min, rmin_current * 0.99);
            [H, Hs] = prepare_filter(nelx, nely, rmin_current);

            [x_tilde, x_phys] = filter_variables(x_topo, H, Hs, beta_simp, 0.5);
            [sK, ~, ~] = compute_element_stiffness(x_phys, x_rhoi, x_theta, D_candidates, D_void, penal, penal_rho, K_basis);
            
            K = sparse(Iar(:,1), Iar(:,2), sK, ndof, ndof); K = (K + K') / 2; 
            
            U_basis = zeros(ndof, N_dim);
            U_basis(freedofs, :) = K(freedofs, freedofs) \ F_basis(freedofs, :);
            C_basis = U_basis' * F_basis; 
            
            [mean_C, std_C, W_mat] = compute_robust_weights_moments(ximat, ximat4, C_basis, alpha);
            c = mean_C + alpha * std_C; 
            c_history(iter) = c; mu_history(iter) = mean_C; std_history(iter) = std_C;
            
            [Q_mat, D_mat] = eig(W_mat); lambda = diag(D_mat); U_eq = U_basis * Q_mat; 
            
            dc_drho0_phys = 0; dc_drhoi = 0; dc_dtheta = 0;
            for i_dim = 1:length(lambda)
                if abs(lambda(i_dim)) > 1e-6 
                    [dc_rho_temp, dc_rhoi_temp, dc_theta_temp] = compute_sensitivities(x_phys, x_rhoi, x_theta, U_eq(:,i_dim), edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
                    dc_drho0_phys = dc_drho0_phys + lambda(i_dim) * dc_rho_temp;
                    dc_drhoi      = dc_drhoi      + lambda(i_dim) * dc_rhoi_temp;
                    dc_dtheta     = dc_dtheta     + lambda(i_dim) * dc_theta_temp;
                end
            end
            
            dc_dtopo = filter_sensitivities(dc_drho0_phys, x_tilde, H, Hs, beta_simp, 0.5);
            [v, dv_dtopo, dv_drhoi, dv_dtheta] = compute_volume_constraints(x_phys, x_tilde, H, Hs, beta_simp, 0.5, m);
            vol_history(iter) = v;
            
            [x_topo, x_rhoi, x_theta, mma_state] = update_variables_mma(...
                x_topo, x_rhoi, x_theta, dc_dtopo, dc_drhoi, dc_dtheta, ...
                v, dv_dtopo, dv_drhoi, dv_dtheta, volfrac, n_sub, iter, mma_state, c);
            
            [is_converged, err_val] = check_convergence(c_history);
            
            % 减少打印频率，只在每 20 步打印一次，让终端更清爽
            if mod(iter, 20) == 0 || is_converged
                fprintf('It.:%3d | Obj: %8.2f (Mu: %8.2f, Std: %8.2f) | Vol: %5.3f | err: %6.4f\n', ...
                        iter, c, mean_C, std_C, v, err_val);
            end
            if is_converged; break; end
        end

        %% ================= 自动化出图与 PDF 导出 ================= %%
        % 动态生成命名前缀，例如 Column_Sig10_Beta0
        angle_deg = round(sigma_theta * 180 / pi);
        save_prefix = sprintf('Column_Sig%d_Beta%d', angle_deg, alpha);
        
        % 生成文献格式的底部标签文本：例如 "(a) \mu(C_{\omega}) = 5.93, \sigma(C_{\omega}) = 1.71"
        letter = char('a' - 1 + case_idx); 
        label_str = sprintf('(%c) \\mu(C_{\\omega}) = %.2f, \\sigma(C_{\\omega}) = %.2f', letter, mean_C, std_C);

        % --- 1. 绘制并导出收敛曲线 ---
        fig_conv = figure('Name', 'Convergence History', 'Color', 'w');
        yyaxis left
        plot(1:iter, c_history(1:iter), 'k-', 'LineWidth', 2.5, 'DisplayName', 'Robust Obj');
        hold on;
        plot(1:iter, mu_history(1:iter), 'b--', 'LineWidth', 2, 'DisplayName', 'Mean: \mu(C)');
        plot(1:iter, std_history(1:iter), 'r-.', 'LineWidth', 2, 'DisplayName', 'Std: \sigma(C)');
        ylabel('Objective Value', 'FontSize', 12);
        ax = gca;
        ax.YAxis(1).Color = 'k';

        yyaxis right
        plot(1:iter, vol_history(1:iter), 'color', [0.25, 0.45, 0.10], 'LineStyle', '-', 'LineWidth', 2, 'DisplayName', 'Volume Fraction');
        ylabel('Volume Fraction', 'FontSize', 12);
        ax.YAxis(2).Color = [0.25, 0.45, 0.10];

        xlabel('Iteration Number', 'FontSize', 12);
        title(sprintf('Convergence (\\sigma_\\theta=\\pi/%.0f, \\beta=%d)', pi/sigma_theta, alpha), 'FontSize', 14);
        lgd = legend('Location', 'northeast', 'FontSize', 11);
        legend('boxoff');
        grid on;
        set(gca, 'FontSize', 11, 'LineWidth', 1.2);
        exportgraphics(fig_conv, [save_prefix, '_Conv.pdf'], 'ContentType', 'vector');

        % --- 2. 运行平滑后处理并导出 ---
        disp(['--- 正在生成 ', save_prefix, ' 的平滑边界图 ---']);
        [ve_smooth, ls_threshold] = post_process_smooth(x_phys, x_rhoi, x_theta, m);
        hx1 = xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 16, 'FontName', 'Times New Roman', 'Color', 'k');
        set(hx1, 'Visible', 'on'); 
        exportgraphics(gcf, [save_prefix, '_Smooth.pdf'], 'ContentType', 'vector');

        % --- 3. 运行流线积分并导出 ---
        disp(['--- 正在生成 ', save_prefix, ' 的连续流线图 ---']);
        % 统一调用最强画质的 MBB 后处理函数来渲染柱体
        post_process_streamline_MBB(x_phys, x_rhoi, x_theta, m, ls_threshold);
        hx2 = xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 16, 'FontName', 'Times New Roman', 'Color', 'k');
        set(hx2, 'Visible', 'on'); 
        exportgraphics(gcf, [save_prefix, '_Streamline.pdf'], 'ContentType', 'vector');

        disp(['✅ 工况 ', save_prefix, ' 的所有 PDF 已成功导出！']);
        
        % --- 保存计算结果 ---
        result_filename = [save_prefix, '_results.mat'];
        disp(['--- 正在将计算结果保存至 ', result_filename, ' ---']);
        save(result_filename, 'x_phys', 'x_rhoi', 'x_theta', 'm', ...
             'c_history', 'vol_history', 'mu_history', 'std_history', ...
             'mean_C', 'std_C', 'iter', 'volfrac', 'nelx', 'nely', ...
             'alpha', 'sigma_theta', 'save_prefix', 'label_str', 'ls_threshold');
        
        close all; % 跑完一个工况关闭所有图形窗口，释放内存
        case_idx = case_idx + 1; % 字母递增 (a)->(b)->(c)...
    end
end

disp('🎉 全部 12 个批处理工况计算及带标签 PDF 导出完成！你可以去文件夹查看结果矩阵了！');

%% ================= 附加局部函数 ================= %%

function [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Column(nelx, nely)
    ndof = 2 * (nelx + 1) * (nely + 1);
    nodenrs = reshape(1:(1+nelx)*(1+nely), 1+nely, 1+nelx);
    
    fixednodes = nodenrs(nely+1, :); 
    fixeddofs = [2*fixednodes-1, 2*fixednodes];
    freedofs = setdiff(1:ndof, fixeddofs);
    
    top_center_node = nodenrs(1, round(nelx/2) + 1);
    
    F_basis = sparse([2*top_center_node-1, 2*top_center_node], ...
                     [1, 2], [1, 1], ndof, 2);

    edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1, nelx*nely, 1);
    edofMat = repmat(edofVec, 1, 8) + repmat([0 1 2*nely+[2 3 0 1] -2 -1], nelx*nely, 1);
    iK = reshape(kron(edofMat,ones(8,1))', 64*nelx*nely, 1);
    jK = reshape(kron(edofMat,ones(1,8))', 64*nelx*nely, 1);
    Iar = [iK, jK];
end

function [mean_C, std_C, W_mat] = compute_robust_weights_moments(ximat, ximat4, C_basis, alpha)
    N_dim = size(C_basis, 1); 
    mean_C = sum(sum(ximat .* C_basis));
    var_C = 0.0;
    W_sigma_temp = zeros(N_dim, N_dim);
    
    for II = 1:N_dim
        for JJ = 1:N_dim
            for KK = 1:N_dim
                for LL = 1:N_dim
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