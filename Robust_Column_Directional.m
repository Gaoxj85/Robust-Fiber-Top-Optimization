% =========================================================================
% 稳健连续纤维拓扑优化 (Robust Topology Optimization with Continuous Fibers)
% 算例：文献 5.2节 - 底部固定柱体受顶部集中荷载 (方向不确定性)
% =========================================================================
clear; clc; close all;

%% ================= 第一阶段：前处理与参数初始化 ================= %%
disp('--- 启动文献 5.2 节算例：受压柱体 (方向不确定性) ---');

% 1. 几何与材料参数设定 (依据文献)
nelx = 120;         % 宽度 120
nely = 180;         % 高度 180
volfrac = 0.30;     % 实体材料体积分数 30%
rmin_current = 6; % 初始设为 4 倍单元大小，保证初期不出现断层
rmin_min = 4;     % 最终下限设为 2 倍单元大小，允许细枝末节生长
penal = 3.0;        
max_loop = 600;     
m = 2;              
n_sub = 2^m;        
num_elements = nely * nelx;

% 2. 稳健性抽样与高阶矩计算
num_samples = 10000; 
alpha = 3;        % 稳健因子 (对应文献中的 beta)

% 文献工况：荷载幅值恒定为1，方向在垂直向下 (-pi/2) 附近波动
% 你可以修改此处的 sigma_theta (如 0, pi/18, pi/12, pi/6) 来对比不同抗风险等级的拓扑
sigma_theta = pi/6; 
disp(['当前设定的方向不确定性标准差 (Sigma_theta) = ', num2str(sigma_theta)]);

F_mag_top = ones(num_samples, 1); 
F_ang_top = normrnd(-pi/2, sigma_theta, num_samples, 1); 

% 构建 2 列的基向量系数矩阵 (仅 1 个受力点，拆分为 X 和 Y 两个维度)
Xi_mat = [F_mag_top .* cos(F_ang_top), F_mag_top .* sin(F_ang_top)]; 
N_dim = size(Xi_mat, 2); % 自动识别维度为 2

disp(['--- 正在离线计算 ', num2str(N_dim), ' 维高阶矩张量 ---']);
ximat = zeros(N_dim, N_dim);
ximat4 = zeros(N_dim, N_dim, N_dim, N_dim);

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
ximat = ximat / num_samples;   
ximat4 = ximat4 / num_samples; 

% 3. 材料与有限元初始化
[D0, D_void] = init_material();
% 【核心改变】：调用全新的柱体边界条件函数 (见代码最下方)
[F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Column(nelx, nely);
K_basis = compute_K_basis();

% 4. 初始化设计变量与记录器
x_topo  = 0.5 * ones(nely, nelx);          
x_rhoi  = 0.5 * ones(nely, nelx, m);       
x_theta = zeros(nely, nelx);               
D_candidates = generate_candidates(D0, n_sub);

% 【修复核心】：定义动态半径，并彻底删除原有的 [H, Hs] = prepare_filter...
rmin_current = 6.0; % 初始过滤半径 (保证初期结构连贯)
rmin_min = 4.0;     % 最终下限半径 (允许后期长出细小腹杆)

c_history = zeros(max_loop,1);
mu_history = zeros(max_loop,1);  
std_history = zeros(max_loop,1); 
vol_history = zeros(max_loop,1);
mma_state = struct();

%% ================= 第二阶段：启动优化主循环 ================= %%
disp('--- 启动稳健优化主循环 ---');
beta = 1.0; 
eta = 0.5;

for iter = 1:max_loop
    penal_rho = 1.0;
    beta = min(8.0, 1.0 + 7.0 * ((iter - 1) / 100));

    % ================= 【动态过滤半径策略】 =================
    % 每一步按 0.99 衰减，直到降至 2.0，实时更新过滤矩阵！
    rmin_current = max(rmin_min, rmin_current * 0.99);
    [H, Hs] = prepare_filter(nelx, nely, rmin_current);
    % =======================================================

    [x_tilde, x_phys] = filter_variables(x_topo, H, Hs, beta, eta);
    [sK, KE_all, D_e_all] = compute_element_stiffness(x_phys, x_rhoi, x_theta, D_candidates, D_void, penal, penal_rho, K_basis);
    
    K = sparse(Iar(:,1), Iar(:,2), sK, ndof, ndof);
    K = (K + K') / 2; 
    
    % 自适应基位移求解 (N_dim 列)
    U_basis = zeros(ndof, N_dim);
    U_basis(freedofs, :) = K(freedofs, freedofs) \ F_basis(freedofs, :);
    C_basis = U_basis' * F_basis; 
    
    [mean_C, std_C, W_mat] = compute_robust_weights_moments(ximat, ximat4, C_basis, alpha);
    c = mean_C + alpha * std_C; 
    
    c_history(iter) = c;
    mu_history(iter) = mean_C;
    std_history(iter) = std_C;
    
    % 特征值分解与等效模态加权
    [Q_mat, D_mat] = eig(W_mat);
    lambda = diag(D_mat); 
    U_eq = U_basis * Q_mat; 
    
    dc_drho0_phys = 0; dc_drhoi = 0; dc_dtheta = 0;
    
    for i_dim = 1:length(lambda)
        if abs(lambda(i_dim)) > 1e-6 
            [dc_rho_temp, dc_rhoi_temp, dc_theta_temp] = compute_sensitivities(x_phys, x_rhoi, x_theta, U_eq(:,i_dim), edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
            dc_drho0_phys = dc_drho0_phys + lambda(i_dim) * dc_rho_temp;
            dc_drhoi      = dc_drhoi      + lambda(i_dim) * dc_rhoi_temp;
            dc_dtheta     = dc_dtheta     + lambda(i_dim) * dc_theta_temp;
        end
    end
    
    dc_dtopo = filter_sensitivities(dc_drho0_phys, x_tilde, H, Hs, beta, eta);
    [v, dv_dtopo, dv_drhoi, dv_dtheta] = compute_volume_constraints(x_phys, x_tilde, H, Hs, beta, eta, m);
    vol_history(iter) = v;
    
    [x_topo, x_rhoi, x_theta, mma_state] = update_variables_mma(...
        x_topo, x_rhoi, x_theta, dc_dtopo, dc_drhoi, dc_dtheta, ...
        v, dv_dtopo, dv_drhoi, dv_dtheta, volfrac, n_sub, iter, mma_state, c);
    
    [is_converged, err_val] = check_convergence(c_history);
    
    fprintf('It.:%3d | Obj: %8.2f (Mu: %8.2f, Std: %8.2f) | Vol: %5.3f | err: %6.4f\n', ...
            iter, c, mean_C, std_C, v, err_val);
        
    if mod(iter, 5) == 0 || iter == 1 || is_converged
        plot_topology_and_fiber(x_phys, x_rhoi, x_theta, m);
    end
    
    if is_converged; disp(['优化在第 ', num2str(iter), ' 步收敛!']); break; end
end

%% ================= 第三阶段：数据报告与后处理 ================= %%

disp('======================================================');
disp('              稳健优化最终结果报告 (Final Report)       ');
disp('======================================================');
fprintf('综合稳健目标函数 J(c)   : %10.4f\n', c_history(iter));
fprintf('柔度期望值 / 均值 mu(C) : %10.4f\n', mu_history(iter));
fprintf('柔度标准差 sigma(C)     : %10.4f\n', std_history(iter));
disp('======================================================');

% 绘制文献级双轴收敛图
figure('Name', '文献级收敛曲线', 'Color', 'w');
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
title('Convergence History (Directional Uncertainty)', 'FontSize', 14);
lgd = legend('Location', 'northeast', 'FontSize', 11);
legend('boxoff');
grid on;
set(gca, 'FontSize', 11, 'LineWidth', 1.2);

% disp('--- 启动 FPTO 平滑后处理 ---');
% [ve_smooth, ls_threshold] = post_process_smooth(x_phys, x_rhoi, x_theta, m);
% 
% disp('--- 启动连续纤维流场积分  ---');
% post_process_streamline_MBB(x_phys, x_rhoi, x_theta, m, ls_threshold);
% ================= 自动化出图与 PDF 导出 ================= %%
    % 动态获取当前的角度和 Beta 值作为文件名前缀
    angle_deg = round(sigma_theta * 180 / pi);
    save_prefix = sprintf('Column_Sig%d_Beta%d', angle_deg, alpha);
    
    % 生成文献格式的底部标签文本 (不带字母序号，因为是单次运行)
    label_str = sprintf('\\mu(C_{\\omega}) = %.2f, \\sigma(C_{\\omega}) = %.2f', mean_C, std_C);

    % --- 1. 导出当前活跃的收敛曲线图 ---
    exportgraphics(gcf, [save_prefix, '_Conv.pdf'], 'ContentType', 'vector');

    % --- 2. 运行平滑后处理并导出 ---
    disp(['--- 正在生成并导出 ', save_prefix, ' 的平滑边界图 ---']);
    [ve_smooth, ls_threshold] = post_process_smooth(x_phys, x_rhoi, x_theta, m);
    
    % 强行穿透 axis off 加上底层 LaTeX 标签
    hx1 = xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 16, 'FontName', 'Times New Roman', 'Color', 'k');
    set(hx1, 'Visible', 'on'); 
    exportgraphics(gcf, [save_prefix, '_Smooth.pdf'], 'ContentType', 'vector');

    % --- 3. 运行流线积分并导出 ---
    disp(['--- 正在生成并导出 ', save_prefix, ' 的连续流线图 ---']);
    post_process_streamline_MBB(x_phys, x_rhoi, x_theta, m, ls_threshold);
    
    % 强行穿透 axis off 加上底层 LaTeX 标签
    hx2 = xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 16, 'FontName', 'Times New Roman', 'Color', 'k');
    set(hx2, 'Visible', 'on'); 
    exportgraphics(gcf, [save_prefix, '_Streamline.pdf'], 'ContentType', 'vector');

    disp(['✅ 独立工况 ', save_prefix, ' 的所有 PDF 已成功导出！']);

%% ================= 附加局部函数区 ================= %%

function [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Column(nelx, nely)
    % 专属底部固定柱体网格与边界生成
    ndof = 2 * (nelx + 1) * (nely + 1);
    nodenrs = reshape(1:(1+nelx)*(1+nely), 1+nely, 1+nelx);
    
    % 1. 底部完全固定
    fixednodes = nodenrs(nely+1, :); 
    fixeddofs = [2*fixednodes-1, 2*fixednodes];
    freedofs = setdiff(1:ndof, fixeddofs);
    
    % 2. 施加荷载点：顶部中心节点
    top_center_node = nodenrs(1, round(nelx/2) + 1);
    
    % 构建仅包含 2 列的 F_basis 矩阵：[顶部中心X, 顶部中心Y]
    F_basis = sparse([2*top_center_node-1, 2*top_center_node], ...
                     [1, 2], ...
                     [1, 1], ndof, 2);

    edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1, nelx*nely, 1);
    edofMat = repmat(edofVec, 1, 8) + repmat([0 1 2*nely+[2 3 0 1] -2 -1], nelx*nely, 1);
    iK = reshape(kron(edofMat,ones(8,1))', 64*nelx*nely, 1);
    jK = reshape(kron(edofMat,ones(1,8))', 64*nelx*nely, 1);
    Iar = [iK, jK];
end

function [mean_C, std_C, W_mat] = compute_robust_weights_moments(ximat, ximat4, C_basis, alpha)
    % 自适应维度的权重计算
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

