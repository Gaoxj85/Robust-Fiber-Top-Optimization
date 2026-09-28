% =========================================================================
% 稳健连续纤维拓扑优化 (Robust Topology Optimization with Continuous Fibers)
% 算例：文献 5.4节 - L形结构受集中荷载 (固定过滤半径版)
% =========================================================================
clear; clc; close all;

%% ================= 第一阶段：前处理与参数初始化 ================= %%
disp('--- 启动文献 5.4 节算例：L形结构 (固定过滤半径版) ---');

% 1. 几何与材料参数设定
nelx = 160;         % 全局宽度 160
nely = 160;         % 全局高度 160
% 实际有效面积为 3/4，所以全局体积分数设为 40% * 0.75 = 30%
volfrac = 0.30;     
penal = 3.0;        
max_loop = 600;     
m = 2;              
n_sub = 2^m;        
% Micro fiber volume fraction used by the composite material model.
% Change this value to compare cases such as V_f = 0.2 and V_f = 0.5.
V_f = 0.5;
rng(20260529, 'twister'); % Keep load samples identical across V_f cases.
% 定义被动空洞区域 (右上角挖空)
passive = zeros(nely, nelx);
passive(1:(nely/2), (nelx/2 + 1):nelx) = 1; 

% 【核心修改 1：恢复固定过滤半径】
rmin = 6.0;         

% 2. 稳健性抽样与高阶矩计算
num_samples = 10000; 
alpha = 1.0;        % 稳健因子 (对应文献 5.4 节中的 beta = 1)

% 幅值与方向双重不确定性抽样
std_h = 0.1 ;            % 幅值标准差
std_theta = pi/18;     % 方向标准差 

F_mag_top = normrnd(1.0, std_h, num_samples, 1); 
F_ang_top = normrnd(-pi/2, std_theta, num_samples, 1); 

Xi_mat = [F_mag_top .* cos(F_ang_top), F_mag_top .* sin(F_ang_top)]; 
 
N_dim = size(Xi_mat, 2);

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
[D0, D_void] = init_material(V_f);
[F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_LShape(nelx, nely);
K_basis = compute_K_basis();

% 4. 初始化设计变量与过滤矩阵
x_topo  = 0.5 * ones(nely, nelx);          
x_topo(passive == 1) = 0.001; % 初始压制被动区

x_rhoi  = 0.5 * ones(nely, nelx, m);       
x_theta = zeros(nely, nelx);               
D_candidates = generate_candidates(D0, n_sub);

% 【核心修改 2：在循环外一次性计算过滤矩阵，极大提升计算速度】
disp('--- 正在预计算过滤矩阵 (Fixed rmin) ---');
[H, Hs] = prepare_filter(nelx, nely, rmin);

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

    % 不再需要每步更新 rmin 和 H矩阵
    [x_tilde, x_phys] = filter_variables(x_topo, H, Hs, beta, eta);
    
    % 强制压制被动区域
    x_phys(passive == 1) = 0.001;
    x_tilde(passive == 1) = 0.001;

    [sK, KE_all, D_e_all] = compute_element_stiffness(x_phys, x_rhoi, x_theta, D_candidates, D_void, penal, penal_rho, K_basis);
    
    K = sparse(Iar(:,1), Iar(:,2), sK, ndof, ndof);
    K = (K + K') / 2; 
    
    U_basis = zeros(ndof, N_dim);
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
    
    dc_drho0_phys = 0; dc_drhoi = 0; dc_dtheta = 0;
    
    for i_dim = 1:length(lambda)
        if abs(lambda(i_dim)) > 1e-6 
            [dc_rho_temp, dc_rhoi_temp, dc_theta_temp] = compute_sensitivities(x_phys, x_rhoi, x_theta, U_eq(:,i_dim), edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
            dc_drho0_phys = dc_drho0_phys + lambda(i_dim) * dc_rho_temp;
            dc_drhoi      = dc_drhoi      + lambda(i_dim) * dc_rhoi_temp;
            dc_dtheta     = dc_dtheta     + lambda(i_dim) * dc_theta_temp;
        end
    end
    
    % 敏度同样要把被动区域清零
    dc_drho0_phys(passive == 1) = 0;
    
    dc_dtopo = filter_sensitivities(dc_drho0_phys, x_tilde, H, Hs, beta, eta);
    [v, dv_dtopo, dv_drhoi, dv_dtheta] = compute_volume_constraints(x_phys, x_tilde, H, Hs, beta, eta, m);
    vol_history(iter) = v;
    
    [x_topo, x_rhoi, x_theta, mma_state] = update_variables_mma(...
        x_topo, x_rhoi, x_theta, dc_dtopo, dc_drhoi, dc_dtheta, ...
        v, dv_dtopo, dv_drhoi, dv_dtheta, volfrac, n_sub, iter, mma_state, c);
    
    x_topo(passive == 1) = 0.001;
    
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

figure('Name', 'L形结构文献级收敛曲线', 'Color', 'w');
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
title('Convergence History (L-Shape, Fixed rmin)', 'FontSize', 14);
lgd = legend('Location', 'northeast', 'FontSize', 11);
legend('boxoff');
grid on;
set(gca, 'FontSize', 11, 'LineWidth', 1.2);

% ================= 自动化出图与 PDF 导出 (参数自适应版) ================= %%
    % 1. 动态计算角度标准差(度)与幅值标准差
    angle_deg = round(std_theta * 180 / pi); % σθ 的角度值
    sigma_f = std_h;                         % σf 的幅值标准差
    
    % 2. 判断 β (alpha) 是否为 1，动态构建文件名前缀
    if alpha == 1.0
        % β 全取 1 时不显示 Beta 字段
        save_prefix = sprintf('LShape_VF%.2f_SigTheta%d_SigF%.2f', V_f, angle_deg, sigma_f);
    else
        % 若 β 不为 1，则正常显示 Beta 字段
        save_prefix = sprintf('LShape_VF%.2f_SigTheta%d_SigF%.2f_Beta%.1f', V_f, angle_deg, sigma_f, alpha);
    end
    
    % 3. 生成文献格式的底部标签文本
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
    post_process_streamline_LL(x_phys, x_rhoi, x_theta, m, ls_threshold, V_f);
    % 强行穿透 axis off 加上底层 LaTeX 标签
    hx2 = xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 16, 'FontName', 'Times New Roman', 'Color', 'k');
    set(hx2, 'Visible', 'on'); 
    exportgraphics(gcf, [save_prefix, '_Streamline.pdf'], 'ContentType', 'vector');

    disp(['✅ L梁工况 ', save_prefix, ' 的所有 PDF 已成功自动导出！']);

%% ================= 附加局部函数区 ================= %%

function [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_LShape(nelx, nely)
    ndof = 2 * (nelx + 1) * (nely + 1);
    nodenrs = reshape(1:(1+nelx)*(1+nely), 1+nely, 1+nelx);
    
    % 1. 顶部左侧边界完全固定 (y=1, x 属于 1 到 nelx/2)
    fixednodes = nodenrs(1, 1:(nelx/2 + 1)); 
    fixeddofs = [2*fixednodes-1, 2*fixednodes];
    freedofs = setdiff(1:ndof, fixeddofs);
    
    % 2. 施加荷载点：右侧下边缘的中点 (y = 0.75*nely)
    load_node = nodenrs(round(nely * 0.75) + 1, nelx + 1);
    
    F_basis = sparse([2*load_node-1, 2*load_node], ...
                     [1, 2], ...
                     [1, 1], ndof, 2);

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

function [D0, D_void] = init_material(V_f_input)
    % =====================================================================

    % 1. 定义组分材料的基础力学性能 (参考文献典型值：碳纤维 + 尼龙/PLA基体)
    E_f = 230e9;     % 连续碳纤维的杨氏模量 (230 GPa)
    nu_f = 0.30;     % 碳纤维的泊松比
    G_f = E_f / (2 * (1 + nu_f)); % 纤维的剪切模量

    E_m = 3.0e9;     % 树脂基体的杨氏模量 (3 GPa)
    nu_m = 0.40;     % 树脂基体的泊松比
    G_m = E_m / (2 * (1 + nu_m)); % 基体的剪切模量

    % ================= 【核心参数：微观纤维体积分数】 =================
    % V_f is supplied by the main script; default handling is below.
    % =================================================================

    % 2. 混合法则 (计算复合材料宏观等效参数)
    % 纵向模量 E11 (完全由混合法则决定，纤维主导)
    if nargin < 1
        V_f_input = 0.2;
    end
    if V_f_input < 0 || V_f_input > 1
        error('V_f must be in [0, 1]. Current value: %.4f', V_f_input);
    end
    V_f = V_f_input;

    E11 = V_f * E_f + (1 - V_f) * E_m;

    % 主泊松比 v12
    v12 = V_f * nu_f + (1 - V_f) * nu_m;

    % 横向模量 E22 (采用 Halpin-Tsai 半经验公式，基体主导)
    eta_E = (E_f/E_m - 1) / (E_f/E_m + 2);
    E22 = E_m * (1 + 2 * eta_E * V_f) / (1 - eta_E * V_f);

    % 面内剪切模量 G12 (采用 Halpin-Tsai 半经验公式)
    eta_G = (G_f/G_m - 1) / (G_f/G_m + 1);
    G12 = G_m * (1 + 1 * eta_G * V_f) / (1 - eta_G * V_f);

    % 次泊松比 v21 (由对称性决定)
    v21 = v12 * E22 / E11;

    % 3. 构建正交各向异性本构刚度矩阵 (Plane Stress 假设)
    Q11 = E11 / (1 - v12 * v21);
    Q22 = E22 / (1 - v12 * v21);
    Q12 = v12 * E22 / (1 - v12 * v21);
    Q66 = G12;

    % 基础 0 度方向的实体材料矩阵
    D0 = [Q11, Q12, 0;
          Q12, Q22, 0;
           0 ,  0 , Q66];

    % 对矩阵进行数值缩放，防止刚度矩阵数值过大导致条件数爆炸
    % 将 E11 缩放为 1，保持相对各向异性度不变
    V_f_ref = 0.2;
    E_ref = V_f_ref * E_f + (1 - V_f_ref) * E_m;
    D0 = D0 / E_ref;

    % 4. 极其微弱的空气(空洞)矩阵
    D_void = 1e-6 * D0; 

    fprintf('▶ 已加载微观力学模型: V_f = %.0f%%, E11/Eref = %.2f, 各向异性度(E11/E22) = %.1f\n', ...
            V_f * 100, E11 / E_ref, Q11/Q22);
end
