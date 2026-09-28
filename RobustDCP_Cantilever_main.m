% =========================================================================
% 稳健连续纤维拓扑优化 (Robust Topology Optimization with Continuous Fibers)
% 算例：悬臂梁 - 独立双荷载 (Independent Double Loads)
% 核心技术：四维基向量降维法 + 特征值分解等效位移法 (Case 2)
% =========================================================================
clear; clc; close all;

%% ================= 第一阶段：前处理与稳健性参数初始化 ================= %%
disp('--- Phase 1: Initialization & Robust Pre-processing (Case 2) ---');

nelx = 100;         
nely = 50;          
volfrac = 0.4;      
rmin = 6.0;         
penal = 3.0;        
max_loop = 600;     
m = 2;              
n_sub = 2^m;        
num_elements = nely * nelx;

% ================= 【核心修改 1：独立双荷载抽样】 =================
num_samples = 10000; 
alpha = 1.0;         % 稳健因子

% 独立生成右上角荷载 (Top Right) 的随机幅值与角度
F_mag_top = normrnd(2.0, 0.3, num_samples, 1);
F_ang_top = normrnd(pi/2, 0, num_samples, 1); 

% 独立生成右下角荷载 (Bottom Right) 的随机幅值与角度
F_mag_bot = normrnd(2.0, 0.2, num_samples, 1);
F_ang_bot = normrnd(-pi/2, 0, num_samples, 1); 

% 拼接为 4 列的独立基向量系数矩阵 (N x 4)
Xi_mat = [F_mag_top .* cos(F_ang_top), F_mag_top .* sin(F_ang_top), ...
          F_mag_bot .* cos(F_ang_bot), F_mag_bot .* sin(F_ang_bot)]; 

% ================= 【核心修改 2：4维高阶矩离线计算】 =================
disp('--- Pre-computing 4x4 Moments (2nd and 4th order) ---');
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

% 3. 材料与有限元初始化
[D0, D_void] = init_material();
[F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Robust_Cantilever(nelx, nely);
K_basis = compute_K_basis();

% 4. 初始化设计变量
x_topo  = 0.5 * ones(nely, nelx);          
x_rhoi  = 0.5 * ones(nely, nelx, m);       
x_theta = zeros(nely, nelx);               
[H, Hs] = prepare_filter(nelx, nely, rmin);
D_candidates = generate_candidates(D0, n_sub);

%% ================= 启动优化主循环 ================= %%
disp('--- Starting Robust Optimization Loop ---');
c_history = zeros(max_loop,1);
mu_history = zeros(max_loop,1);  % 专门记录均值 mu(C)
std_history = zeros(max_loop,1); % 专门记录标准差 sigma(C)
vol_history = zeros(max_loop,1);
mma_state = struct();
beta = 1.0; 
eta = 0.5;

for iter = 1:max_loop
    penal_rho = 1.0;
    beta = min(8.0, 1.0 + 7.0 * ((iter - 1) / 100));

    [x_tilde, x_phys] = filter_variables(x_topo, H, Hs, beta, eta);
    [sK, KE_all, D_e_all] = compute_element_stiffness(x_phys, x_rhoi, x_theta, D_candidates, D_void, penal, penal_rho, K_basis);
    
    K = sparse(Iar(:,1), Iar(:,2), sK, ndof, ndof);
    K = (K + K') / 2; 
    
    % ================= 【核心修改 3：4列基位移求解】 =================
    U_basis = zeros(ndof, 4);
    U_basis(freedofs, :) = K(freedofs, freedofs) \ F_basis(freedofs, :);
    C_basis = U_basis' * F_basis; % 生成 4x4 的基柔顺度矩阵
    
    [mean_C, std_C, W_mat] = compute_robust_weights_moments(ximat, ximat4, C_basis, alpha);
    c = mean_C + alpha * std_C; 
    c_history(iter) = c;
    mu_history(iter) = mean_C;
    std_history(iter) = std_C;
    % ================= 【核心修改 4：4次敏度提取与加权】 =================
    [Q_mat, D_mat] = eig(W_mat);
    lambda = diag(D_mat); % 此时 lambda 有 4 个权重值
    U_eq = U_basis * Q_mat; % 产生 4 列等效位移
    
    % 调用时补全所有原始参数，绝对不报错！
    [dc1_rho, dc1_rhoi, dc1_theta] = compute_sensitivities(x_phys, x_rhoi, x_theta, U_eq(:,1), edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
    [dc2_rho, dc2_rhoi, dc2_theta] = compute_sensitivities(x_phys, x_rhoi, x_theta, U_eq(:,2), edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
    [dc3_rho, dc3_rhoi, dc3_theta] = compute_sensitivities(x_phys, x_rhoi, x_theta, U_eq(:,3), edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
    [dc4_rho, dc4_rhoi, dc4_theta] = compute_sensitivities(x_phys, x_rhoi, x_theta, U_eq(:,4), edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
    
    % 按照 4 个特征值进行完美加权融合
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
    
    fprintf('It.:%3d | Robust Obj.: %8.2f (Mu: %8.2f, Std: %8.2f) | Vol.: %5.3f | err: %6.4f\n', ...
            iter, c, mean_C, std_C, v, err_val);
        
    if mod(iter, 5) == 0 || iter == 1 || is_converged
        plot_topology_and_fiber(x_phys, x_rhoi, x_theta, m);
    end
    
    if is_converged; disp(['Converged at iteration ', num2str(iter), '!']); break; end
end

% （这里是 for iter = 1:max_loop 的 end）

% ================= 【修改 3：文献级收敛曲线与独立数值报告】 =================
disp('======================================================');
disp('              稳健优化最终结果报告 (Final Report)       ');
disp('======================================================');
fprintf('综合稳健目标函数 J(c)   : %10.4f\n', c_history(iter));
fprintf('柔度期望值 / 均值 mu(C) : %10.4f  <-- (反映日常平均刚度)\n', mu_history(iter));
fprintf('柔度标准差 sigma(C)     : %10.4f  <-- (反映对抗极端风险能力)\n', std_history(iter));
disp('======================================================');

% 绘制顶级期刊标准的双轴收敛图
figure('Name', '文献级收敛曲线 (Convergence History)', 'Color', 'w');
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
title('Convergence History of Robust Topology Optimization', 'FontSize', 14);
lgd = legend('Location', 'northeast', 'FontSize', 11);
legend('boxoff');
grid on;
set(gca, 'FontSize', 11, 'LineWidth', 1.2);

% ================= 终极后处理 ================= 
disp('--- 启动 FPTO 平滑后处理 ---');
[ve_smooth, ls_threshold] = post_process_smooth(x_phys, x_rhoi, x_theta, m);

disp('--- 启动连续纤维流场积分 (HD超清渲染) ---');
post_process_streamline(x_phys, x_rhoi, x_theta, m, ls_threshold);

%% ================= 附加局部函数 ================= %%

function [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Robust_Cantilever(nelx, nely)
    ndof = 2 * (nelx + 1) * (nely + 1);
    
    fixednodes = 1:(nely+1);
    fixeddofs = [2*fixednodes-1, 2*fixednodes];
    freedofs = setdiff(1:ndof, fixeddofs);
    
    top_right_node = nelx*(nely+1) + 1;
    bottom_right_node = (nelx+1)*(nely+1);
    
    % 【扩展为 4 列】：右上X, 右上Y, 右下X, 右下Y
    F_basis = sparse([2*top_right_node-1, 2*top_right_node, 2*bottom_right_node-1, 2*bottom_right_node], ...
                     [1, 2, 3, 4], ...
                     [1, 1, 1, 1], ndof, 4);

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
    % 【矩阵升维为 4x4】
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