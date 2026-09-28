% =========================================================================
% 确定性连续纤维拓扑优化 (Deterministic Topology Optimization with Continuous Fibers)
% 算例：文献 5.4节 - L形结构受集中荷载 (Deterministic L-Shape)
% =========================================================================
clear; clc; close all;

%% ================= 第一阶段：前处理与参数初始化 ================= %%
disp('--- Phase 1: Initialization (Deterministic L-Shape) ---');

nelx = 160;         
nely = 160;         
volfrac = 0.30;      
rmin = 6.0;         
penal = 3.0;        
max_loop = 600;      
m = 2;              
n_sub = 2^m;        

% 定义被动空洞区域 (右上角挖空)
passive = zeros(nely, nelx);
passive(1:(nely/2), (nelx/2 + 1):nelx) = 1; 

% 1. 材料与有限元初始化
[D0, D_void] = init_material();
[F, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Deterministic_LShape(nelx, nely);
K_basis = compute_K_basis();
D_candidates = generate_candidates(D0, n_sub);

% 2. 初始化设计变量与过滤矩阵
x_topo  = 0.5 * ones(nely, nelx);          
x_topo(passive == 1) = 0.001; 

x_rhoi  = 0.5 * ones(nely, nelx, m);       
x_theta = zeros(nely, nelx);               

disp('--- 正在预计算过滤矩阵 (Fixed rmin) ---');
[H, Hs] = prepare_filter(nelx, nely, rmin);

c_history = zeros(max_loop,1); 
vol_history = zeros(max_loop,1);
mma_state = struct(); 
beta = 1.0; 
eta = 0.5;

%% ================= 第二阶段：启动优化主循环 ================= %%
disp('--- Starting Deterministic Optimization Loop ---');

for iter = 1:max_loop
    penal_rho = 1.0;
    beta = min(8.0, 1.0 + 7.0 * ((iter - 1) / 100));

    [x_tilde, x_phys] = filter_variables(x_topo, H, Hs, beta, eta);
    
    % 强制压制被动区域
    x_phys(passive == 1) = 0.001;
    x_tilde(passive == 1) = 0.001;
    
    [sK, ~, ~] = compute_element_stiffness(x_phys, x_rhoi, x_theta, D_candidates, D_void, penal, penal_rho, K_basis);
    
    K = sparse(Iar(:,1), Iar(:,2), sK, ndof, ndof); 
    K = (K + K') / 2; 
    
    U = zeros(ndof, 1);
    U(freedofs) = K(freedofs, freedofs) \ F(freedofs);
    
    % 目标函数与历史记录
    c = F' * U;
    c_history(iter) = c;
    
    % 敏度分析
    [dc_drho0_phys, dc_drhoi, dc_dtheta] = compute_sensitivities(x_phys, x_rhoi, x_theta, U, edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
    
    % 屏蔽被动区域敏度
    dc_drho0_phys(passive == 1) = 0;
    
    dc_dtopo = filter_sensitivities(dc_drho0_phys, x_tilde, H, Hs, beta, eta);
    dc_dtopo(passive == 1) = 0;
    
    % 体积约束与敏度
    [v, dv_dtopo, dv_drhoi, dv_dtheta] = compute_volume_constraints(x_phys, x_tilde, H, Hs, beta, eta, m);
    dv_dtopo(passive == 1) = 0;
    vol_history(iter) = v;
    
    % MMA 更新设计变量
    [x_topo, x_rhoi, x_theta, mma_state] = update_variables_mma(...
        x_topo, x_rhoi, x_theta, dc_dtopo, dc_drhoi, dc_dtheta, ...
        v, dv_dtopo, dv_drhoi, dv_dtheta, volfrac, n_sub, iter, mma_state, c);
    
    % 强制被动区重置
    x_topo(passive == 1) = 0.001;
    
    % 收敛判断
    [is_converged, err_val] = check_convergence(c_history);
    
    if mod(iter, 10) == 0 || is_converged
        fprintf('It.:%3d | Obj: %8.2f | Vol: %5.3f | err: %6.4f\n', ...
                iter, c, v, err_val);
    end
    
    if mod(iter, 20) == 0 || is_converged
        plot_topology_and_fiber(x_phys, x_rhoi, x_theta, m);
    end
    
    if is_converged
        disp(['Deterministic L-Shape converged at iteration ', num2str(iter), '!']);
        break; 
    end
end

%% ================= 第三阶段：数据报告与后处理导出 ================= %%
save_prefix = 'LShape_Deterministic';
result_filename = [save_prefix, '_results.mat'];

disp('======================================================');
disp('          确定性 L型梁优化最终结果报告 (Final Report)   ');
disp('======================================================');
fprintf('最终目标函数 (Compliance) c: %10.4f\n', c_history(iter));
disp('======================================================');

% 1. 绘制并导出收敛曲线
fig_conv = figure('Name', 'Convergence History', 'Color', 'w');
yyaxis left
plot(1:iter, c_history(1:iter), 'k-', 'LineWidth', 2.5, 'DisplayName', 'Obj (Compliance)');
ylabel('Objective Value', 'FontSize', 12);
ax = gca;
ax.YAxis(1).Color = 'k';

yyaxis right
plot(1:iter, vol_history(1:iter), 'color', [0.25, 0.45, 0.10], 'LineStyle', '-', 'LineWidth', 2, 'DisplayName', 'Volume Fraction');
ylabel('Volume Fraction', 'FontSize', 12);
ax.YAxis(2).Color = [0.25, 0.45, 0.10];

xlabel('Iteration Number', 'FontSize', 12);
title('Convergence History (Deterministic L-Shape)', 'FontSize', 14);
legend('Location', 'northeast', 'FontSize', 11);
grid on;
set(gca, 'FontSize', 11, 'LineWidth', 1.2);
exportgraphics(fig_conv, [save_prefix, '_Conv.pdf'], 'ContentType', 'vector');

% 2. 运行平滑后处理并导出
disp('--- 正在生成平滑边界图 ---');
[ve_smooth, ls_threshold] = post_process_smooth(x_phys, x_rhoi, x_theta, m);
hx1 = xlabel(sprintf('Compliance = %.2f', c), 'Interpreter', 'tex', 'FontSize', 16, 'FontName', 'Times New Roman', 'Color', 'k');
set(hx1, 'Visible', 'on'); 
exportgraphics(gcf, [save_prefix, '_Smooth.pdf'], 'ContentType', 'vector');

% 3. 运行流线积分并导出
disp('--- 正在生成连续纤维流线图 ---');
post_process_streamline_L(x_phys, x_rhoi, x_theta, m, ls_threshold);
hx2 = xlabel(sprintf('Compliance = %.2f', c), 'Interpreter', 'tex', 'FontSize', 16, 'FontName', 'Times New Roman', 'Color', 'k');
set(hx2, 'Visible', 'on'); 
exportgraphics(gcf, [save_prefix, '_Streamline.pdf'], 'ContentType', 'vector');

% 4. 保存计算结果
disp(['--- 正在将计算结果保存至 ', result_filename, ' ---']);
save(result_filename, 'x_phys', 'x_rhoi', 'x_theta', 'm', ...
     'c_history', 'vol_history', 'iter', 'volfrac', 'nelx', 'nely', 'ls_threshold');

close all;
disp('L-Shape Deterministic calculation and PDF export completed successfully!');

%% ================= 附加局部函数 ================= %%
function [F, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Deterministic_LShape(nelx, nely)
    ndof = 2 * (nelx + 1) * (nely + 1);
    nodenrs = reshape(1:(1+nelx)*(1+nely), 1+nely, 1+nelx);
    
    % 顶部左侧边界完全固定 (y=1, x 属于 1 到 nelx/2)
    fixednodes = nodenrs(1, 1:(nelx/2 + 1)); 
    fixeddofs = [2*fixednodes-1, 2*fixednodes];
    freedofs = setdiff(1:ndof, fixeddofs);
    
    % 施加荷载点：右侧下边缘的中点 (y = 0.75*nely)
    load_node = nodenrs(round(nely * 0.75) + 1, nelx + 1);
    
    % 确定性载荷：右侧下边缘中点垂直向下的力 (值 -1.0)
    F = sparse(ndof, 1);
    F(2*load_node) = -1.0;

    edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1, nelx*nely, 1);
    edofMat = repmat(edofVec, 1, 8) + repmat([0 1 2*nely+[2 3 0 1] -2 -1], nelx*nely, 1);
    iK = reshape(kron(edofMat,ones(8,1))', 64*nelx*nely, 1);
    jK = reshape(kron(edofMat,ones(1,8))', 64*nelx*nely, 1);
    Iar = [iK, jK];
end
