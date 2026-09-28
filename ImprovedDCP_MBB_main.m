% 多载荷 MBB 梁结构与连续材料方向协同拓扑优化主程序
clear; clc; close all;

%% ================= 第一阶段：前处理与初始化 ================= %%
disp('--- Phase 1: Initialization & Pre-processing (MBB Beam) ---');

% 1. 优化参数初始化 (根据文献要求: 100x50 网格)
nelx = 100; 
nely = 50;          
volfrac = 0.4;      
rmin = 5.0;         
penal = 3.0;        
max_loop = 600;     
m = 2;              % 子区间选择变量的个数 (m=2 即 4 种颜色区间)
n_sub = 2^m;        
num_elements = nely * nelx;

% 2. 材料与有限元初始化
[D0, D_void] = init_material();
[F, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_MBB(nelx, nely);
K_basis = compute_K_basis();

% 3. 初始化设计变量
x_topo  = 0.5 * ones(nely, nelx);          
x_rhoi  = 0.5 * ones(nely, nelx, m);       
x_theta = zeros(nely, nelx);               

[H, Hs] = prepare_filter(nelx, nely, rmin);
D_candidates = generate_candidates(D0, n_sub); % 这里可以换回老函数生成器以对比效果

%% ================= 启动优化主循环 ================= %%
disp('--- Starting Optimization Loop (Multi-Load Cases) ---');
c_history = zeros(max_loop,1);
mma_state = struct();
beta = 1.0; 
eta = 0.5;
weight = 1/3; % 三个工况的均等权重

for iter = 1:max_loop
    penal_rho = 1.0;
    beta = min(8.0, 1.0 + 7.0 * ((iter - 1) / 100));

 % === Phase 2: 过滤与插值 ===
    [x_tilde, x_phys] = filter_variables(x_topo, H, Hs, beta, eta);
    [sK, KE_all, D_e_all] = compute_element_stiffness(x_phys, x_rhoi, x_theta, D_candidates, D_void, penal, penal_rho, K_basis);
    
    % === Phase 3: 有限元求解 (单工况：三力同时施加) ===
    K = sparse(Iar(:,1), Iar(:,2), sK, ndof, ndof);
    K = (K + K') / 2; 
    
    % 【核心修改】：将三列独立载荷按行求和，合并为一个单列载荷向量
    F_simultaneous = sum(F, 2); 
    
    U = zeros(ndof, 1);
    U(freedofs) = K(freedofs, freedofs) \ F_simultaneous(freedofs);
    
    % === Phase 4: 敏度分析 (退回标准单工况) ===
    c = F_simultaneous' * U;
    c_history(iter) = c;
    
    [dc_drho0_phys, dc_drhoi, dc_dtheta] = compute_sensitivities(x_phys, x_rhoi, x_theta, U, edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
    
    dc_dtopo = filter_sensitivities(dc_drho0_phys, x_tilde, H, Hs, beta, eta);
    
    % 计算体积及敏度
    [v, dv_dtopo, dv_drhoi, dv_dtheta] = compute_volume_constraints(x_phys, x_tilde, H, Hs, beta, eta, m);
    
    % === Phase 5: MMA 更新 ===
    [x_topo, x_rhoi, x_theta, mma_state] = update_variables_mma(...
        x_topo, x_rhoi, x_theta, dc_dtopo, dc_drhoi, dc_dtheta, ...
        v, dv_dtopo, dv_drhoi, dv_dtheta, volfrac, n_sub, iter, mma_state, c);
    
    % 收敛判断
    [is_converged, err_val] = check_convergence(c_history);
    
    fprintf('It.:%3d | Comp.: %8.2f | Vol.: %5.3f | err: %6.4f | prho: %3.1f \n', ...
            iter, c, v, err_val, penal_rho);
        
    if mod(iter, 5) == 0 || iter == 1 || is_converged
        plot_topology_and_fiber(x_phys, x_rhoi, x_theta, m);
    end
    
    if is_converged
        disp(['Optimization converged at iteration ', num2str(iter), '!']);
        break;
    end
end

% ================= 优化完成，进行后处理 ================= 
disp('--- 启动 FPTO 平滑后处理 ---');
[ve_smooth, ls_threshold] = post_process_smooth(x_phys, x_rhoi, x_theta, m);

% ================= 调用流函数路径拟合 ================= 
disp('--- 启动连续纤维流场积分 ---');
post_process_streamline_MBB(x_phys, x_rhoi, x_theta, m, ls_threshold);

