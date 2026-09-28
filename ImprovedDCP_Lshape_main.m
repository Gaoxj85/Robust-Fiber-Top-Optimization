% L 型梁结构与连续材料方向协同拓扑优化主程序 (复现文献 L-shaped beam)
clear; clc; close all;

%% ================= 第一阶段：前处理与初始化 ================= %%
disp('--- Phase 1: Initialization & Pre-processing (L-Shape) ---');

% 1. 优化参数初始化
nelx = 80; 
nely = 80;          
% L 型梁有效面积占 80x80 的 75%，文献设定材料利用率为有效面积的 40%
volfrac = 0.4 * 0.75; 
rmin = 5.0;         
penal = 3.0;        
max_loop = 600;     
m = 2;              % 子区间选择变量的个数
n_sub = 2^m;        
num_elements = nely * nelx;

% 2. 材料与有限元初始化
[D0, D_void] = init_material();
[F, freedofs, edofMat, Iar, ndof, passive] = generate_mesh_and_bc_Lshape(nelx, nely);
K_basis = compute_K_basis();

% 3. 初始化设计变量
x_topo  = 0.5 * ones(nely, nelx);          
x_topo(passive) = 0; % 强制初始被动区域为空洞
x_rhoi  = 0.5 * ones(nely, nelx, m);       
x_theta = zeros(nely, nelx);  

% % 最劣初始解
% % 【修改点 1】：子区间选择变量全设为上限 1.0
% x_rhoi  = 1.0 * ones(nely, nelx, m);       
% % 【修改点 2】：连续角度变量设为边界值 pi/(2*n_sub)
% x_theta = (pi / (2 * n_sub)) * ones(nely, nelx);

[H, Hs] = prepare_filter(nelx, nely, rmin);
D_candidates = generate_candidates_old(D0, n_sub);
% order_list = [2, 1, 4, 3]; % 对应文献 Fig 9(a) 的 order = 2143
% order_list = [3, 1, 4, 2]; % 对应文献 Fig 9(b) 的 order = 3142
% order_list = [4, 3, 2, 1];   % 对应文献 Fig 9(c) 的 order = 4321
% D_candidates = D_candidates(order_list); % 重新排列候选刚度矩阵
%% ================= 启动优化主循环 ================= %%
disp('--- Starting Optimization Loop ---');
c_history = zeros(max_loop,1);
mma_state = struct();
beta = 1.0; 
eta = 0.5;

for iter = 1:max_loop
    penal_rho = 1.0;
    beta = min(8.0, 1.0 + 7.0 * ((iter - 1) / 100));

    % === Phase 2: 过滤与插值 ===
    x_topo(passive) = 0; % 强制被动区域拓扑变量为 0
    [x_tilde, x_phys] = filter_variables(x_topo, H, Hs, beta, eta);
    x_phys(passive) = 0; % 严格切断被动区域的物理密度
    
    [sK, KE_all, D_e_all] = compute_element_stiffness(x_phys, x_rhoi, x_theta, D_candidates, D_void, penal, penal_rho, K_basis);
    
    % === Phase 3: 有限元求解 ===
    [U, K] = solve_fea(sK, freedofs, F, Iar, ndof);
    c = F'*U;
    c_history(iter) = c;
    
    % === Phase 4: 敏度分析 ===
    [dc_drho0_phys, dc_drhoi, dc_dtheta] = compute_sensitivities(x_phys, x_rhoi, x_theta, U, edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
    
    % 【关键】：屏蔽被动区域的敏度，防止 MMA 和滤波器生成伪影
    dc_drho0_phys(passive) = 0;
    dc_dtheta(passive) = 0;
    for i_sub = 1:m
        temp = dc_drhoi(:,:,i_sub);
        temp(passive) = 0;
        dc_drhoi(:,:,i_sub) = temp;
    end
    
    dc_dtopo = filter_sensitivities(dc_drho0_phys, x_tilde, H, Hs, beta, eta);
    dc_dtopo(passive) = 0; % 过滤后再次清除被动区域敏度扩散
    
    % 计算体积及敏度
    [v, dv_dtopo, dv_drhoi, dv_dtheta] = compute_volume_constraints(x_phys, x_tilde, H, Hs, beta, eta, m);
    dv_dtopo(passive) = 0; 
    
    % === Phase 5: MMA 更新与收敛检查 ===
    [x_topo, x_rhoi, x_theta, mma_state] = update_variables_mma(...
        x_topo, x_rhoi, x_theta, dc_dtopo, dc_drhoi, dc_dtheta, ...
        v, dv_dtopo, dv_drhoi, dv_dtheta, volfrac, n_sub, iter, mma_state, c);
    
    % 再次硬性修剪
    x_topo(passive) = 0; 

    % 收敛判断
    [is_converged, err_val] = check_convergence(c_history);
    
    fprintf('It.:%3d | Comp.: %8.2f | Vol.: %5.3f | err: %6.4f | prho: %3.1f \n', ...
            iter, c, v, err_val, penal_rho);
        
    % 绘图 (你原有的绘图代码可以直接兼容，空洞区域 x_phys 为 0 不会画出线条)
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
post_process_streamline_L(x_phys, x_rhoi, x_theta, m, ls_threshold);