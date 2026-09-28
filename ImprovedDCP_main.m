% 改进DCP拓扑优化算法主程序
clear; clc; close all;

%% ================= 第一阶段：前处理与初始化 ================= %%
disp('--- Phase 1: Initialization & Pre-processing ---');

% 1. 优化参数初始化
nelx = 100; 
nely = 50;          
volfrac = 0.4;      % 允许的体积分数 (40%)
rmin = 6.0;         % 密度过滤半径
penal = 3.0;        % SIMP模型惩罚因子 (初始可设为3，后续也可分步引入)
max_loop = 600;     % 最大外层迭代步数
m =2 ;              % 子区间选择变量的个数 (论文表明m=1~2即可取得极佳效果)
n_sub = 2^m;        % 对应的材料/子区间总数
% m=1;
% n_sub=1;
num_elements = nely * nelx;

% 2. 材料参数初始化
[D0, D_void] = init_material();
[F, freedofs, edofMat,Iar,ndof] = generate_mesh_and_bc(nelx, nely);
K_basis = compute_K_basis();
% 2. 初始化设计变量
% 根据论文建议，拓扑变量与子区间选择变量默认初始值为0.5，局部连续角度初始值为0
x_topo  = 0.5 * ones(nely, nelx);          % 拓扑变量 rho_0
x_rhoi  = 0.5 * ones(nely, nelx, m);       % m个子区间选择变量 rho_i (三维矩阵)
x_theta = zeros(nely, nelx);               % 局部连续角度变量 theta

disp('Initialization successful. Variables created:');
disp(['Topology Grid: ', num2str(nely), 'x', num2str(nelx)]);
disp(['Sub-intervals (m): ', num2str(m), ' (covering ', num2str(n_sub), ' materials)']);
% 预计算过滤矩阵
[H, Hs] = prepare_filter(nelx, nely, rmin);
% 预生成候选子区间刚度矩阵
D_candidates = generate_candidates_old(D0, n_sub);
% D_candidates = generate_candidates(D0, n_sub);
%% ================= 启动优化主循环 ================= %%
disp('--- Starting Optimization Loop ---');
% 初始化历史记录和参数
c_history = zeros(max_loop,1);
mma_state = struct();
beta = 1.0; 
eta = 0.5;
for iter = 1:max_loop
   % 1. 动态控制子区间惩罚因子 penal_rho (对应文献中的 q)
    % 前 100 步保持 1.0 保证全局搜索，随后缓慢惩罚至 3.0 强制 0-1 离散
    if iter <= 100
        penal_rho = 1.0;
    else
        penal_rho = min(3.0, 1.0 + 2.0 * ((iter - 100) / 200));
    end

    % 2. 动态控制 Heaviside 投影参数 beta
    % 提高上限至 32.0，消除拓扑边界的灰色模糊层
    beta = min(32.0, 1.0 + 31.0 * ((iter - 1) / 300));
    % penal_rho = 3.0; 
     
    % beta = min(8.0, 1.0 + 7.0 * ((iter - 1) / 100));

    % === Phase 2: 过滤与插值 ===
    [x_tilde, x_phys] = filter_variables(x_topo, H, Hs, beta, eta);
    [sK, KE_all, D_e_all] = compute_element_stiffness(x_phys, x_rhoi, x_theta, D_candidates, D_void, penal, penal_rho,K_basis);
    % === Phase 3: 有限元求解 ===
    [U, K] = solve_fea(sK,freedofs, F, Iar,ndof);
    % [c, ce] = compute_compliance2(U, edofMat, KE_all,nelx,nely,num_elements);
    c = F'*U;
    c_history(iter) = c;
    
    % === Phase 4: 敏度分析 ===
    [dc_drho0_phys, dc_drhoi, dc_dtheta] = compute_sensitivities(x_phys, x_rhoi, x_theta, U, edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
    dc_dtopo = filter_sensitivities(dc_drho0_phys, x_tilde, H, Hs, beta, eta);
    
    % 计算体积及敏度
    [v, dv_dtopo, dv_drhoi, dv_dtheta] = compute_volume_constraints(x_phys, x_tilde, H, Hs, beta, eta, m);
    
    % === Phase 5: MMA 更新与收敛检查 ===
    [x_topo, x_rhoi, x_theta, mma_state] = update_variables_mma(...
        x_topo, x_rhoi, x_theta, dc_dtopo, dc_drhoi, dc_dtheta, ...
        v, dv_dtopo, dv_drhoi, dv_dtheta, volfrac, n_sub, iter, mma_state,c);
    
    % 收敛判断
    [is_converged, err_val] = check_convergence(c_history);
    
    % 屏幕打印迭代信息
    fprintf('It.:%3d | Comp.: %8.2f | Vol.: %5.3f | err: %6.4f | prho: %3.1f \n', ...
            iter, c, v, err_val, penal_rho);
        
    % ================= 新增：调用高级协同可视化函数 ================= 
    plot_topology_and_fiber(x_phys, x_rhoi, x_theta, m);
    
    if is_converged
        disp(['Optimization converged at iteration ', num2str(iter), '!']);
        break;
    end
    
    % 缓慢增加 Beta 值促使 0-1 离散 (Heaviside continuation)
    % if mod(iter, 20) == 0 && beta < 8
    %     beta = beta * 2;
    % end
end

% ================= 优化完成，进行后处理 ================= 
disp('--- 启动 FPTO 平滑后处理 ---');
[ve_smooth, ls_threshold] = post_process_smooth(x_phys, x_rhoi, x_theta, m);

% ================= 调用流函数路径拟合 ================= 
disp('--- 启动连续纤维流场积分 ---');
post_process_streamline(x_phys, x_rhoi, x_theta, m, ls_threshold);