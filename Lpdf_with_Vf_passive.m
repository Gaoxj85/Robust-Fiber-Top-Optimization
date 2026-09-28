
function Lpdf_with_Vf_passive()
    % =========================================================================
    % 应变能被动映射的稳健连续纤维拓扑优化 (思路三：被动应力驱动梯度纤维双约束版本)
    % 算例：文献 5.4 节 - L形结构受集中荷载 (被动映射版本)
    % =========================================================================
    
    %% ================= 第一阶段：前处理与参数初始化 ================= %%
    disp('--- 启动文献 5.4 节算例：L形结构 (被动应力驱动版) ---');
    
    % 1. 几何与材料参数设定
    nelx = 160;         % 全局宽度 160
    nely = 160;         % 全局高度 160
    volfrac_solid = 0.30; % 结构固体占有率上限 (Vol_solid <= 30%)
    volfrac_fiber = 0.10; % 纤维总体积分数上限 (Vol_fib <= 10%)
    
    V_f_min = 0.05;     % 局部最低纤维占比
    V_f_max = 0.65;     % 局部最高纤维占比
    
    penal = 3.0;        
    max_loop = 600;       % 生产环境最大迭代次数设为 600 次
    m = 2;              
    n_sub = 2^m;        
    
    % 定义被动空洞区域 (右上角挖空)
    passive = zeros(nely, nelx);
    passive(1:(nely/2), (nelx/2 + 1):nelx) = 1; 
    
    rmin = 6.0;         
    
    % 2. 稳健性抽样与高阶矩计算
    num_samples = 10000; 
    alpha = 1.0;        % 稳健因子
    
    % 幅值与方向双重不确定性抽样
    std_h = 0.1;             % 幅值标准差
    std_theta = pi/18;       % 方向标准差 
    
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
    % 基准参考材料刚度 (用于计算 D_void)
    E_f = 230e9; nu_f = 0.30;
    E_m = 3.0e9; nu_m = 0.40;
    V_f_ref = 0.2;
    E_ref = V_f_ref * E_f + (1 - V_f_ref) * E_m;
    D0_ref = init_material_tensor(V_f_ref, E_ref);
    D_void = 1e-6 * D0_ref;
    
    [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_LShape(nelx, nely);
    K_basis = compute_K_basis();
    
    % 4. 初始化设计变量与过滤矩阵
    x_topo  = 0.5 * ones(nely, nelx);          
    x_topo(passive == 1) = 0.001; 
    
    x_rhoi  = 0.5 * ones(nely, nelx, m);       
    x_theta = zeros(nely, nelx);               
    
    % 初始局部纤维含量设为比例均值
    V_f_e = (volfrac_fiber / volfrac_solid) * ones(nely, nelx);
    V_f_e(passive == 1) = V_f_min;
    
    % 预计算过滤矩阵
    disp('--- 正在预计算过滤矩阵 (Fixed rmin) ---');
    [H, Hs] = prepare_filter(nelx, nely, rmin);
    
    c_history = zeros(max_loop,1);
    mu_history = zeros(max_loop,1);  
    std_history = zeros(max_loop,1); 
    v_solid_history = zeros(max_loop,1);
    v_fib_history = zeros(max_loop,1);
    mma_state = struct();
    
    % 预计算候选方向的变换矩阵 T_k
    T_candidates = cell(n_sub, 1);
    for k = 1:n_sub
        theta_mid = (2*k - 1 - n_sub) / (2 * n_sub) * pi;
        T_candidates{k} = [cos(theta_mid)^2,      sin(theta_mid)^2,      0.5*sin(2*theta_mid);
                           sin(theta_mid)^2,      cos(theta_mid)^2,     -0.5*sin(2*theta_mid);
                          -sin(2*theta_mid),      sin(2*theta_mid),      cos(2*theta_mid)];
    end
    
    %% ================= 第二阶段：启动优化主循环 ================= %%
    disp('--- 启动稳健优化主循环 ---');
    beta = 1.0; 
    eta = 0.5;
    
    for iter = 1:max_loop
        penal_rho = 1.0;
        beta = min(8.0, 1.0 + 7.0 * ((iter - 1) / 100));
    
        [x_tilde, x_phys] = filter_variables(x_topo, H, Hs, beta, eta);
        x_phys(passive == 1) = 0.001;
        x_tilde(passive == 1) = 0.001;
        
        % 计算单元刚度矩阵 (基于上一步计算出的 V_f_e)
        [sK, KE_all] = compute_element_stiffness_vf(x_phys, x_rhoi, x_theta, V_f_e, D_void, penal, penal_rho, K_basis, T_candidates, E_ref);
        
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
        
        % 计算柔度敏度 (Holding V_f_e constant - 被动映射假定)
        dc_drho0_phys = 0; dc_drhoi = 0; dc_dtheta = 0;
        
        for i_dim = 1:length(lambda)
            if abs(lambda(i_dim)) > 1e-6 
                [dc_rho_temp, dc_rhoi_temp, dc_theta_temp] = ...
                    compute_sensitivities_passive(x_phys, x_rhoi, x_theta, V_f_e, U_eq(:,i_dim), edofMat, D_void, penal, penal_rho, K_basis, T_candidates, E_ref);
                dc_drho0_phys = dc_drho0_phys + lambda(i_dim) * dc_rho_temp;
                dc_drhoi      = dc_drhoi      + lambda(i_dim) * dc_rhoi_temp;
                dc_dtheta     = dc_dtheta     + lambda(i_dim) * dc_theta_temp;
            end
        end
        
        % 计算每个单元的鲁棒应变能 (柔度)
        c_element = zeros(nely, nelx);
        idx = 0;
        for i = 1:nelx
            for j = 1:nely
                idx = idx + 1;
                KE = KE_all(:, :, j, i);
                for i_dim = 1:length(lambda)
                    if abs(lambda(i_dim)) > 1e-6
                        Ue = U_eq(edofMat(idx, :), i_dim);
                        c_element(j, i) = c_element(j, i) + lambda(i_dim) * (Ue' * KE * Ue);
                    end
                end
            end
        end
        
        % 二分法确定 k_scale 使得纤维总体积约束被动严格满足
        k_min = 0;
        k_max = 1e12; 
        for bise_iter = 1:50
            k_mid = (k_min + k_max) / 2;
            V_f_temp = min(V_f_max, max(V_f_min, V_f_min + k_mid * c_element));
            v_fib_temp = mean(x_phys(:) .* V_f_temp(:));
            if v_fib_temp > volfrac_fiber
                k_max = k_mid;
            else
                k_min = k_mid;
            end
        end
        V_f_e = min(V_f_max, max(V_f_min, V_f_min + k_min * c_element));
        V_f_e(passive == 1) = V_f_min;
        
        dc_drho0_phys(passive == 1) = 0;
        dc_dtopo = filter_sensitivities(dc_drho0_phys, x_tilde, H, Hs, beta, eta);
        
        % 固相体积分数约束
        [v_solid, dv_solid] = compute_volume_constraints_solid(x_phys, x_tilde, H, Hs, beta, eta, m);
        
        v_solid_history(iter) = v_solid;
        v_fib_history(iter) = mean(x_phys(:) .* V_f_e(:));
        
        % MMA 更新 (只需处理固相体积分数约束)
        [x_topo, x_rhoi, x_theta, mma_state] = update_variables_mma_passive(...
            x_topo, x_rhoi, x_theta, dc_dtopo, dc_drhoi, dc_dtheta, ...
            v_solid, dv_solid, volfrac_solid, n_sub, iter, mma_state, c);
        
        x_topo(passive == 1) = 0.001;
        
        [is_converged, err_val] = check_convergence(c_history);
        
        fprintf('It.:%3d | Obj: %8.2f (Mu: %8.2f, Std: %8.2f) | V_sol: %5.3f | V_fib: %5.3f | err: %6.4f\n', ...
                iter, c, mean_C, std_C, v_solid, v_fib_history(iter), err_val);
            
        if mod(iter, 5) == 0 || iter == 1 || is_converged
            plot_topology_fiber_and_vf_passive(x_phys, x_rhoi, x_theta, V_f_e, m);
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
    fprintf('最终结构体积分数 V_sol   : %10.4f\n', v_solid_history(iter));
    fprintf('最终纤维体积分数 V_fib   : %10.4f\n', v_fib_history(iter));
    disp('======================================================');
    
    figure('Name', 'L形结构被动双约束收敛曲线', 'Color', 'w');
    yyaxis left
    plot(1:iter, c_history(1:iter), 'k-', 'LineWidth', 2.5, 'DisplayName', 'Robust Obj');
    hold on;
    plot(1:iter, mu_history(1:iter), 'b--', 'LineWidth', 2, 'DisplayName', 'Mean: \mu(C)');
    plot(1:iter, std_history(1:iter), 'r-.', 'LineWidth', 2, 'DisplayName', 'Std: \sigma(C)');
    ylabel('Objective Value', 'FontSize', 12);
    ax = gca;
    ax.YAxis(1).Color = 'k';
    
    yyaxis right
    plot(1:iter, v_solid_history(1:iter), 'color', [0.25, 0.45, 0.10], 'LineStyle', '-', 'LineWidth', 2, 'DisplayName', 'Solid Vol Fraction');
    hold on;
    plot(1:iter, v_fib_history(1:iter), 'color', [0.8500, 0.3250, 0.0980], 'LineStyle', ':', 'LineWidth', 2, 'DisplayName', 'Fiber Vol Fraction');
    ylabel('Volume Fraction', 'FontSize', 12);
    ax.YAxis(2).Color = [0.25, 0.45, 0.10];
    
    xlabel('Iteration Number', 'FontSize', 12);
    title('Convergence History (L-Shape, Passive Double Constraints)', 'FontSize', 14);
    lgd = legend('Location', 'northeast', 'FontSize', 11);
    legend('boxoff');
    grid on;
    set(gca, 'FontSize', 11, 'LineWidth', 1.2);
    
    angle_deg = round(std_theta * 180 / pi);
    sigma_f = std_h;
    if alpha == 1.0
        save_prefix = sprintf('LShape_PassiveVol_SigTheta%d_SigF%.2f', angle_deg, sigma_f);
    else
        save_prefix = sprintf('LShape_PassiveVol_SigTheta%d_SigF%.2f_Beta%.1f', angle_deg, sigma_f, alpha);
    end
    
    label_str = sprintf('\\mu(C_{\\omega}) = %.2f, \\sigma(C_{\\omega}) = %.2f, V_{sol} = %.3f, V_{fib} = %.3f', ...
                        mean_C, std_C, v_solid, v_fib_history(iter));
    
    exportgraphics(gcf, [save_prefix, '_Conv.pdf'], 'ContentType', 'vector');
    
    % 运行平滑后处理并导出
    disp(['--- 正在生成并导出 ', save_prefix, ' 的平滑边界与纤维方向图 ---']);
    [ve_smooth, ls_threshold] = post_process_smooth(x_phys, x_rhoi, x_theta, m);
    xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 16, 'FontName', 'Times New Roman', 'Color', 'k');
    set(gca, 'Visible', 'on');
    exportgraphics(gcf, [save_prefix, '_Smooth.pdf'], 'ContentType', 'vector');
    
    % 运行流线积分并导出
    mean_active_vf = mean(V_f_e(x_phys > 0.1));
    disp(['--- 正在生成并导出 ', save_prefix, ' 的连续流线图 ---']);
    post_process_streamline_LL(x_phys, x_rhoi, x_theta, m, ls_threshold, mean_active_vf);
    xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 16, 'FontName', 'Times New Roman', 'Color', 'k');
    set(gca, 'Visible', 'on');
    exportgraphics(gcf, [save_prefix, '_Streamline.pdf'], 'ContentType', 'vector');
    
    disp(['✅ L梁被动双约束工况 ', save_prefix, ' 的所有 PDF 已成功自动导出！']);
end

%% ================= 附加局部函数区 ================= %%

function D0 = init_material_tensor(V_f, E_ref)
    E_f = 230e9;     nu_f = 0.30;
    E_m = 3.0e9;     nu_m = 0.40;
    G_f = E_f / (2 * (1 + nu_f));
    G_m = E_m / (2 * (1 + nu_m));
    
    E11 = V_f * E_f + (1 - V_f) * E_m;
    v12 = V_f * nu_f + (1 - V_f) * nu_m;
    eta_E = (E_f/E_m - 1) / (E_f/E_m + 2);
    E22 = E_m * (1 + 2 * eta_E * V_f) / (1 - eta_E * V_f);
    eta_G = (G_f/G_m - 1) / (G_f/G_m + 1);
    G12 = G_m * (1 + 1 * eta_G * V_f) / (1 - eta_G * V_f);
    v21 = v12 * E22 / E11;
    
    Q11 = E11 / (1 - v12 * v21);
    Q22 = E22 / (1 - v12 * v21);
    Q12 = v12 * E22 / (1 - v12 * v21);
    Q66 = G12;
    D0 = [Q11, Q12, 0; Q12, Q22, 0; 0, 0, Q66] / E_ref;
end

function [sK, KE_all] = compute_element_stiffness_vf(x_phys, x_rhoi, x_theta, V_f_e, D_void, penal_topo, penal_rho, K_basis, T_candidates, E_ref)
    [nely, nelx, m] = size(x_rhoi);
    n_sub = length(T_candidates);
    sK = zeros(64*nelx*nely, 1);
    KE_all = zeros(8, 8, nely, nelx);
    
    E_f = 230e9; E_m = 3.0e9; nu_f = 0.30; nu_m = 0.40;
    G_f = E_f / (2 * (1 + nu_f)); G_m = E_m / (2 * (1 + nu_m));
    eta_E = (E_f/E_m - 1) / (E_f/E_m + 2);
    eta_G = (G_f/G_m - 1) / (G_f/G_m + 1);
    
    idx = 0;
    for i = 1:nelx
        for j = 1:nely
            vf = V_f_e(j, i);
            E11 = vf * E_f + (1 - vf) * E_m;
            v12 = vf * nu_f + (1 - vf) * nu_m;
            E22 = E_m * (1 + 2 * eta_E * vf) / (1 - eta_E * vf);
            G12 = G_m * (1 + 1 * eta_G * vf) / (1 - eta_G * vf);
            v21 = v12 * E22 / E11;
            Q11 = E11 / (1 - v12 * v21);
            Q22 = E22 / (1 - v12 * v21);
            Q12 = v12 * E22 / (1 - v12 * v21);
            Q66 = G12;
            D0_e = [Q11, Q12, 0; Q12, Q22, 0; 0, 0, Q66] / E_ref;
            
            Dn = zeros(3, 3);
            for k = 1:n_sub
                bin_path = dec2bin(k-1, m); 
                W_k = 1.0;
                for var_idx = 1:m
                    rho_val = x_rhoi(j, i, var_idx)^penal_rho;
                    if bin_path(var_idx) == '0'
                        W_k = W_k * (1 - rho_val);
                    else
                        W_k = W_k * rho_val;
                    end
                end
                D_cand = T_candidates{k}' * D0_e * T_candidates{k};
                Dn = Dn + W_k * D_cand;
            end
            
            theta_e = x_theta(j, i);
            T_th = [cos(theta_e)^2,     sin(theta_e)^2,     0.5*sin(2*theta_e);
                    sin(theta_e)^2,     cos(theta_e)^2,    -0.5*sin(2*theta_e);
                   -sin(2*theta_e),     sin(2*theta_e),     cos(2*theta_e)];
            D_DCP = T_th' * Dn * T_th;
            
            rho_p = x_phys(j, i)^penal_topo;
            D_e = D_void + rho_p * (D_DCP - D_void);
            
            KE = D_e(1,1)*K_basis(:,:,1) + D_e(2,2)*K_basis(:,:,2) + D_e(3,3)*K_basis(:,:,3) + ...
                 D_e(1,2)*K_basis(:,:,4) + D_e(1,3)*K_basis(:,:,5) + D_e(2,3)*K_basis(:,:,6);
             
            KE_all(:,:,j,i) = KE;
            sK(idx*64+1 : (idx+1)*64) = KE(:);
            idx = idx + 1;
        end
    end
end

function [dc_drho0_phys, dc_drhoi, dc_dtheta] = compute_sensitivities_passive(x_phys, x_rhoi, x_theta, V_f_e, U, edofMat, D_void, penal_topo, penal_rho, K_basis, T_candidates, E_ref)
    % COMPUTE_SENSITIVITIES_PASSIVE 计算被动映射状态下的拓扑、子区间和角度敏度 (Vf保持常数)
    [nely, nelx, m] = size(x_rhoi);
    n_sub = length(T_candidates);
    U_e_all = U(edofMat); 
    
    dc_drho0_phys = zeros(nely, nelx);
    dc_dtheta = zeros(nely, nelx);
    dc_drhoi = zeros(nely, nelx, m);
    
    assemble_K = @(D) D(1,1)*K_basis(:,:,1) + D(2,2)*K_basis(:,:,2) + D(3,3)*K_basis(:,:,3) + ...
                      D(1,2)*K_basis(:,:,4) + D(1,3)*K_basis(:,:,5) + D(2,3)*K_basis(:,:,6);
                  
    K_void = assemble_K(D_void);
    
    E_f = 230e9; E_m = 3.0e9; nu_f = 0.30; nu_m = 0.40;
    G_f = E_f / (2 * (1 + nu_f)); G_m = E_m / (2 * (1 + nu_m));
    eta_E = (E_f/E_m - 1) / (E_f/E_m + 2);
    eta_G = (G_f/G_m - 1) / (G_f/G_m + 1);
    
    idx = 0;
    for i = 1:nelx
        for j = 1:nely
            idx = idx + 1;
            Ue = U_e_all(idx, :)';
            
            vf = V_f_e(j, i);
            E11 = vf * E_f + (1 - vf) * E_m;
            v12 = vf * nu_f + (1 - vf) * nu_m;
            E22 = E_m * (1 + 2 * eta_E * vf) / (1 - eta_E * vf);
            G12 = G_m * (1 + 1 * eta_G * vf) / (1 - eta_G * vf);
            v21 = v12 * E22 / E11;
            Q11 = E11 / (1 - v12 * v21);
            Q22 = E22 / (1 - v12 * v21);
            Q12 = v12 * E22 / (1 - v12 * v21);
            Q66 = G12;
            D0_e = [Q11, Q12, 0; Q12, Q22, 0; 0, 0, Q66] / E_ref;
            
            Dn = zeros(3, 3);
            dDn_drhoi = zeros(3, 3, m);
            
            for k = 1:n_sub
                bin_path = dec2bin(k-1, m); 
                f_vals = zeros(m, 1);
                df_vals = zeros(m, 1);
                
                for var_idx = 1:m
                    rho_v = x_rhoi(j, i, var_idx);
                    rp = rho_v^penal_rho;
                    drp = penal_rho * rho_v^(max(penal_rho-1, 0));
                    if bin_path(var_idx) == '0'
                        f_vals(var_idx) = 1 - rp;
                        df_vals(var_idx) = -drp;
                    else
                        f_vals(var_idx) = rp;
                        df_vals(var_idx) = drp;
                    end
                end
                
                W_k = prod(f_vals);
                D_cand = T_candidates{k}' * D0_e * T_candidates{k};
                Dn = Dn + W_k * D_cand;
                
                for var_idx = 1:m
                    dW_drho_v = df_vals(var_idx);
                    for w = 1:m
                        if w ~= var_idx
                            dW_drho_v = dW_drho_v * f_vals(w);
                        end
                    end
                    dDn_drhoi(:,:,var_idx) = dDn_drhoi(:,:,var_idx) + dW_drho_v * D_cand;
                end
            end
            
            th = x_theta(j, i);
            T_th = [cos(th)^2,     sin(th)^2,     0.5*sin(2*th);
                    sin(th)^2,     cos(th)^2,    -0.5*sin(2*th);
                   -sin(2*th),     sin(2*th),     cos(2*th)];
               
            dT_dth = [-sin(2*th),   sin(2*th),    cos(2*th);
                       sin(2*th),  -sin(2*th),   -cos(2*th);
                      -2*cos(2*th), 2*cos(2*th), -2*sin(2*th)];
                  
            D_DCP = T_th' * Dn * T_th;
            dD_dtheta = dT_dth' * Dn * T_th + T_th' * Dn * dT_dth;
            
            rho0 = x_phys(j, i);
            rho_p = rho0^penal_topo;
            drho_p = penal_topo * rho0^(max(penal_topo-1, 0));
            
            K_DCP = assemble_K(D_DCP);
            dc_drho0_phys(j, i) = -drho_p * Ue' * (K_DCP - K_void) * Ue;
            
            K_dtheta = assemble_K(dD_dtheta);
            dc_dtheta(j, i) = -rho_p * Ue' * K_dtheta * Ue;
            
            for var_idx = 1:m
                dD_drhoi_mapped = T_th' * dDn_drhoi(:,:,var_idx) * T_th;
                K_drhoi = assemble_K(dD_drhoi_mapped);
                dc_drhoi(j, i, var_idx) = -rho_p * Ue' * K_drhoi * Ue;
            end
        end
    end
end

function [v_solid, dv_solid] = compute_volume_constraints_solid(x_phys, x_tilde, H, Hs, beta, eta, m)
    [nely, nelx] = size(x_phys);
    v_solid = mean(x_phys(:)); 
    dv_dphys = ones(nely, nelx) / (nelx * nely);
    dx_phys_dtilde = beta * (1 - tanh(beta * (x_tilde - eta)).^2) ./ ...
                     (tanh(beta * eta) + tanh(beta * (1 - eta)));
    dv_dtilde = dv_dphys .* dx_phys_dtilde;
    dv_dtopo_vec = H * (dv_dtilde(:) ./ Hs);
    dv_solid.dtopo = reshape(dv_dtopo_vec, nely, nelx);
    dv_solid.drhoi = zeros(nely, nelx, m);
    dv_solid.dtheta = zeros(nely, nelx);
end

function [x_topo_new, x_rhoi_new, x_theta_new, mma_state] = update_variables_mma_passive(...
    x_topo, x_rhoi, x_theta, dc_dtopo, dc_drhoi, dc_dtheta, ...
    v_solid, dv_solid, volfrac_solid, n_sub, iter, mma_state, f0val)
    
    [nely, nelx, m] = size(x_rhoi);
    N_topo = nely * nelx;
    N_rhoi = nely * nelx * m;
    N_theta = nely * nelx;
    
    xval = [x_topo(:); x_rhoi(:); x_theta(:)];
    df0dx = [dc_dtopo(:); dc_drhoi(:); dc_dtheta(:)];
    
    fval = v_solid / volfrac_solid - 1.0;
    dfdx = [dv_solid.dtopo(:); dv_solid.drhoi(:); dv_solid.dtheta(:)]' / volfrac_solid;
    
    n_mma = length(xval);
    m_mma = 1;
    if iter == 1
        mma_state.xold1 = xval;
        mma_state.xold2 = xval;
        mma_state.low = zeros(n_mma, 1);
        mma_state.upp = zeros(n_mma, 1);
    end
    
    move_rho = 0.1; 
    theta_bound = pi / (2 * n_sub); 
    move_theta = 0.2 * theta_bound; 
    
    move_vector = [move_rho * ones(N_topo, 1); 
                   move_rho * ones(N_rhoi, 1); 
                   move_theta * ones(N_theta, 1)];
               
    abs_min = [zeros(N_topo, 1); zeros(N_rhoi, 1); -theta_bound * ones(N_theta, 1)];
    abs_max = [ones(N_topo, 1);  ones(N_rhoi, 1);   theta_bound * ones(N_theta, 1)];
    
    xmin = max(abs_min, xval - move_vector);
    xmax = min(abs_max, xval + move_vector);
    
    a0 = 1; a = 0; c_mma = 1000; d = 0;
    
    [xmma, ~, ~, ~, ~, ~, ~, ~, ~, mma_state.low, mma_state.upp] = ...
        mmasub(m_mma, n_mma, iter, xval, xmin, xmax, ...
               mma_state.xold1, mma_state.xold2, ...
               f0val, df0dx, fval, dfdx, mma_state.low, mma_state.upp, a0, a, c_mma, d);
           
    mma_state.xold2 = mma_state.xold1;
    mma_state.xold1 = xval;
    
    x_topo_new  = reshape(xmma(1 : N_topo), nely, nelx);
    x_rhoi_new  = reshape(xmma(N_topo + 1 : N_topo + N_rhoi), nely, nelx, m);
    x_theta_new = reshape(xmma(N_topo + N_rhoi + 1 : end), nely, nelx);
end

function plot_topology_fiber_and_vf_passive(x_phys, x_rhoi, x_theta, V_f_e, m)
    persistent f_handle;
    if isempty(f_handle) || ~isvalid(f_handle)
        f_handle = figure('Name', 'L梁 concurrent TO (被动应力驱动) - 拓扑与纤维含量分布', 'Color', 'w', 'Position', [100, 100, 1000, 420]);
    else
        figure(f_handle);
    end
    clf;
    
    [nely, nelx] = size(x_phys);
    n_sub = 2^m;
    
    % Subplot 1: 拓扑结构与纤维朝向
    subplot(1, 2, 1);
    hold on; box on; axis equal;
    imagesc(1 - x_phys);
    colormap(gca, 'gray');
    clim([0 1]);
    
    color_map = lines(n_sub);
    theta_mid_vec = (2*(1:n_sub) - 1 - n_sub) / (2 * n_sub) * pi;
    
    for j = 1:4:nely
        for i = 1:4:nelx
            if x_phys(j, i) > 0.4
                W = zeros(n_sub, 1);
                for k = 1:n_sub
                    bin_path = dec2bin(k-1, m);
                    W_k = 1.0;
                    for var_idx = 1:m
                        rho_val = x_rhoi(j, i, var_idx);
                        if bin_path(var_idx) == '0'
                            W_k = W_k * (1 - rho_val);
                        else
                            W_k = W_k * rho_val;
                        end
                    end
                    W(k) = W_k;
                end
                
                [~, max_idx] = max(W);
                angle_opt = theta_mid_vec(max_idx) + x_theta(j, i);
                
                len = 2.0;
                dx = len * cos(angle_opt);
                dy = -len * sin(angle_opt);
                plot([i - dx, i + dx], [j - dy, j + dy], 'Color', color_map(max_idx, :), 'LineWidth', 1.0);
            end
        end
    end
    set(gca, 'YDir', 'reverse'); % 锁定 Y 轴方向，防倒置
    title('拓扑结构与主要纤维方向', 'FontSize', 12, 'FontWeight', 'bold');
    axis off;
    hold off;
    
    % Subplot 2: 纤维含量 V_f 渐变云图
    subplot(1, 2, 2);
    hold on; box on; axis equal;
    
    V_f_disp = V_f_e;
    V_f_disp(x_phys < 0.1) = NaN; % 仅在实体区域绘制颜色
    
    imagesc(V_f_disp);
    colormap(gca, 'parula');
    colorbar;
    clim([0.05, 0.65]);
    set(gca, 'YDir', 'reverse'); % 锁定 Y 轴方向，与左图对齐
    title('局部纤维体积分数 V_f 空间分布', 'FontSize', 12, 'FontWeight', 'bold');
    axis off;
    hold off;
    
    drawnow;
end

function [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_LShape(nelx, nely)
    ndof = 2 * (nelx + 1) * (nely + 1);
    nodenrs = reshape(1:(1+nelx)*(1+nely), 1+nely, 1+nelx);
    
    fixednodes = nodenrs(1, 1:(nelx/2 + 1)); 
    fixeddofs = [2*fixednodes-1, 2*fixednodes];
    freedofs = setdiff(1:ndof, fixeddofs);
    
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

function [H, Hs] = prepare_filter(nelx, nely, rmin)
    iH = zeros(nelx*nely*(2*(ceil(rmin)-1)+1)^2, 1);
    jH = zeros(size(iH));
    sH = zeros(size(iH));
    k = 0;
    for i1 = 1:nelx
        for j1 = 1:nely
            e1 = (i1-1)*nely+j1;
            for i2 = max(i1-ceil(rmin)+1, 1):min(i1+ceil(rmin)-1, nelx)
                for j2 = max(j1-ceil(rmin)+1, 1):min(j1+ceil(rmin)-1, nely)
                    e2 = (i2-1)*nely+j2;
                    v = rmin - sqrt((i1-i2)^2 + (j1-j2)^2);
                    if v > 0
                        k = k + 1;
                        iH(k) = e1;
                        jH(k) = e2;
                        sH(k) = v;
                    end
                end
            end
        end
    end
    H = sparse(iH(1:k), jH(1:k), sH(1:k), nelx*nely, nelx*nely);
    Hs = sum(H, 2);
end

function [x_tilde, x_phys] = filter_variables(x, H, Hs, beta, eta)
    x_tilde = reshape(H * x(:) ./ Hs, size(x));
    x_phys = (tanh(beta * eta) + tanh(beta * (x_tilde - eta))) / ...
             (tanh(beta * eta) + tanh(beta * (1 - eta)));
end

function dc_dtopo = filter_sensitivities(dc_drho0_phys, x_tilde, H, Hs, beta, eta)
    dx_phys_dtilde = beta * (1 - tanh(beta * (x_tilde - eta)).^2) ./ ...
                     (tanh(beta * eta) + tanh(beta * (1 - eta)));
    dc_dtilde = dc_drho0_phys .* dx_phys_dtilde;
    dc_dtopo_vec = H * (dc_dtilde(:) ./ Hs);
    dc_dtopo = reshape(dc_dtopo_vec, size(x_tilde));
end

function [is_converged, err_val] = check_convergence(c_history)
    iter = find(c_history == 0, 1) - 1;
    if isempty(iter); iter = length(c_history); end
    if iter < 10
        is_converged = false;
        err_val = Inf;
    else
        err_val = abs(mean(c_history(iter-4:iter)) - mean(c_history(iter-9:iter-5))) / mean(c_history(iter-4:iter));
        is_converged = err_val < 0.005;
    end
end

