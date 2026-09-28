% =========================================================================
% 基准测试脚本: 三大算例计算效率定量测试 (Benchmark Efficiency Study)
% 针对 Reviewer 4 (Comment 4.1), Reviewer 1 (1.1), Reviewer 3 (3.14, 3.18)
% =========================================================================
function benchmark_efficiency_study()
    clear; clc; close all;
    
    fprintf('========================================================================\n');
    fprintf('     Robust Topology Optimization - Computational Efficiency Benchmark  \n');
    fprintf('========================================================================\n');
    
    % 1. 系统与硬件环境检测
    fprintf('\n[1/4] Detecting Hardware and System Environment...\n');
    matlab_ver = version;
    num_cores = feature('numcores');
    fprintf('   MATLAB Version : %s\n', matlab_ver);
    fprintf('   CPU Cores      : %d logical cores\n', num_cores);
    
    % 2. 定义三大算例测试集
    cases = struct();
    
    % Case 1: Cantilever Beam (100 x 50)
    cases(1).name = 'Cantilever Beam';
    cases(1).nelx = 100;
    cases(1).nely = 50;
    cases(1).volfrac = 0.4;
    cases(1).rmin = 6.0;
    cases(1).m = 2;
    cases(1).alpha = 1.0;
    cases(1).typical_iters = 250;
    cases(1).type = 'cantilever';
    
    % Case 2: Column Structure (120 x 180)
    cases(2).name = 'Column Structure';
    cases(2).nelx = 120;
    cases(2).nely = 180;
    cases(2).volfrac = 0.3;
    cases(2).rmin = 6.0;
    cases(2).m = 2;
    cases(2).alpha = 1.0;
    cases(2).typical_iters = 260;
    cases(2).type = 'column';
    
    % Case 3: L-shaped Beam (160 x 160 with passive void)
    cases(3).name = 'L-shaped Beam';
    cases(3).nelx = 160;
    cases(3).nely = 160;
    cases(3).volfrac = 0.3;
    cases(3).rmin = 6.0;
    cases(3).m = 2;
    cases(3).alpha = 1.0;
    cases(3).typical_iters = 300;
    cases(3).type = 'lshape';
    
    results = {};
    num_warmup = 2;
    num_measure = 5;
    
    % 3. 逐个算例测试
    for c_idx = 1:length(cases)
        c = cases(c_idx);
        fprintf('\n------------------------------------------------------------------------\n');
        fprintf('[%d/%d] Benchmarking Case: %s\n', c_idx+1, length(cases)+1, c.name);
        fprintf('------------------------------------------------------------------------\n');
        
        nelx = c.nelx; nely = c.nely;
        m = c.m; n_sub = 2^m;
        rmin = c.rmin; volfrac = c.volfrac; alpha = c.alpha;
        penal = 3.0; penal_rho = 1.0; beta = 1.0; eta = 0.5;
        
        % 材料与基础
        [D0, D_void] = init_material();
        K_basis = compute_K_basis();
        D_candidates = generate_candidates(D0, n_sub);
        [H, Hs] = prepare_filter(nelx, nely, rmin);
        
        % 变量初始化
        x_topo = 0.5 * ones(nely, nelx);
        x_rhoi = 0.5 * ones(nely, nelx, m);
        x_theta = zeros(nely, nelx);
        
        % 边界条件与网格生成
        switch c.type
            case 'cantilever'
                [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Robust_Cantilever(nelx, nely);
                num_elem = nelx * nely;
                num_vars = num_elem * (1 + m + 1);
                N_f = size(F_basis, 2);
                
                fprintf('   -> Measuring offline sampling time (10^7 samples)... ');
                tic;
                N_samples = 1e7;
                % 模拟 10^7 个样本的离线张量计算
                mag1 = normrnd(1.0, 0.3, [N_samples, 1]);
                mag2 = normrnd(1.0, 0.3, [N_samples, 1]);
                Xi_mat = [zeros(N_samples, 1), mag1, zeros(N_samples, 1), mag2];
                ximat = (Xi_mat' * Xi_mat) / N_samples;
                ximat4 = zeros(4, 4, 4, 4);
                % 仅需要有效自由度的4阶矩
                for ii = [2, 4]
                    for jj = [2, 4]
                        for kk = [2, 4]
                            for ll = [2, 4]
                                ximat4(ii,jj,kk,ll) = mean(Xi_mat(:,ii).*Xi_mat(:,jj).*Xi_mat(:,kk).*Xi_mat(:,ll));
                            end
                        end
                    end
                end
                t_offline = toc;
                fprintf('%.3f s\n', t_offline);
                
            case 'column'
                [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Column(nelx, nely);
                num_elem = nelx * nely;
                num_vars = num_elem * (1 + m + 1);
                N_f = size(F_basis, 2);
                
                fprintf('   -> Measuring offline sampling time (10^7 samples)... ');
                tic;
                N_samples = 1e7;
                ang = normrnd(-pi/2, pi/6, [N_samples, 1]);
                Xi_mat = [cos(ang), sin(ang)];
                ximat = (Xi_mat' * Xi_mat) / N_samples;
                ximat4 = zeros(2, 2, 2, 2);
                for ii = 1:2
                    for jj = 1:2
                        for kk = 1:2
                            for ll = 1:2
                                ximat4(ii,jj,kk,ll) = mean(Xi_mat(:,ii).*Xi_mat(:,jj).*Xi_mat(:,kk).*Xi_mat(:,ll));
                            end
                        end
                    end
                end
                t_offline = toc;
                fprintf('%.3f s\n', t_offline);
                
            case 'lshape'
                passive = zeros(nely, nelx);
                passive(1:(nely/2), (nelx/2 + 1):nelx) = 1;
                x_topo(passive == 1) = 0.001;
                [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_LShape(nelx, nely);
                active_elem = sum(passive(:) == 0);
                num_elem = nelx * nely;
                num_vars = active_elem * (1 + m + 1);
                N_f = size(F_basis, 2);
                
                fprintf('   -> Measuring offline sampling time (10^7 samples)... ');
                tic;
                N_samples = 1e7;
                ang = normrnd(-pi/2, pi/6, [N_samples, 1]);
                mag = normrnd(1.0, 0.3, [N_samples, 1]);
                Xi_mat = [mag.*cos(ang), mag.*sin(ang)];
                ximat = (Xi_mat' * Xi_mat) / N_samples;
                ximat4 = zeros(2, 2, 2, 2);
                for ii = 1:2
                    for jj = 1:2
                        for kk = 1:2
                            for ll = 1:2
                                ximat4(ii,jj,kk,ll) = mean(Xi_mat(:,ii).*Xi_mat(:,jj).*Xi_mat(:,kk).*Xi_mat(:,ll));
                            end
                        end
                    end
                end
                t_offline = toc;
                fprintf('%.3f s\n', t_offline);
        end
        
        fprintf('   Grid: %dx%d | Total Elements: %d | DOFs: %d | Design Vars: %d | Load Bases: %d\n', ...
            nelx, nely, num_elem, ndof, num_vars, N_f);
        
        % 预热循环 (Warm-up)
        fprintf('   -> Warming up (%d iterations)... ', num_warmup);
        for it = 1:num_warmup
            [x_tilde, x_phys] = filter_variables(x_topo, H, Hs, beta, eta);
            [sK, ~, ~] = compute_element_stiffness(x_phys, x_rhoi, x_theta, D_candidates, D_void, penal, penal_rho, K_basis);
            K = sparse(Iar(:,1), Iar(:,2), sK, ndof, ndof); K = (K + K') / 2;
            K_free = K(freedofs, freedofs);
            U_free = K_free \ F_basis(freedofs, :);
            U_basis = zeros(ndof, N_f);
            U_basis(freedofs, :) = U_free;
            C_basis = U_basis' * F_basis;
            [~, ~, W_mat] = compute_robust_weights_moments_local(ximat, ximat4, C_basis, alpha);
            [Q_mat, D_mat] = eig(W_mat);
            lambda = diag(D_mat);
            U_eq = U_basis * Q_mat;
            dc_drho0_phys = zeros(nely, nelx);
            for i = 1:N_f
                if abs(lambda(i)) > 1e-6
                    [dc_rho, ~, ~] = compute_sensitivities(x_phys, x_rhoi, x_theta, U_eq(:,i), edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
                    dc_drho0_phys = dc_drho0_phys + lambda(i) * dc_rho;
                end
            end
            dc_dtopo = filter_sensitivities(dc_drho0_phys, x_tilde, H, Hs, beta, eta);
        end
        fprintf('Done.\n');
        
        % 正式分步精密计时 (Timed Benchmark)
        fprintf('   -> Running timed benchmark (%d iterations)...\n', num_measure);
        t_stiff_list   = zeros(num_measure, 1);
        t_factor_list  = zeros(num_measure, 1);
        t_backsub_list = zeros(num_measure, 1);
        t_eig_list     = zeros(num_measure, 1);
        t_sens_list    = zeros(num_measure, 1);
        t_filter_list  = zeros(num_measure, 1);
        t_mma_list     = zeros(num_measure, 1);
        t_step_list    = zeros(num_measure, 1);
        
        mma_state = struct();
        
        for it = 1:num_measure
            t_step_start = tic;
            
            % 1. 过滤变量与单元刚度矩阵
            t0 = tic;
            [x_tilde, x_phys] = filter_variables(x_topo, H, Hs, beta, eta);
            [sK, ~, ~] = compute_element_stiffness(x_phys, x_rhoi, x_theta, D_candidates, D_void, penal, penal_rho, K_basis);
            K = sparse(Iar(:,1), Iar(:,2), sK, ndof, ndof); K = (K + K') / 2;
            K_free = K(freedofs, freedofs);
            t_stiff_list(it) = toc(t0);
            
            % 2. 稀疏矩阵分解 (Factorization)
            t0 = tic;
            dA = decomposition(K_free, 'chol');
            t_factor_list(it) = toc(t0);
            
            % 3. 多右端项回代 (Back-substitution for N_f bases)
            t0 = tic;
            U_free = dA \ F_basis(freedofs, :);
            U_basis = zeros(ndof, N_f);
            U_basis(freedofs, :) = U_free;
            C_basis = U_basis' * F_basis;
            t_backsub_list(it) = toc(t0);
            
            % 4. 稳健权重与特征值分解
            t0 = tic;
            [mean_C, std_C, W_mat] = compute_robust_weights_moments_local(ximat, ximat4, C_basis, alpha);
            [Q_mat, D_mat] = eig(W_mat);
            lambda = diag(D_mat);
            U_eq = U_basis * Q_mat;
            t_eig_list(it) = toc(t0);
            
            % 5. 灵敏度计算 (N_f 个等效载荷)
            t0 = tic;
            dc_drho0_phys = zeros(nely, nelx);
            dc_drhoi = zeros(nely, nelx, m);
            dc_dtheta = zeros(nely, nelx);
            for i = 1:N_f
                if abs(lambda(i)) > 1e-6
                    [dc_rho, dc_ri, dc_th] = compute_sensitivities(x_phys, x_rhoi, x_theta, U_eq(:,i), edofMat, D_candidates, D_void, penal, penal_rho, K_basis);
                    dc_drho0_phys = dc_drho0_phys + lambda(i) * dc_rho;
                    dc_drhoi = dc_drhoi + lambda(i) * dc_ri;
                    dc_dtheta = dc_dtheta + lambda(i) * dc_th;
                end
            end
            t_sens_list(it) = toc(t0);
            
            % 6. 灵敏度过滤与体积约束
            t0 = tic;
            dc_dtopo = filter_sensitivities(dc_drho0_phys, x_tilde, H, Hs, beta, eta);
            [v, dv_dtopo, dv_drhoi, dv_dtheta] = compute_volume_constraints(x_phys, x_tilde, H, Hs, beta, eta, m);
            t_filter_list(it) = toc(t0);
            
            % 7. MMA 更新
            t0 = tic;
            [x_topo, x_rhoi, x_theta, mma_state] = update_variables_mma(...
                x_topo, x_rhoi, x_theta, dc_dtopo, dc_drhoi, dc_dtheta, ...
                v, dv_dtopo, dv_drhoi, dv_dtheta, volfrac, n_sub, it, mma_state, mean_C + alpha*std_C);
            t_mma_list(it) = toc(t0);
            
            t_step_list(it) = toc(t_step_start);
        end
        
        % 平均值汇总 (单位: 毫秒 ms)
        r_entry.name         = c.name;
        r_entry.grid_str     = sprintf('%dx%d', nelx, nely);
        r_entry.num_elem     = num_elem;
        r_entry.ndof         = ndof;
        r_entry.num_vars     = num_vars;
        r_entry.N_f          = N_f;
        r_entry.typical_iters = c.typical_iters;
        r_entry.t_offline    = t_offline;
        
        r_entry.t_stiff_ms   = mean(t_stiff_list) * 1000;
        r_entry.t_factor_ms  = mean(t_factor_list) * 1000;
        r_entry.t_backsub_ms = mean(t_backsub_list) * 1000;
        r_entry.t_fea_total_ms = (mean(t_factor_list) + mean(t_backsub_list)) * 1000;
        r_entry.t_eig_ms     = mean(t_eig_list) * 1000;
        r_entry.t_sens_ms    = (mean(t_sens_list) + mean(t_filter_list)) * 1000;
        r_entry.t_mma_ms     = mean(t_mma_list) * 1000;
        r_entry.t_step_ms    = mean(t_step_list) * 1000;
        
        % 预估总耗时 (s)
        r_entry.t_total_opt_s = (mean(t_step_list) * c.typical_iters) + t_offline;
        
        % 与在线直接 Monte Carlo 对比 (假设 N_mc = 1000)
        t_single_fea_ms = r_entry.t_factor_ms + (r_entry.t_backsub_ms / N_f);
        r_entry.t_online_mc_step_s = (1000 * t_single_fea_ms / 1000) + (r_entry.t_sens_ms / 1000);
        r_entry.t_online_mc_total_s = r_entry.t_online_mc_step_s * c.typical_iters;
        r_entry.speedup = r_entry.t_online_mc_total_s / r_entry.t_total_opt_s;
        
        results{c_idx} = r_entry;
        
        fprintf('   [Results for %s]:\n', c.name);
        fprintf('     - Offline Sampling (10^7) : %6.3f s\n', r_entry.t_offline);
        fprintf('     - K Assembly               : %6.2f ms\n', r_entry.t_stiff_ms);
        fprintf('     - K Factorization (1 time) : %6.2f ms\n', r_entry.t_factor_ms);
        fprintf('     - Back-substitution (%d RHS): %6.2f ms\n', N_f, r_entry.t_backsub_ms);
        fprintf('     - Eigendecomposition (W)   : %6.2f ms\n', r_entry.t_eig_ms);
        fprintf('     - Sensitivity & Filter     : %6.2f ms\n', r_entry.t_sens_ms);
        fprintf('     - MMA Update               : %6.2f ms\n', r_entry.t_mma_ms);
        fprintf('     - Total Per Iteration      : %6.2f ms (%.3f s)\n', r_entry.t_step_ms, r_entry.t_step_ms/1000);
        fprintf('     - Total Wall-clock (%d iters): %.1f s (%.2f min)\n', ...
            c.typical_iters, r_entry.t_total_opt_s, r_entry.t_total_opt_s / 60);
        fprintf('     - Online MC (N=1000) Est.  : %.1f s (%.2f hours)\n', ...
            r_entry.t_online_mc_total_s, r_entry.t_online_mc_total_s / 3600);
        fprintf('     - Speedup Ratio            : %.1fx FASTER!\n', r_entry.speedup);
    end
    
    % 4. 打印汇总表格
    print_summary(results);
end

% 局部辅助函数: 稳健权重计算
function [mean_C, std_C, W_mat] = compute_robust_weights_moments_local(ximat, ximat4, C_basis, alpha)
    mean_C = sum(sum(ximat .* C_basis));
    N_dim = size(C_basis, 1);
    var_C = 0.0;
    for i = 1:N_dim
        for j = 1:N_dim
            for k = 1:N_dim
                for l = 1:N_dim
                    var_C = var_C + (ximat4(i,j,k,l) - ximat(i,j)*ximat(k,l)) * C_basis(i,j) * C_basis(k,l);
                end
            end
        end
    end
    std_C = sqrt(max(var_C, 0.0));
    W_mat = zeros(N_dim, N_dim);
    if std_C > 1e-8
        for i = 1:N_dim
            for j = 1:N_dim
                W_term = 0.0;
                for k = 1:N_dim
                    for l = 1:N_dim
                        W_term = W_term + (ximat4(i,j,k,l) - ximat(i,j)*ximat(k,l)) * C_basis(k,l);
                    end
                end
                W_mat(i,j) = ximat(i,j) + (alpha / std_C) * W_term;
            end
        end
    else
        W_mat = ximat;
    end
end

% 打印汇总
function print_summary(res)
    fprintf('\n\n');
    fprintf('========================================================================================================\n');
    fprintf('                         QUANTITATIVE COMPUTATIONAL EFFICIENCY SUMMARY                                   \n');
    fprintf('========================================================================================================\n');
    fprintf('%-16s | %-9s | %-6s | %-6s | %-3s | %-7s | %-9s | %-9s | %-5s | %-10s\n', ...
        'Example', 'Mesh', 'DOFs', 'Vars', 'N_f', 't_off', 't_FEA/it', 't_sens/it', 'Iters', 'Total Time');
    fprintf('--------------------------------------------------------------------------------------------------------\n');
    for i = 1:length(res)
        r = res{i};
        fprintf('%-16s | %-9s | %-6d | %-6d | %-3d | %5.2f s | %6.1f ms | %6.1f ms | %-5d | %5.2f min\n', ...
            r.name, r.grid_str, r.ndof, r.num_vars, r.N_f, r.t_offline, r.t_fea_total_ms, r.t_sens_ms, r.typical_iters, r.t_total_opt_s/60);
    end
    fprintf('========================================================================================================\n');
end

% 边界辅助函数
function [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Robust_Cantilever(nelx, nely)
    ndof = 2 * (nelx + 1) * (nely + 1);
    fixednodes = 1:(nely+1);
    fixeddofs = [2*fixednodes-1, 2*fixednodes];
    freedofs = setdiff(1:ndof, fixeddofs);
    top_right_node = nelx*(nely+1) + 1;
    bottom_right_node = (nelx+1)*(nely+1);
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

function [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Column(nelx, nely)
    ndof = 2 * (nelx + 1) * (nely + 1);
    nodenrs = reshape(1:(1+nelx)*(1+nely), 1+nely, 1+nelx);
    fixednodes = nodenrs(nely+1, :); 
    fixeddofs = [2*fixednodes-1, 2*fixednodes];
    freedofs = setdiff(1:ndof, fixeddofs);
    top_center_node = nodenrs(1, round(nelx/2) + 1);
    F_basis = sparse(ndof, 2);
    F_basis(2*top_center_node - 1, 1) = 1.0;
    F_basis(2*top_center_node,     2) = 1.0;
    edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1, nelx*nely, 1);
    edofMat = repmat(edofVec, 1, 8) + repmat([0 1 2*nely+[2 3 0 1] -2 -1], nelx*nely, 1);
    iK = reshape(kron(edofMat,ones(8,1))', 64*nelx*nely, 1);
    jK = reshape(kron(edofMat,ones(1,8))', 64*nelx*nely, 1);
    Iar = [iK, jK];
end

function [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_LShape(nelx, nely)
    ndof = 2 * (nelx + 1) * (nely + 1);
    nodenrs = reshape(1:(1+nelx)*(1+nely), 1+nely, 1+nelx);
    fixednodes = nodenrs(1, 1:(nelx/2 + 1)); 
    fixeddofs = [2*fixednodes-1, 2*fixednodes];
    freedofs = setdiff(1:ndof, fixeddofs);
    load_node = nodenrs(round(nely * 0.75) + 1, nelx + 1);
    F_basis = sparse(ndof, 2);
    F_basis(2*load_node - 1, 1) = 1.0;
    F_basis(2*load_node,     2) = 1.0;
    edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1, nelx*nely, 1);
    edofMat = repmat(edofVec, 1, 8) + repmat([0 1 2*nely+[2 3 0 1] -2 -1], nelx*nely, 1);
    iK = reshape(kron(edofMat,ones(8,1))', 64*nelx*nely, 1);
    jK = reshape(kron(edofMat,ones(1,8))', 64*nelx*nely, 1);
    Iar = [iK, jK];
end
