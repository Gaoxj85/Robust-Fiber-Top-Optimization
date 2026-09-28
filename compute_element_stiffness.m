function [sK, KE_all, D_e_all] = compute_element_stiffness(x_phys, x_rhoi, x_theta, D_candidates, D_void, penal_topo, penal_rho,K_basis)
    % COMPUTE_ELEMENT_STIFFNESS 执行扩展多材料插值、连续旋转映射与单元刚度矩阵计算
    [nely, nelx, m] = size(x_rhoi);
    n_sub = length(D_candidates);
       
    % --- 开始主循环计算每个单元 ---
    sK = zeros(64*nelx*nely, 1);
    KE_all = zeros(8, 8, nely, nelx); % 存储单元刚度，为第四阶段求导做准备
    D_e_all = zeros(3, 3, nely, nelx); 
    
    idx = 0;
    for i = 1:nelx
        for j = 1:nely
            % 1. 扩展插值权重计算 (二叉树逻辑实现 Eq.11)
            Dn = zeros(3, 3);
            for k = 1:n_sub
                bin_path = dec2bin(k-1, m); % 转化为二进制路径，例如 '01'
                W_k = 1.0;
                for var_idx = 1:m
                    rho_val = x_rhoi(j, i, var_idx)^penal_rho;
                    if bin_path(var_idx) == '0'
                        W_k = W_k * (1 - rho_val);
                    else
                        W_k = W_k * rho_val;
                    end
                end
                Dn = Dn + W_k * D_candidates{k};
            end
            
            % 2. 连续变量角度旋转 T(theta)^T * D^n * T(theta)
            theta_e = x_theta(j, i);
            T_th = [cos(theta_e)^2,     sin(theta_e)^2,     0.5*sin(2*theta_e);
                    sin(theta_e)^2,     cos(theta_e)^2,    -0.5*sin(2*theta_e);
                   -sin(2*theta_e),     sin(2*theta_e),     cos(2*theta_e)];
            D_DCP = T_th' * Dn * T_th;
            
            % 3. SIMP密度惩罚 (Eq 14)
            rho_p = x_phys(j, i)^penal_topo;
            D_e = D_void + rho_p * (D_DCP - D_void);
            D_e_all(:,:,j,i) = D_e;
            
            % 4. 高效重构单元刚度矩阵
            KE = D_e(1,1)*K_basis(:,:,1) + D_e(2,2)*K_basis(:,:,2) + D_e(3,3)*K_basis(:,:,3) + ...
                 D_e(1,2)*K_basis(:,:,4) + D_e(1,3)*K_basis(:,:,5) + D_e(2,3)*K_basis(:,:,6);
             
            KE_all(:,:,j,i) = KE;
            sK(idx*64+1 : (idx+1)*64) = KE(:);
            idx = idx + 1;
        end
    end
end