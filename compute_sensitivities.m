function [dc_drho0_phys, dc_drhoi, dc_dtheta] = compute_sensitivities(x_phys, x_rhoi, x_theta, U, edofMat, D_candidates, D_void, penal_topo, penal_rho, K_basis)
    % COMPUTE_SENSITIVITIES 计算柔度关于物理密度、子区间变量和局部角度的灵敏度
    
    [nely, nelx, m] = size(x_rhoi);
    n_sub = length(D_candidates);
    
    % 利用高级索引，一次性提取所有单元的位移向量 (与前面 compute_compliance 逻辑一致)
    U_e_all = U(edofMat); 
    
    % 预分配敏度矩阵
    dc_drho0_phys = zeros(nely, nelx);
    dc_dtheta = zeros(nely, nelx);
    dc_drhoi = zeros(nely, nelx, m);
    
    % 辅助闭包函数：利用基底矩阵快速组装 K 矩阵
    assemble_K = @(D) D(1,1)*K_basis(:,:,1) + D(2,2)*K_basis(:,:,2) + D(3,3)*K_basis(:,:,3) + ...
                      D(1,2)*K_basis(:,:,4) + D(1,3)*K_basis(:,:,5) + D(2,3)*K_basis(:,:,6);
                  
    K_void = assemble_K(D_void);

    % 单元循环计算敏度
    idx = 0;
    for i = 1:nelx
        for j = 1:nely
            idx = idx + 1;
            Ue = U_e_all(idx, :)'; % 当前单元的位移向量 (8x1)
            
            % 1. 扩展插值权重及其关于 rho_i 的偏导数
            Dn = zeros(3, 3);
            dDn_drhoi = zeros(3, 3, m);
            
            for k = 1:n_sub
                bin_path = dec2bin(k-1, m); 
                f_vals = zeros(m, 1);
                df_vals = zeros(m, 1);
                
                % 计算每个变量分支的值及其导数
                for v = 1:m
                    rho_v = x_rhoi(j, i, v);
                    rp = rho_v^penal_rho;
                    drp = penal_rho * rho_v^(max(penal_rho-1, 0));
                    if bin_path(v) == '0'
                        f_vals(v) = 1 - rp;
                        df_vals(v) = -drp;
                    else
                        f_vals(v) = rp;
                        df_vals(v) = drp;
                    end
                end
                
                W_k = prod(f_vals);
                Dn = Dn + W_k * D_candidates{k};
                
                % 计算权重关于每个 rho_i 的导数
                for v = 1:m
                    dW_drho_v = df_vals(v);
                    for w = 1:m
                        if w ~= v
                            dW_drho_v = dW_drho_v * f_vals(w);
                        end
                    end
                    dDn_drhoi(:,:,v) = dDn_drhoi(:,:,v) + dW_drho_v * D_candidates{k};
                end
            end
            
            % 2. 连续角度映射及偏导数 (严格遵照原论文Eq.2和Eq.28)
            th = x_theta(j, i);
            
            % 论文中应变形式的转换张量 T
            T_th = [cos(th)^2,     sin(th)^2,     0.5*sin(2*th);
                    sin(th)^2,     cos(th)^2,    -0.5*sin(2*th);
                   -sin(2*th),     sin(2*th),     cos(2*th)];
               
            % 论文 Eq.(28) 对应的精确导数
            dT_dth = [-sin(2*th),   sin(2*th),    cos(2*th);
                       sin(2*th),  -sin(2*th),   -cos(2*th);
                      -2*cos(2*th), 2*cos(2*th), -2*sin(2*th)];
                  
            D_DCP = T_th' * Dn * T_th;
            dD_dtheta = dT_dth' * Dn * T_th + T_th' * Dn * dT_dth;
            
            % 3. 敏度链式法则聚合
            rho0 = x_phys(j, i);
            rho_p = rho0^penal_topo;
            drho_p = penal_topo * rho0^(max(penal_topo-1, 0));
            
            % (A) 物理密度拓扑敏度
            K_DCP = assemble_K(D_DCP);
            dc_drho0_phys(j, i) = -drho_p * Ue' * (K_DCP - K_void) * Ue;
            
            % (B) 角度敏度
            K_dtheta = assemble_K(dD_dtheta);
            dc_dtheta(j, i) = -rho_p * Ue' * K_dtheta * Ue;
            
            % (C) 子区间敏度
            for v = 1:m
                dD_drhoi_mapped = T_th' * dDn_drhoi(:,:,v) * T_th;
                K_drhoi = assemble_K(dD_drhoi_mapped);
                dc_drhoi(j, i, v) = -rho_p * Ue' * K_drhoi * Ue;
            end
        end
    end
end