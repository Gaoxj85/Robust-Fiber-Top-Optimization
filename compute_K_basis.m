function K_basis = compute_K_basis()
    % COMPUTE_K_BASIS 预计算 1x1 单元的 6 个基底刚度矩阵 (常矩阵，仅需计算一次)
    
    K_basis = zeros(8, 8, 6);
    gauss_pts = [-1/sqrt(3), 1/sqrt(3)];
    
    for xi = gauss_pts
        for eta = gauss_pts
            % 形状函数偏导数
            dN = 0.25 * [-(1-eta),  (1-eta), (1+eta), -(1+eta);
                         -(1-xi), -(1+xi), (1+xi),  (1-xi)];
            % 1x1单元的雅可比矩阵
            J = dN * [-0.5, 0.5, 0.5, -0.5; -0.5, -0.5, 0.5, 0.5]'; 
            
            B_mat = zeros(3, 8);
            dN_xy = J \ dN;
            B_mat(1, 1:2:8) = dN_xy(1, :);
            B_mat(2, 2:2:8) = dN_xy(2, :);
            B_mat(3, 1:2:8) = dN_xy(2, :);
            B_mat(3, 2:2:8) = dN_xy(1, :);
            
            % 将 D 矩阵的6个独立分量分别投影为基础刚度矩阵
            D_basis = {diag([1 0 0]), diag([0 1 0]), diag([0 0 1]), ...
                       [0 1 0; 1 0 0; 0 0 0], [0 0 1; 0 0 0; 1 0 0], [0 0 0; 0 0 1; 0 1 0]};
            for k = 1:6
                K_basis(:,:,k) = K_basis(:,:,k) + B_mat' * D_basis{k} * B_mat * det(J);
            end
        end
    end
end