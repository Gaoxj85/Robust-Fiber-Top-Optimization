function [U, K] = solve_fea(sK,freedofs, F, Iar,ndof)
    % SOLVE_FEA 组装全局刚度矩阵并求解平衡方程 KU = F
    

    % 2. 组装全局刚度矩阵
    K = sparse(Iar(:,1), Iar(:,2), sK, ndof, ndof);
    
    % 专家级防坑：强制矩阵对称，消除浮点数舍入误差，确保求解器调用高效的Cholesky分解
    K = (K + K') / 2; 
    
    % 3. 求解线性方程组
    U = zeros(ndof, 1);
    % 利用 MATLAB 自带的高效直接求解器计算自由度位移
    U(freedofs) = K(freedofs, freedofs) \ F(freedofs);
end