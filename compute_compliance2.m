function [c, ce] = compute_compliance2(U, edofMat, KE_all,nelx,nely,num_elements)
    % COMPUTE_COMPLIANCE 计算结构的全局柔度与单元柔度场 (极致向量化版)
       
    % 将 KE_all 从 [8, 8, nely, nelx] 重塑为 [8, 8, num_elements]
    % 注意：MATLAB 是按列优先排列矩阵的。之前的组装顺序与 edofMat 
    % 的生成顺序完全一致，因此可以直接 reshape 而不打乱物理对应关系。
    KE_reshaped = reshape(KE_all, 8, 8, num_elements);
    
    % 一次性提取所有单元的位移，利用 MATLAB 高级索引生成 [num_elements, 8] 的矩阵
    U_e = U(edofMat); 
    
    % 预分配单元柔度列向量
    ce_vec = zeros(num_elements, 1);
    
    % 将原本漫长的单元循环，展开为针对 8x8 局部刚度矩阵的 64 次固定向量迭代
    for i = 1:8
        for j = 1:8
            % U_e(:, i): 所有单元的第 i 个自由度位移向量
            % U_e(:, j): 所有单元的第 j 个自由度位移向量
            % squeeze(KE_reshaped(i, j, :)): 所有单元刚度矩阵的第 (i,j) 个元素构成的向量
            ce_vec = ce_vec + U_e(:, i) .* squeeze(KE_reshaped(i, j, :)) .* U_e(:, j);
        end
    end
    
    % 还原为二维的单元柔度场 [nely, nelx]，方便后续敏度过滤和更新
    ce = reshape(ce_vec, nely, nelx);
    
    % 计算全局目标函数 (总柔度)
    c = sum(ce_vec);
end