function [c, ce] = compute_compliance(U, edofMat, KE_all)
    % COMPUTE_COMPLIANCE 计算结构的全局柔度与单元柔度场
    
    [~, ~, nely, nelx] = size(KE_all);
    ce = zeros(nely, nelx);
    
    % 按照与 edofMat 严格对应的列主序 (column-major) 遍历单元
    idx = 0;
    for i = 1:nelx
        for j = 1:nely
            idx = idx + 1;
            
            % 提取当前单元的 8 个局部自由度位移
            Ue = U(edofMat(idx, :));
            
            % 提取当前单元的具体刚度矩阵
            KE = KE_all(:, :, j, i);
            
            % 计算单元柔度 ce = Ue^T * Ke * Ue
            ce(j, i) = Ue' * KE * Ue;
        end
    end
    
    % 计算全局目标函数 (总柔度)
    c = sum(ce(:));
end