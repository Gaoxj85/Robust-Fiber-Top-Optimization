function [F_basis, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_Robust(nelx, nely)
    % 生成稳健拓扑优化的网格与双基准载荷矩阵
    ndof = 2 * (nelx + 1) * (nely + 1);
    
    % 边界条件：底部两侧区段完全固定
    fix_len = max(1, round(nelx * 0.15)); % 两侧各 15% 长度固定
    left_nodes = (nely+1)*(0:fix_len) + (nely+1); 
    right_nodes = (nely+1)*(nelx-fix_len:nelx) + (nely+1);
    
    fixeddofs = unique([2*left_nodes-1, 2*left_nodes, 2*right_nodes-1, 2*right_nodes]);
    freedofs = setdiff(1:ndof, fixeddofs);
    
    % 载荷：跨中顶部受力点
    mid_node = round(nelx/2) * (nely+1) + 1;
    
    % 【关键改动】：构建 [Fx, Fy] 的 2 列基载荷矩阵
    F_basis = sparse([2*mid_node-1, 2*mid_node], [1, 2], [1, 1], ndof, 2);
    
    % --- 以下为标准的 edofMat 和 Iar 生成逻辑 ---
    nodenrs = reshape(1:(1+nelx)*(1+nely), 1+nely, 1+nelx);
    edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1, nelx*nely, 1);
    edofMat = repmat(edofVec, 1, 8) + repmat([0 1 2*nely+[2 3 0 1] -2 -1], nelx*nely, 1);
    iK = reshape(kron(edofMat,ones(8,1))', 64*nelx*nely, 1);
    jK = reshape(kron(edofMat,ones(1,8))', 64*nelx*nely, 1);
    Iar = [iK, jK];
end