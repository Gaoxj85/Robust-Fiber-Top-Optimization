function [F, freedofs, edofMat, Iar, ndof] = generate_mesh_and_bc_MBB(nelx, nely)
    % GENERATE_MESH_AND_BC_MBB 生成多载荷 MBB 梁的网格、载荷与边界条件
    
    nnodes = (nelx+1)*(nely+1);
    ndof = 2*nnodes;

    % 1. 构造单元的自由度映射矩阵 (标准4节点四边形单元)
    nodenrs = reshape(1:(1+nelx)*(1+nely), 1+nely, 1+nelx);
    edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1, nelx*nely, 1);
    edofMat = repmat(edofVec, 1, 8) + repmat([0 1 2*nely+[2 3 0 1] -2 -1], nelx*nely, 1);
    
    iK = reshape(kron(edofMat, ones(8,1))', [], 1);
    jK = reshape(kron(edofMat, ones(1,8))', [], 1);
    Iar = [iK jK];

    % 2. 施加载荷 F (三个独立的工况，分布在底部 1/4, 1/2, 3/4 处)
    % 注意：F 在这里是一个 ndof x 3 的矩阵，每一列代表一个独立的工况
    F = sparse(ndof, 3);
    load_x = round([nelx/4, nelx/2, 3*nelx/4]);
    
    for k = 1:3
        % y = nely 代表结构的底部边缘
        node_idx = nodenrs(nely+1, load_x(k)+1);
        F(2*node_idx, k) = -1; % Y 方向向下受力
    end

    % 3. 定义位移边界条件 (全结构模型)
    % 左下角固定 X 和 Y (铰接)
    node_LB = nodenrs(nely+1, 1);
    % 右下角仅固定 Y (滑动支座)
    node_RB = nodenrs(nely+1, nelx+1);
    
    fixeddofs = [2*node_LB-1, 2*node_LB, 2*node_RB];
    
    alldofs = 1:ndof;
    freedofs = setdiff(alldofs, fixeddofs);
end