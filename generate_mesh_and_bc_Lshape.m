function [F, freedofs, edofMat, Iar, ndof, passive] = generate_mesh_and_bc_Lshape(nelx, nely)
    % GENERATE_MESH_AND_BC_LSHAPE 生成 L 型梁的网格、载荷与边界条件
    % 默认尺寸为 80x80，右上角 40x40 被切除
    
    nnodes = (nelx+1)*(nely+1);
    ndof = 2*nnodes;

    % 1. 构造单元的自由度映射矩阵 (标准4节点四边形单元)
    nodenrs = reshape(1:(1+nelx)*(1+nely), 1+nely, 1+nelx);
    edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1, nelx*nely, 1);
    edofMat = repmat(edofVec, 1, 8) + repmat([0 1 2*nely+[2 3 0 1] -2 -1], nelx*nely, 1);
    
    iK = reshape(kron(edofMat, ones(8,1))', [], 1);
    jK = reshape(kron(edofMat, ones(1,8))', [], 1);
    Iar = [iK jK];

    % 2. 定义被动单元区域 (右上角 40x40)
    passive = false(nely, nelx);
    cut_x = (nelx/2 + 1) : nelx; % x方向 41:80
    cut_y = 1 : (nely/2);        % y方向 1:40
    passive(cut_y, cut_x) = true;

    % 3. 施加载荷 F (根据文献 Fig 2(b)，载荷在右端下半部的中点，方向向下)
    F = sparse(ndof, 1);
    % 下半部 y 范围是 40 到 80，其中点为 y = 60
    load_y = nely/2 + nely/4; 
    load_node = nodenrs(load_y+1, nelx+1); % 坐标 (x=80, y=60) 处的节点
    F(2*load_node, 1) = -1;

    % 4. 定义位移边界条件 (根据文献 Fig 2(b)，左侧顶部边缘固定)
    % 顶部 y = 0，x 从 0 到 40
    fixed_nodes = nodenrs(1, 1:(nelx/2+1));
    fixeddofs = [2*fixed_nodes-1, 2*fixed_nodes];
    
    alldofs = 1:ndof;
    freedofs = setdiff(alldofs, fixeddofs);
end