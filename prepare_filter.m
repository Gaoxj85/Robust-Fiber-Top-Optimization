function [H, Hs] = prepare_filter(nelx, nely, rmin)
    % PREPARE_FILTER 预计算拓扑优化的密度过滤权重矩阵
    iH = ones(nelx*nely*(ceil(rmin)-1)^2, 1);
    jH = ones(size(iH));
    sH = zeros(size(iH));
    k = 0;
    for i1 = 1:nelx
        for j1 = 1:nely
            e1 = (i1-1)*nely+j1;
            for i2 = max(i1-(ceil(rmin)-1),1):min(i1+(ceil(rmin)-1),nelx)
                for j2 = max(j1-(ceil(rmin)-1),1):min(j1+(ceil(rmin)-1),nely)
                    e2 = (i2-1)*nely+j2;
                    k = k+1;
                    iH(k) = e1;
                    jH(k) = e2;
                    sH(k) = max(0, rmin-sqrt((i1-i2)^2+(j1-j2)^2));
                end
            end
        end
    end
    H = sparse(iH(1:k), jH(1:k), sH(1:k));
    Hs = sum(H, 2);
end