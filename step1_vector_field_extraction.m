function [U, V, is_solid] = step1_vector_field_extraction(x_phys, x_rhoi, x_theta, m, ls)
    % 第一步：获取并修正初始离散纤维方向场 (边界切线循环驱动版)
    
    [nely, nelx] = size(x_phys);
    n_sub = 2^m;
    
    % ================= 1. 提取原始无向角度并转化为初始向量 =================
    U_raw = zeros(nely, nelx);
    V_raw = zeros(nely, nelx);
    is_solid = x_phys > ls * 0.5; 
    
    for i = 1:nelx
        for j = 1:nely
            if is_solid(j, i)
                U_sum = 0; V_sum = 0;
                for k = 1:n_sub
                    bin_path = dec2bin(k-1, m);
                    W_k = 1.0;
                    for v = 1:m
                        rho_v = x_rhoi(j, i, v);
                        if bin_path(v) == '0'; W_k = W_k * (1 - rho_v);
                        else; W_k = W_k * rho_v; end
                    end
                    theta_mid = (2*k - 1 - n_sub) / (2 * n_sub) * pi;
                    theta_total = theta_mid + x_theta(j, i);
                    
                    U_sum = U_sum + W_k * cos(theta_total);
                    V_sum = V_sum + W_k * (-sin(theta_total)); 
                end
                mag = sqrt(U_sum^2 + V_sum^2) + 1e-6;
                U_raw(j, i) = U_sum / mag;
                V_raw(j, i) = V_sum / mag;
            end
        end
    end
    
    % ================= 2. 计算边界切线，建立宏观物理循环 =================
    % 计算密度的梯度场
    [dRho_dx, dRho_dy] = gradient(double(x_phys));
    
    % 构造顺时针(CW)边界切线场：Tx = dRho_dy, Ty = -dRho_dx
    % (顶部边界梯度向下，切线向右；底部边界梯度向上，切线向左)
    Tx = dRho_dy; 
    Ty = -dRho_dx;
    
    % 提取边界像素
    grad_mag = sqrt(Tx.^2 + Ty.^2);
    is_boundary = (grad_mag > 0.05) & is_solid;
    
    % 赋予原始向量绝对正确的极性
    U = U_raw; V = V_raw;
    dot_val = U_raw .* Tx + V_raw .* Ty;
    S = ones(nely, nelx);
    S(is_boundary & (dot_val < 0)) = -1; % 若与宏观切线背离，则强制翻转180度
    
    U = U .* S;
    V = V .* S;
    
    % ================= 3. 从边界向内部合围蔓延 (多源 BFS) =================
    % 让内部的向量继承边界的正确极性，向实体中轴线靠拢
    visited = false(nely, nelx);
    visited(is_boundary) = true;
    [ry, rx] = find(is_boundary);
    q = [ry, rx];
    
    head = 1;
    while head <= size(q, 1)
        cy = q(head, 1); cx = q(head, 2);
        head = head + 1;
        
        nbs = [cy-1, cx; cy+1, cx; cy, cx-1; cy, cx+1];
        for k = 1:4
            ny = nbs(k,1); nx = nbs(k,2);
            if ny>=1 && ny<=nely && nx>=1 && nx<=nelx
                if is_solid(ny,nx) && ~visited(ny,nx)
                    % 继承邻居的极性
                    if U(cy,cx)*U(ny,nx) + V(cy,cx)*V(ny,nx) < 0
                        U(ny,nx) = -U(ny,nx);
                        V(ny,nx) = -V(ny,nx);
                    end
                    visited(ny,nx) = true;
                    q(end+1, :) = [ny, nx];
                end
            end
        end
    end
    
    % ================= 4. 局部 Ising 微调，熨平内部合围死结 =================
    for iter = 1:10
        flipped = 0;
        for i = 1:nelx
            for j = 1:nely
                if is_solid(j,i) && ~is_boundary(j,i) % 边界是神圣不可侵犯的
                    sum_dot = 0;
                    if j>1 && is_solid(j-1,i), sum_dot = sum_dot + (U(j,i)*U(j-1,i) + V(j,i)*V(j-1,i)); end
                    if j<nely && is_solid(j+1,i), sum_dot = sum_dot + (U(j,i)*U(j+1,i) + V(j,i)*V(j+1,i)); end
                    if i>1 && is_solid(j,i-1), sum_dot = sum_dot + (U(j,i)*U(j,i-1) + V(j,i)*V(j,i-1)); end
                    if i<nelx && is_solid(j,i+1), sum_dot = sum_dot + (U(j,i)*U(j,i+1) + V(j,i)*V(j,i+1)); end
                    
                    if sum_dot < -1e-3
                        U(j,i) = -U(j,i); 
                        V(j,i) = -V(j,i);
                        flipped = flipped + 1;
                    end
                end
            end
        end
        if flipped == 0, break; end
    end
    
    % ================= 5. 可视化诊断出图 =================
    step = 2; 
    [X_grid, Y_grid] = meshgrid(1:step:nelx, 1:step:nely);
    U_plot = U(1:step:end, 1:step:end);
    V_plot = V(1:step:end, 1:step:end);
    solid_plot = is_solid(1:step:end, 1:step:end);
    
    U_plot(~solid_plot) = NaN; V_plot(~solid_plot) = NaN;
    
    figure('Name', '初始方向场梳理结果', 'Color', 'w', 'Position', [100, 100, 800, 400]);
    clf; hold on;
    contourf(1:nelx, 1:nely, x_phys, [ls, max(x_phys(:))+1], 'LineColor', 'none', 'FaceColor', [0.9 0.9 0.9]);
    quiver(X_grid, Y_grid, U_plot, V_plot, 0.6, 'b', 'LineWidth', 1.0, 'MaxHeadSize', 0.5);
    set(gca, 'YDir', 'reverse'); axis equal tight off;
    title('第一步：绝对物理闭环向量场 (边界驱动)', 'FontWeight', 'bold', 'FontSize', 14);
    hold off;
    
    disp('第一步完成！宏观循环流场已建立。');
end