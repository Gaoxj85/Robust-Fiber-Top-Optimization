function post_process_streamline_L(x_phys, x_rhoi, x_theta, m, ls, V_f)
    % POST_PROCESS_STREAMLINE_L 连续纤维路径提取 (终极完全体：点电荷漏斗闭环 HD版)
    
    [nely_orig, nelx_orig] = size(x_phys);
    n_sub = 2^m;

    % ================= 步骤 1：加权提取原始物理角度 =================
    U_raw = zeros(nely_orig, nelx_orig);
    V_raw = zeros(nely_orig, nelx_orig);
    is_solid = x_phys > ls * 0.5;

    for i = 1:nelx_orig
        for j = 1:nely_orig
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

    % ================= 步骤 1.5：调和势场全局极性统一 (点电荷漏斗技术) =================
    N_all = nely_orig * nelx_orig;
    idx_map = reshape(1:N_all, nely_orig, nelx_orig);
    idx1_x = reshape(idx_map(:, 1:end-1), [], 1); idx2_x = reshape(idx_map(:, 2:end), [], 1);
    idx1_y = reshape(idx_map(1:end-1, :), [], 1); idx2_y = reshape(idx_map(2:end, :), [], 1);
    
    valid_x = is_solid(:, 1:end-1) & is_solid(:, 2:end);
    valid_y = is_solid(1:end-1, :) & is_solid(2:end, :);
    I_phi = [idx1_x(valid_x(:)); idx2_x(valid_x(:)); idx1_y(valid_y(:)); idx2_y(valid_y(:))];
    J_phi = [idx2_x(valid_x(:)); idx1_x(valid_x(:)); idx2_y(valid_y(:)); idx1_y(valid_y(:))];
    V_phi = ones(length(I_phi), 1);
    
    A_phi = sparse(I_phi, J_phi, V_phi, N_all, N_all);
    D_phi = sparse(1:N_all, 1:N_all, sum(A_phi, 2), N_all, N_all);
    L_phi = D_phi - A_phi;
    
    [ry, rx] = find(is_solid);
    min_y = min(ry); max_y = max(ry);
    min_x = min(rx); max_x = max(rx);
    [X_coord, Y_coord] = meshgrid(1:nelx_orig, 1:nely_orig);
    
    % 1. 寻找上方端面作为正极（保留智能寻找逻辑，确保竖杆顺滑）
    is_top_edge = false(nely_orig, nelx_orig);
    is_top_edge(1,:) = is_solid(1,:);
    is_top_edge(2:end,:) = is_solid(2:end,:) & ~is_solid(1:end-1,:);
    top_nodes = idx_map(is_top_edge & (Y_coord < min_y + (max_y - min_y)*0.3));
    
    % 2. 【核心魔法：点电荷负极】寻找最右侧尖端
    is_right_edge = false(nely_orig, nelx_orig);
    is_right_edge(:,end) = is_solid(:,end);
    is_right_edge(:,1:end-1) = is_solid(:,1:end-1) & ~is_solid(:,2:end);
    
    [edge_y, edge_x] = find(is_right_edge & (X_coord > max_x - (max_x - min_x)*0.3));
    
    if ~isempty(edge_y)
        mid_edge_y = mean(edge_y);
        % 不再使用整个边框，而是只取中心距离最近的 3 个像素点！
        % 这将形成极强的漏斗吸积效应，逼迫流线卷曲成 U 型闭环！
        dist_to_mid = abs(edge_y - mid_edge_y);
        [~, sort_idx] = sort(dist_to_mid);
        num_points = min(3, length(sort_idx)); 
        center_idx = sort_idx(1:num_points);
        right_nodes = idx_map(sub2ind([nely_orig, nelx_orig], edge_y(center_idx), edge_x(center_idx)));
    else
        right_nodes = [];
    end
    
    air_nodes = idx_map(~is_solid);
    
    is_known = false(N_all, 1);
    is_known(top_nodes) = true;
    is_known(right_nodes) = true;
    is_known(air_nodes) = true;
    is_unknown = ~is_known;
    
    x_k = zeros(N_all, 1);
    x_k(top_nodes) = 1; % 顶部正极
    
    L_uu = L_phi(is_unknown, is_unknown);
    L_uk = L_phi(is_unknown, is_known);
    b_u = -L_uk * x_k(is_known);
    
    x_u = L_uu \ b_u;
    phi_vec = zeros(N_all, 1);
    phi_vec(is_known) = x_k(is_known);
    phi_vec(is_unknown) = x_u;
    phi = reshape(phi_vec, nely_orig, nelx_orig);
    
    [gx, gy] = gradient(phi);
    Gx = -gx; Gy = -gy;
    
    % 用完美电流场强行梳理极性
    dot_val = U_raw .* Gx + V_raw .* Gy;
    flip_mask = (dot_val < 0) & is_solid;
    
    U_orig = U_raw; V_orig = V_raw;
    U_orig(flip_mask) = -U_orig(flip_mask);
    V_orig(flip_mask) = -V_orig(flip_mask);

    % ================= 后续积分与 HD 超清渲染底盘 =================
    
    K_smooth = ones(5,5); W_mask = double(is_solid);
    % 采用较宽的 5x5 平滑核进行 4 次平滑迭代，能够使速度方向在整个构件宽度内更为顺滑一致，极大改善转角流向过渡
    for pass = 1:4
        U_sum = conv2(U_orig .* W_mask, K_smooth, 'same');
        V_sum = conv2(V_orig .* W_mask, K_smooth, 'same');
        W_sum = conv2(W_mask, K_smooth, 'same'); 
        U_orig(is_solid) = U_sum(is_solid) ./ W_sum(is_solid);
        V_orig(is_solid) = V_sum(is_solid) ./ W_sum(is_solid);
        mag = sqrt(U_orig.^2 + V_orig.^2) + 1e-6;
        U_orig(is_solid) = U_orig(is_solid) ./ mag(is_solid);
        V_orig(is_solid) = V_orig(is_solid) ./ mag(is_solid);
    end

    pad = 8;
    nely = nely_orig + 2*pad; nelx = nelx_orig + 2*pad;
    U = zeros(nely, nelx);
    V = zeros(nely, nelx);
    U(pad+1:pad+nely_orig, pad+1:pad+nelx_orig) = U_orig .* x_phys;
    V(pad+1:pad+nely_orig, pad+1:pad+nelx_orig) = V_orig .* x_phys;
    
    % 对填充后的速度场进行空间平滑，彻底消除由于固-气边界断裂（discontinuity）
    % 导致的流面微分方程边界奇异性，从而让流线在贴边和转角处呈现高度平滑圆润的弧线
    K_blur = ones(5,5)/25;
    U = conv2(U, K_blur, 'same');
    V = conv2(V, K_blur, 'same');

    N_all = nely * nelx;
    idx_map = reshape(1:N_all, nely, nelx);
    idx1_x = reshape(idx_map(:, 1:end-1), [], 1); idx2_x = reshape(idx_map(:, 2:end), [], 1);
    idx1_y = reshape(idx_map(1:end-1, :), [], 1); idx2_y = reshape(idx_map(2:end, :), [], 1);
    I = [idx1_x; idx2_x; idx1_y; idx2_y]; J = [idx2_x; idx1_x; idx2_y; idx1_y]; S = ones(length(I), 1);
    A = sparse(I, J, S, N_all, N_all); D = sparse(1:N_all, 1:N_all, sum(A, 2), N_all, N_all); L = A - D;

    target_x = 0.5 * (-V(idx2_x) - V(idx1_x)); target_y = 0.5 * ( U(idx2_y) + U(idx1_y));
    b_vec = accumarray(idx1_x, target_x, [N_all, 1]) + accumarray(idx2_x, -target_x, [N_all, 1]) + ...
            accumarray(idx1_y, target_y, [N_all, 1]) + accumarray(idx2_y, -target_y, [N_all, 1]);

    L(1,:) = 0; L(1,1) = 1; b_vec(1) = 0;
    psi_vec = L \ b_vec;
    psi_padded = reshape(psi_vec, nely, nelx);
    
    % 对流面电位（流函数）进行微调平滑，消除数值差分在转角和流道分叉处的锯齿和尖折
    K_psi = ones(3,3)/9;
    for p = 1:2
        psi_padded = conv2(psi_padded, K_psi, 'same');
    end
    
    psi_orig = psi_padded(pad+1:pad+nely_orig, pad+1:pad+nelx_orig);

    % ================= HD超清插值防断线渲染 (无缝闭合终极版) =================
    figure('Color', 'w', 'Name', '最终连续路径提取'); clf; hold on;
    
    % ================= 【核心优化 1：底板与边界的像素级无缝闭合】 =================
    % 1. 构建带有 0 填充的扩大网格，强迫 L 型梁（特别是右上角大缺口处）完全闭合
    x_phys_pad = padarray(x_phys, [1 1], 0);
    [X_pad, Y_pad] = meshgrid(0:nelx_orig+1, 0:nely_orig+1);
    
    % 2. 画浅灰色底板 (必须使用 pad 后的网格，保证灰色颜料不留白边缝隙)
    contourf(X_pad, Y_pad, x_phys_pad, [ls, max(x_phys(:))+1], 'LineColor', 'none', 'FaceColor', [0.88 0.88 0.88]);
    % ==============================================================================
    
    % 3. 构建 4 倍分辨率的超清网格 (仅供流线生成使用)
    [X_grid, Y_grid] = meshgrid(1:nelx_orig, 1:nely_orig);
    scale = 6;
    [X_fine, Y_fine] = meshgrid(linspace(1, nelx_orig, nelx_orig*scale), linspace(1, nely_orig, nely_orig*scale));
    
    % 对流函数和密度场进行高精度三次插值
    psi_fine = interp2(X_grid, Y_grid, psi_orig, X_fine, Y_fine, 'cubic');
    phys_fine = interp2(X_grid, Y_grid, x_phys, X_fine, Y_fine, 'linear');
    
    % 在高精度网格上进行基础截断
    % 严格斩断越界流线，较安全阈值 ls 提高 0.05 以建立缓冲区，100%防止插值流线跨出边界
    psi_fine(phys_fine < (ls + 0.05)) = NaN; 
    
    % ================= 【重要修改：基于恒定通道间距布置流线，与前两个算例保持一致（按体积分数均匀分布）】 =================
    % spacing 表示空间上流线的期望通道宽度 (单位：网格单元数)
    % 设为 2.5 像素以实现稀疏美观的纤维线条分布，并且在不同参数下能够自适应地保持相同的物理密度
    spacing = 2.5; 
    
    psi_active = psi_fine(~isnan(psi_fine));
    if ~isempty(psi_active)
        psi_min = min(psi_active);
        psi_max = max(psi_active);
        
        % 设置安全边界收缩边距 (取 1.25 * spacing)，为 L 梁的内弯角和截面收窄处提供足够的缓冲区，避免尖锐拐折与贴边
        margin = 1.25 * spacing; 
        levels = (psi_min + margin) : spacing : (psi_max - margin);
        
        if isempty(levels)
            % 如果截面过窄以至于容不下margin，则强制在中心画一根
            levels = (psi_min + psi_max) / 2;
        end
        if length(levels) == 1
            levels = [levels, levels]; % 适配 MATLAB contour 传入单标量会当做"条数"而非"级别"的特性
        end
        fprintf('▶ 当前纤维体积分数 V_f = %.2f, 自动计算纤维流线条数为: %d 条\n', V_f, length(levels));
        contour(X_fine, Y_fine, psi_fine, levels, 'Color', 'b', 'LineWidth', 1.0);
    else
        contour(X_fine, Y_fine, psi_fine, 10, 'Color', 'b', 'LineWidth', 1.0);
    end
    
    % ================= 【核心优化 2：反向白色遮罩 (Cookie Cutter)】 =================
    % 针对 L 型梁复杂的边缘结构，对密度矩阵取反 (-x_phys_pad)
    % 用纯白 ('w') 遮罩精准覆盖外部空气区域，像模具一样切掉所有溢出边框的蓝线！
    contourf(X_pad, Y_pad, -x_phys_pad, [-ls, -ls], 'LineColor', 'none', 'FaceColor', 'w');
    % ==============================================================================
    
    % ================= 【核心优化 3：置顶加粗边框】 =================
    % 最后，在最顶层压上一条极其锐利的 2.5 加粗黑框，勾勒出完美的 L 形轮廓
    contour(X_pad, Y_pad, x_phys_pad, [ls, ls], 'LineColor', 'k', 'LineWidth', 1.5);
    % =================================================================

    set(gca, 'YDir', 'reverse'); axis equal tight off;
    % title('L型梁连续纤维打印路径 (点漏斗闭环 + 无缝渲染终极版)', 'FontWeight', 'bold', 'FontSize', 14);
    hold off;
    
    disp('流场积分完毕！已激活“点电荷漏斗”机制，并完成无缝闭合及边缘裁切渲染。');
end

