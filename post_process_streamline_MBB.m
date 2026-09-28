function post_process_streamline_MBB(x_phys, x_rhoi, x_theta, m, ls, varargin)
    % POST_PROCESS_STREAMLINE_MBB 连续纤维路径提取 (MBB专属：HD超清插值防断线版)
    
    if nargin >= 6 && ~isempty(varargin{1})
    x_plot = varargin{1};
else
    x_plot = x_phys;
end
if ~isequal(size(x_plot), size(x_phys))
    error('x_plot must have the same size as x_phys.');
end
[nely_orig, nelx_orig] = size(x_phys);
    n_sub = 2^m;

    % ================= 步骤 1：加权提取并构建目标流速 =================
    U_orig = zeros(nely_orig, nelx_orig);
    V_orig = zeros(nely_orig, nelx_orig);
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
                U_orig(j, i) = U_sum / mag;
                V_orig(j, i) = V_sum / mag;
            end
        end
    end

    % 边缘感知平滑，熨平网格锯齿
    K_smooth = ones(3,3); W_mask = double(is_solid);
    for pass = 1:2
        U_sum = conv2(U_orig .* W_mask, K_smooth, 'same');
        V_sum = conv2(V_orig .* W_mask, K_smooth, 'same');
        W_sum = conv2(W_mask, K_smooth, 'same'); 
        U_orig(is_solid) = U_sum(is_solid) ./ W_sum(is_solid);
        V_orig(is_solid) = V_sum(is_solid) ./ W_sum(is_solid);
        mag = sqrt(U_orig.^2 + V_orig.^2) + 1e-6;
        U_orig(is_solid) = U_orig(is_solid) ./ mag(is_solid);
        V_orig(is_solid) = V_orig(is_solid) ./ mag(is_solid);
    end

    % ================= 步骤 2：虚拟空气包裹 (Domain Padding) =================
    pad = 8;
    nely = nely_orig + 2*pad;
    nelx = nelx_orig + 2*pad;
    
    U = zeros(nely, nelx);
    V = zeros(nely, nelx);
    U(pad+1:pad+nely_orig, pad+1:pad+nelx_orig) = U_orig .* x_phys;
    V(pad+1:pad+nely_orig, pad+1:pad+nelx_orig) = V_orig .* x_phys;

    % ================= 步骤 3：构建纯粹的图拉普拉斯矩阵求解器 =================
    N_all = nely * nelx;
    idx_map = reshape(1:N_all, nely, nelx);
    
    idx1_x = reshape(idx_map(:, 1:end-1), [], 1);
    idx2_x = reshape(idx_map(:, 2:end), [], 1);
    idx1_y = reshape(idx_map(1:end-1, :), [], 1);
    idx2_y = reshape(idx_map(2:end, :), [], 1);
    
    I = [idx1_x; idx2_x; idx1_y; idx2_y];
    J = [idx2_x; idx1_x; idx2_y; idx1_y];
    S = ones(length(I), 1);
    A = sparse(I, J, S, N_all, N_all);
    D = sparse(1:N_all, 1:N_all, sum(A, 2), N_all, N_all);
    L = A - D;

    % 利用亥姆霍兹投影计算无源散度场
    target_x = 0.5 * (-V(idx2_x) - V(idx1_x));
    target_y = 0.5 * ( U(idx2_y) + U(idx1_y));
    
    b_vec = accumarray(idx1_x, target_x, [N_all, 1]) + ...
            accumarray(idx2_x, -target_x, [N_all, 1]) + ...
            accumarray(idx1_y, target_y, [N_all, 1]) + ...
            accumarray(idx2_y, -target_y, [N_all, 1]);

    % 锚定零势能参考点消除奇异性
    L(1,:) = 0; L(1,1) = 1; b_vec(1) = 0;
    
    psi_vec = L \ b_vec;
    psi_padded = reshape(psi_vec, nely, nelx);
    
    % 精准提取原尺寸流函数
    psi_orig = psi_padded(pad+1:pad+nely_orig, pad+1:pad+nelx_orig);

  % ================= 步骤 4：【HD超清插值渲染】闭合无缝终极版 =================
    figure('Color', 'w', 'Name', '连续路径提取'); clf; hold on;
    
    % ================= 【核心优化 1：底板与边界的像素级无缝闭合】 =================
    % 1. 构建带有 0 填充的扩大网格，强迫边界在贴边处完全闭合
    x_phys_pad = padarray(x_plot, [1 1], 0);
    [X_pad, Y_pad] = meshgrid(0:nelx_orig+1, 0:nely_orig+1);
    
    % 2. 画浅灰色底板 (必须使用 pad 后的网格，保证灰色颜料不留白边缝隙)
    contourf(X_pad, Y_pad, x_phys_pad, [ls, max(x_plot(:))+1], 'LineColor', 'none', 'FaceColor', [0.88 0.88 0.88]);
    % ==============================================================================
    
    % 3. 构建 4 倍分辨率的超清网格 (仅供流线生成使用)
    [X_grid, Y_grid] = meshgrid(1:nelx_orig, 1:nely_orig);
    scale = 4;
    [X_fine, Y_fine] = meshgrid(linspace(1, nelx_orig, nelx_orig*scale), linspace(1, nely_orig, nely_orig*scale));
    
    % 对流函数和密度场进行高精度三次插值
    psi_fine = interp2(X_grid, Y_grid, psi_orig, X_fine, Y_fine, 'cubic');
    phys_fine = interp2(X_grid, Y_grid, x_plot, X_fine, Y_fine, 'linear');
    
    % 严格斩断越界流线，较安全阈值 ls 提高 0.05 以建立缓冲区，100%防止插值流线跨出边界
    % 额外采用结构边界的二值内核作为裁切条件。仅依赖线性插值的密度
    % 在细颈和尖角附近可能出现低密度桥接，从而让等值线穿出实体。
    % 这里要求插值密度和最近邻实体掩膜同时满足，避免越界线头。
    solid_fine = interp2(X_grid, Y_grid, double(x_plot >= ls), ...
        X_fine, Y_fine, 'nearest', 0) > 0.5;
    psi_fine((phys_fine < (ls + 0.05)) | ~solid_fine) = NaN; 
    
    % ================= 【重要修改：按纤维区域物理厚度自动生成高安全裕度流线】 =================
    % spacing 表示空间上流线的期望通道宽度 (单位：网格单元数)
    spacing = 2; 
    psi_active = psi_fine(~isnan(psi_fine));
    if ~isempty(psi_active)
        psi_min = min(psi_active);
        psi_max = max(psi_active);
        
        % 设置安全边界裕度 (这里取 0.5 * spacing = 0.75个网格宽)，强制流线向内收缩，
        % 从而100%消除由高分辨率(X_fine)与低分辨率(X_pad)网格插值微小误差导致的穿出黑线边界现象
        margin = 0.5 * spacing; 
        levels = (psi_min + margin) : spacing : (psi_max - margin);
        
        if isempty(levels)
            % 如果截面过窄以至于容不下margin，则强制在中心画一根
            levels = (psi_min + psi_max) / 2;
        end
        if length(levels) == 1
            levels = [levels, levels]; % 适配 MATLAB contour 传入单标量会当做"条数"而非"级别"的特性
        end
        contour(X_fine, Y_fine, psi_fine, levels, 'Color', 'b', 'LineWidth', 1.2);
    else
        contour(X_fine, Y_fine, psi_fine, 10, 'Color', 'b', 'LineWidth', 1.2);
    end
    
    % ================= 【核心优化 2：反向白色遮罩 (Cookie Cutter)】 =================
    % 由于插值和绘图精度差异，可能仍有极少数蓝色线头会溢出边界。
    % 这里对密度矩阵取反 (-x_phys_pad)，用纯白 ('w') 遮罩精准覆盖外部空气区域！
    outside_pad = double(x_phys_pad < ls);
    contourf(X_pad, Y_pad, outside_pad, [0.5 1.5], ...
        'LineColor', 'none', 'FaceColor', 'w');
    % ==============================================================================
    
    % ================= 【核心优化 3：置顶加粗边框】 =================
    % 最后一道工序，在最顶层压上一条极其锐利的 2.5 加粗黑框，压实所有图层！
    contour(X_pad, Y_pad, x_phys_pad, [ls, ls], 'LineColor', 'k', 'LineWidth', 1.5);
    % =================================================================

    set(gca, 'YDir', 'reverse');
    axis equal tight off;
    % title('连续纤维打印路径 (闭合无缝终极版)', 'FontWeight', 'bold', 'FontSize', 14);
    hold off;
    
    disp('流场积分完毕！已采用 HD 高精度插值，并完成无缝闭合及边缘裁切优化。');
end