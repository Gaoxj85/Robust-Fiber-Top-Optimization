function post_process_streamline_L_opt(varargin)
    % POST_PROCESS_STREAMLINE_L_OPT 优化版L梁连续纤维路径提取与可视化 (集成 J4 涡度最小化惩罚)
    % 
    % 使用方法:
    %   1) 传入数据直接运行:
    %      post_process_streamline_L_opt(x_phys, x_rhoi, x_theta, m, ls, V_f, gamma)
    %   2) 传入.mat文件路径运行:
    %      post_process_streamline_L_opt('path/to/results.mat')
    %   3) 传入.mat文件路径及指定V_f与gamma运行:
    %      post_process_streamline_L_opt('path/to/results.mat', V_f, gamma)
    %      或 post_process_streamline_L_opt('path/to/results.mat', gamma)  (当.mat已包含体积分数时)

    gamma = 0.2; % 默认涡度最小化惩罚项权重 (对应文献中的 J_4 正则化系数)

    if nargin == 0
        error('必须提供输入参数（可以为 .mat 文件路径或直接的计算数据变量）。');
    elseif nargin == 1 || (nargin >= 2 && ischar(varargin{1}))
        % 从 .mat 文件加载
        filepath = varargin{1};
        if ~exist(filepath, 'file')
            % 如果相对路径不存在，尝试在整个 workspace 中递归查找该文件名
            [~, name, ext] = fileparts(filepath);
            search_pattern = ['**/*', name, ext];
            w_dir = dir(search_pattern);
            if ~isempty(w_dir)
                filepath = fullfile(w_dir(1).folder, w_dir(1).name);
            else
                error('未找到指定的 .mat 结果文件: %s', varargin{1});
            end
        end
        fprintf('▶ 正在从文件加载计算结果: %s\n', filepath);
        data = load(filepath);
        
        x_phys = data.x_phys;
        x_rhoi = data.x_rhoi;
        x_theta = data.x_theta;
        m = data.m;
        
        if isfield(data, 'ls_threshold')
            ls = data.ls_threshold;
        else
            ls = 0.5;
        end
        
        % 解析 V_f 与 gamma
        if nargin == 2
            % 如果只有一个额外参数，检查文件是否已定义 V_f，决定该参数是 V_f 还是 gamma
            if isfield(data, 'V_f') || isfield(data, 'volfrac')
                gamma = varargin{2};
                if isfield(data, 'V_f'); V_f = data.V_f; else; V_f = data.volfrac; end
            else
                V_f = varargin{2};
            end
        elseif nargin == 3
            V_f = varargin{2};
            gamma = varargin{3};
        else
            if isfield(data, 'V_f')
                V_f = data.V_f;
            elseif isfield(data, 'volfrac')
                V_f = data.volfrac;
            else
                V_f = 0.1;
            end
        end
    else
        % 直接传入变量
        x_phys = varargin{1};
        x_rhoi = varargin{2};
        x_theta = varargin{3};
        m = varargin{4};
        ls = varargin{5};
        if nargin >= 6
            V_f = varargin{6};
        else
            V_f = 0.1;
        end
        if nargin >= 7
            gamma = varargin{7};
        end
    end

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

    % ================= 步骤 1.5：调和势场全局极性统一 (优化版：Neumann拉普拉斯 + bwdist外推) =================
    N_all = nely_orig * nelx_orig;
    idx_map = reshape(1:N_all, nely_orig, nelx_orig);
    [X_coord, Y_coord] = meshgrid(1:nelx_orig, 1:nely_orig);
    
    % 构建固体域内部节点的拉普拉斯图邻接关系 (防止空气节点污染)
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
    
    % 边界电极识别 (优化版：物理真实的平行动极板，消除人为的“点漏斗”和“斜拉杆源”)
    % 1. 顶部固定端作为唯一的正电极板 (仅限 y=1 上的固体节点)
    top_nodes = idx_map(Y_coord == 1 & is_solid);
    
    % 2. 右侧端部边界作为唯一的负电极板 (仅限 x=nelx_orig 上的固体节点)
    right_nodes = idx_map(X_coord == nelx_orig & is_solid);
    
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
    
    % 【优化 1：使用 bwdist 将 phi 的解平滑外推到空气域，使边界切向梯度零失真】
    [~, nearest_idx] = bwdist(is_solid);
    phi_extended = phi;
    phi_extended(~is_solid) = phi(nearest_idx(~is_solid));
    
    [gx, gy] = gradient(phi_extended);
    Gx = -gx; Gy = -gy;
    
    % 用完美电流场强行梳理极性
    dot_val = U_raw .* Gx + V_raw .* Gy;
    flip_mask = (dot_val < 0) & is_solid;
    
    U_orig = U_raw; V_orig = V_raw;
    U_orig(flip_mask) = -U_orig(flip_mask);
    V_orig(flip_mask) = -V_orig(flip_mask);

    % ================= 步骤 2：流场平滑与边界切向投射 (优化点 2：强迫速度场贴边) =================
    K_smooth = ones(5,5); W_mask = double(is_solid);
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

    % 计算固体边界的法向向量并在边界上对速度场做正交投影，消除流线穿墙 (使用平滑后的密度场提取法向以消除高频噪声折线)
    x_phys_smooth = conv2(x_phys, ones(5,5)/25, 'same');
    [nx_raw, ny_raw] = gradient(x_phys_smooth);
    n_mag = sqrt(nx_raw.^2 + ny_raw.^2);
    max_grad = max(n_mag(:)) + 1e-6;
    is_boundary = n_mag > 0.1 * max_grad;
    
    % 定义不需要切向投影的边界区域 (仅限最外层的第1行和第nelx列，允许纤维正常穿出而不“回头”，防止侧墙未投影导致流线弯向角点)
    is_inlet_outlet = false(nely_orig, nelx_orig);
    is_inlet_outlet(1, 1:round(nelx_orig/2)+2) = true; % 顶部固定端仅限第1行
    is_inlet_outlet(round(nely_orig/2)-2:end, nelx_orig) = true; % 右侧端面仅限最后一列
    
    % 从边界投影中排除进口/出口边界
    is_boundary = is_boundary & ~is_inlet_outlet;
    
    nx = zeros(size(x_phys));
    ny = zeros(size(x_phys));
    nx(is_boundary) = nx_raw(is_boundary) ./ n_mag(is_boundary);
    ny(is_boundary) = ny_raw(is_boundary) ./ n_mag(is_boundary);
    
    % u_proj = u - (u . n)*n
    dot_un = U_orig .* nx + V_orig .* ny;
    U_orig(is_boundary) = U_orig(is_boundary) - dot_un(is_boundary) .* nx(is_boundary);
    V_orig(is_boundary) = V_orig(is_boundary) - dot_un(is_boundary) .* ny(is_boundary);
    
    % 重新归一化
    mag = sqrt(U_orig.^2 + V_orig.^2) + 1e-6;
    U_orig(is_solid) = U_orig(is_solid) ./ mag(is_solid);
    V_orig(is_solid) = V_orig(is_solid) ./ mag(is_solid);

    % ================= 步骤 3：固体子图泊松流函数求解 (优化点 3：天然满足边界平行) =================
    solid_idx = find(is_solid);
    N_solid = length(solid_idx);
    grid_to_solid = zeros(nely_orig, nelx_orig);
    grid_to_solid(solid_idx) = 1:N_solid;
    
    % 建立局部的固体图 Laplacian 关系
    idx_map_solid = reshape(1:N_all, nely_orig, nelx_orig);
    idx1_x_s = idx_map_solid(:, 1:end-1); idx2_x_s = idx_map_solid(:, 2:end);
    idx1_y_s = idx_map_solid(1:end-1, :); idx2_y_s = idx_map_solid(2:end, :);
    
    valid_x_s = is_solid(:, 1:end-1) & is_solid(:, 2:end);
    valid_y_s = is_solid(1:end-1, :) & is_solid(2:end, :);
    
    node1_x = idx1_x_s(valid_x_s); node2_x = idx2_x_s(valid_x_s);
    node1_y = idx1_y_s(valid_y_s); node2_y = idx2_y_s(valid_y_s);
    
    s_node1_x = grid_to_solid(node1_x); s_node2_x = grid_to_solid(node2_x);
    s_node1_y = grid_to_solid(node1_y); s_node2_y = grid_to_solid(node2_y);
    
    I_solid = [s_node1_x; s_node2_x; s_node1_y; s_node2_y];
    J_solid = [s_node2_x; s_node1_x; s_node2_y; s_node1_y];
    V_solid = ones(length(I_solid), 1);
    
    A_solid = sparse(I_solid, J_solid, V_solid, N_solid, N_solid);
    D_solid = sparse(1:N_solid, 1:N_solid, sum(A_solid, 2), N_solid, N_solid);
    L_solid = A_solid - D_solid; % 负半定 Laplacian
    
    % 计算右侧旋度向量
    target_x = -0.5 * (V_orig(node1_x) + V_orig(node2_x));
    target_y =  0.5 * (U_orig(node1_y) + U_orig(node2_y));
    
    b_solid = accumarray(s_node1_x, target_x, [N_solid, 1]) + ...
              accumarray(s_node2_x, -target_x, [N_solid, 1]) + ...
              accumarray(s_node1_y, target_y, [N_solid, 1]) + ...
              accumarray(s_node2_y, -target_y, [N_solid, 1]);
          
    % ================= 步骤 3：结合文献第四章 J4 涡度最小化的泊松求解 =================
    % 带涡度惩罚项的正则化求解矩阵：L_solid_reg = L_solid - gamma * L_solid^2 - 1e-6 * I
    % 这在数学上完美等价于最小化：J_4 = 0.5 * ||V - A*phi||^2 + 0.5 * gamma * ||B*phi||^2
    if gamma > 0
        L_solid_sq = L_solid * L_solid;
        L_solid_reg = L_solid - gamma * L_solid_sq - 1e-6 * sparse(1:N_solid, 1:N_solid, ones(N_solid, 1), N_solid, N_solid);
    else
        L_solid_reg = L_solid - 1e-6 * sparse(1:N_solid, 1:N_solid, ones(N_solid, 1), N_solid, N_solid);
    end
    psi_solid = L_solid_reg \ b_solid;
    
    psi_orig = zeros(nely_orig, nelx_orig);
    psi_orig(is_solid) = psi_solid;

    % ================= 步骤 4：基于 bwdist 的外推平滑与三次插值渲染 (优化点 4：消除边界插值 NaN 缺损) =================
    psi_extended = psi_orig;
    psi_extended(~is_solid) = psi_orig(nearest_idx(~is_solid));
    
    K_psi = ones(3,3)/9;
    for p = 1:2
        psi_extended = conv2(psi_extended, K_psi, 'same');
    end
    
    [X_grid, Y_grid] = meshgrid(1:nelx_orig, 1:nely_orig);
    scale = 6;
    [X_fine, Y_fine] = meshgrid(linspace(1, nelx_orig, nelx_orig*scale), linspace(1, nely_orig, nely_orig*scale));
    
    psi_fine = interp2(X_grid, Y_grid, psi_extended, X_fine, Y_fine, 'cubic');
    phys_fine = interp2(X_grid, Y_grid, x_phys, X_fine, Y_fine, 'cubic'); % 【优化 4: 使用 cubic 提取平滑边界，消除线性插值折线】
    
    % 在高分辨率下严格截断边界，保证插值流线和边界齐平
    psi_fine(phys_fine < (ls + 0.05)) = NaN; 
    
    % ================= 步骤 5：可视化高精度渲染 =================
    figure('Color', 'w', 'Name', '优化连续路径提取'); clf; hold on;
    
    % 1. 高分辨率下进行 Padding 填充保证底板无白边，实现全平滑圆弧边缘
    dx_fine = X_fine(1,2) - X_fine(1,1);
    dy_fine = Y_fine(2,1) - Y_fine(1,1);
    x_fine_pad = [X_fine(1,1)-dx_fine, X_fine(1,:), X_fine(1,end)+dx_fine];
    y_fine_pad = [Y_fine(1,1)-dy_fine; Y_fine(:,1); Y_fine(end,1)+dy_fine];
    [X_fine_pad, Y_fine_pad] = meshgrid(x_fine_pad, y_fine_pad);
    phys_fine_pad = padarray(phys_fine, [1 1], 0);
    
    % 2. 灰色底板 (在高分辨率平滑网格上绘制)
    contourf(X_fine_pad, Y_fine_pad, phys_fine_pad, [ls, max(x_phys(:))+1], 'LineColor', 'none', 'FaceColor', [0.88 0.88 0.88]);
    
    % 3. 恒定间距自适应流线布置
    spacing = 2.5; 
    psi_active = psi_fine(~isnan(psi_fine));
    if ~isempty(psi_active)
        psi_min = min(psi_active);
        psi_max = max(psi_active);
        
        margin = 1.25 * spacing; 
        levels = (psi_min + margin) : spacing : (psi_max - margin);
        
        if isempty(levels)
            levels = (psi_min + psi_max) / 2;
        end
        if length(levels) == 1
            levels = [levels, levels]; 
        end
        fprintf('▶ 自动计算纤维流线条数为: %d 条 (体积分数 V_f = %.2f)\n', length(levels), V_f);
        contour(X_fine, Y_fine, psi_fine, levels, 'Color', 'b', 'LineWidth', 1.0);
    else
        contour(X_fine, Y_fine, psi_fine, 10, 'Color', 'b', 'LineWidth', 1.0);
    end
    
    % 4. 遮罩外部空气区域 (Cookie Cutter 作为二次安全手段，在高分辨率平滑网格上绘制)
    contourf(X_fine_pad, Y_fine_pad, -phys_fine_pad, [-ls, -ls], 'LineColor', 'none', 'FaceColor', 'w');
    
    % 5. 压出 1.5 像素锐利黑色固体外边框 (高精平滑外边框，消除粗网格折线)
    contour(X_fine_pad, Y_fine_pad, phys_fine_pad, [ls, ls], 'LineColor', 'k', 'LineWidth', 1.5);
    
    set(gca, 'YDir', 'reverse'); axis equal tight off;
    hold off;
    
    disp('流场积分完毕！已成功运行高精度切投影及固体子图Poisson优化提取算法。');
end
