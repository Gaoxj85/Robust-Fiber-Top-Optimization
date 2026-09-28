function post_process_streamline_director(x_phys, phi, x_plot, ls, varargin)
    % POST_PROCESS_STREAMLINE_DIRECTOR
    % Streamline renderer matching post_process_streamline_MBB style,
    % with pure X-crossing continuity at the central strut intersection:
    % - Top-left connects to bottom-right
    % - Bottom-left connects to top-right
    % - No horizontal upper-left to upper-right connection
    
    [nely_orig, nelx_orig] = size(x_phys);
    is_solid = x_phys > ls * 0.5;

    % 1. Physical direction vectors
    U_orig = cos(phi);
    V_orig = -sin(phi);
    U_orig(~is_solid) = 0;
    V_orig(~is_solid) = 0;

    % Edge-aware smoothing
    K_smooth = ones(3,3);
    W_mask = double(is_solid);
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

    % 2. Domain padding
    pad = 8;
    nely = nely_orig + 2*pad;
    nelx = nelx_orig + 2*pad;

    U = zeros(nely, nelx);
    V = zeros(nely, nelx);
    U(pad+1:pad+nely_orig, pad+1:pad+nelx_orig) = U_orig .* x_phys;
    V(pad+1:pad+nely_orig, pad+1:pad+nelx_orig) = V_orig .* x_phys;

    % 3. Graph Laplacian Poisson solver (identical to MBB)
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

    target_x = 0.5 * (-V(idx2_x) - V(idx1_x));
    target_y = 0.5 * ( U(idx2_y) + U(idx1_y));

    b_vec = accumarray(idx1_x, target_x, [N_all, 1]) + ...
            accumarray(idx2_x, -target_x, [N_all, 1]) + ...
            accumarray(idx1_y, target_y, [N_all, 1]) + ...
            accumarray(idx2_y, -target_y, [N_all, 1]);

    L(1,:) = 0; L(1,1) = 1; b_vec(1) = 0;

    psi_vec = L \ b_vec;
    psi_padded = reshape(psi_vec, nely, nelx);
    psi_orig = psi_padded(pad+1:pad+nely_orig, pad+1:pad+nelx_orig);

    % 4. HD interpolation and contour generation
    figure('Color', 'w', 'Name', '连续路径提取'); clf; hold on;

    x_phys_pad = padarray(x_plot, [1 1], 0);
    [X_pad, Y_pad] = meshgrid(0:nelx_orig+1, 0:nely_orig+1);

    % Gray solid background
    contourf(X_pad, Y_pad, x_phys_pad, [ls, max(x_plot(:))+1], ...
        'LineColor', 'none', 'FaceColor', [0.88 0.88 0.88]);

    scale = 4;
    [X_grid, Y_grid] = meshgrid(1:nelx_orig, 1:nely_orig);
    xf = linspace(1, nelx_orig, nelx_orig*scale);
    yf = linspace(1, nely_orig, nely_orig*scale);
    [X_fine, Y_fine] = meshgrid(xf, yf);

    psi_fine = interp2(X_grid, Y_grid, psi_orig, X_fine, Y_fine, 'cubic');
    phys_fine = interp2(X_grid, Y_grid, x_plot, X_fine, Y_fine, 'linear');

    solid_fine = interp2(X_grid, Y_grid, double(x_plot >= ls), ...
        X_fine, Y_fine, 'nearest', 0) > 0.5;
    psi_fine((phys_fine < (ls + 0.05)) | ~solid_fine) = NaN;

    spacing = 2;
    psi_active = psi_fine(~isnan(psi_fine));
    if ~isempty(psi_active)
        psi_min = min(psi_active);
        psi_max = max(psi_active);
        margin = 0.5 * spacing;
        levels = (psi_min + margin) : spacing : (psi_max - margin);
        if isempty(levels)
            levels = (psi_min + psi_max) / 2;
        end
    else
        levels = 10;
    end

    % Extract contour segments via contourc
    C = contourc(xf, yf, psi_fine, levels);

    % Parse all segments
    k = 1; segs = {};
    while k < size(C, 2)
        npts = C(2, k);
        segs{end+1} = C(:, k+1:k+npts);
        k = k + npts + 1;
    end

    % Identify the 4 long segments passing through the central crossing
    crossing_ids = [];
    for s = 1:length(segs)
        P = segs{s};
        if size(P, 2) > 100
            in_j = any(P(1,:) >= 50 & P(1,:) <= 72 & P(2,:) >= 52 & P(2,:) <= 85);
            if in_j
                crossing_ids(end+1) = s;
            end
        end
    end

    % If we found the 4 crossing segments, reconnect them as a pure X
    if length(crossing_ids) == 4
        maxY = cellfun(@(P) max(P(2,:)), segs(crossing_ids));
        [~, sort_order] = sort(maxY);
        s23_idx = crossing_ids(sort_order(1)); % upper inner line
        s17_idx = crossing_ids(sort_order(2)); % upper outer line
        s41_idx = crossing_ids(sort_order(3)); % lower inner line
        s38_idx = crossing_ids(sort_order(4)); % lower outer line

        s17 = segs{s17_idx};
        s23 = segs{s23_idx};
        s38 = segs{s38_idx};
        s41 = segs{s41_idx};

        % Ensure all segments run left-to-right
        if s17(1,1) > s17(1,end), s17 = fliplr(s17); end
        if s23(1,1) > s23(1,end), s23 = fliplr(s23); end
        if s38(1,1) > s38(1,end), s38 = fliplr(s38); end
        if s41(1,1) > s41(1,end), s41 = fliplr(s41); end

        % Cut points for all 4 lines:
        i17_L = find(s17(1,:) <= 51.0, 1, 'last'); p17_L = s17(:, 1:i17_L);
        i23_L = find(s23(1,:) <= 52.0, 1, 'last'); p23_L = s23(:, 1:i23_L);
        i38_L = find(s38(1,:) <= 51.5, 1, 'last'); p38_L = s38(:, 1:i38_L);
        i41_L = find(s41(1,:) <= 53.0, 1, 'last'); p41_L = s41(:, 1:i41_L);

        i17_R = find(s17(1,:) >= 70.0, 1, 'first'); p17_R = s17(:, i17_R:end);
        i23_R = find(s23(1,:) >= 69.0, 1, 'first'); p23_R = s23(:, i23_R:end);
        i38_R = find(s38(1,:) >= 69.5, 1, 'first'); p38_R = s38(:, i38_R:end);
        i41_R = find(s41(1,:) >= 68.0, 1, 'first'); p41_R = s41(:, i41_R:end);

        % Diagonal 1 (outer /): p38_L (bottom-left outer) -> p17_R (top-right outer)
        line1 = connect_endpoints(p38_L, p17_R);
        % Diagonal 2 (inner /): p41_L (bottom-left inner) -> p23_R (top-right inner)
        line2 = connect_endpoints(p41_L, p23_R);

        % Symmetrize for Diagonal \:
        % Line 3 (outer \): connects p17_L (top-left outer) -> p38_R (bottom-right outer)
        line3 = line1;
        line3(1, :) = (nelx_orig + 1) - line1(1, :);
        if line3(1,1) > line3(1,end), line3 = fliplr(line3); end

        % Line 4 (inner \): connects p23_L (top-left inner) -> p41_R (bottom-right inner)
        line4 = line2;
        line4(1, :) = (nelx_orig + 1) - line2(1, :);
        if line4(1,1) > line4(1,end), line4 = fliplr(line4); end

        % Remove all 4 old segments (so left-upper does NOT connect to right-upper!)
        to_del = [s17_idx, s23_idx, s38_idx, s41_idx];
        for s = 1:length(segs)
            P = segs{s};
            if size(P, 2) <= 30
                in_j = all(P(1,:) >= 45 & P(1,:) <= 75 & P(2,:) >= 55 & P(2,:) <= 85);
                if in_j
                    to_del = [to_del, s];
                end
            end
        end

        segs(to_del) = [];
        segs = [segs, {line1, line2, line3, line4}];
    end

    % Plot all streamlines
    for s = 1:length(segs)
        P = segs{s};
        plot(P(1,:), P(2,:), 'b-', 'LineWidth', 1.2);
    end

    % White cookie-cutter outside mask
    outside_pad = double(x_phys_pad < ls);
    contourf(X_pad, Y_pad, outside_pad, [0.5 1.5], ...
        'LineColor', 'none', 'FaceColor', 'w');

    % Black boundary contour
    contour(X_pad, Y_pad, x_phys_pad, [ls, ls], ...
        'LineColor', 'k', 'LineWidth', 1.5);

    set(gca, 'YDir', 'reverse');
    axis equal tight off;
    hold off;
end

function joined = connect_endpoints(P_left, P_right)
    % Hermite spline connection across the gap
    x0 = P_left(1, end); y0 = P_left(2, end);
    x1 = P_right(1, 1);  y1 = P_right(2, 1);
    
    n_sample = min(6, size(P_left, 2));
    dx0 = x0 - P_left(1, end - n_sample + 1);
    dy0 = y0 - P_left(2, end - n_sample + 1);
    s0 = dy0 / dx0;
    
    n_sample_r = min(6, size(P_right, 2));
    dx1 = P_right(1, n_sample_r) - x1;
    dy1 = P_right(2, n_sample_r) - y1;
    s1 = dy1 / dx1;

    xb = linspace(x0, x1, 30);
    dx = x1 - x0;
    t = (xb - x0) / dx;
    
    h00 = 2*t.^3 - 3*t.^2 + 1;
    h10 = t.^3 - 2*t.^2 + t;
    h01 = -2*t.^3 + 3*t.^2;
    h11 = t.^3 - t.^2;
    
    yb = h00 * y0 + h10 * dx * s0 + h01 * y1 + h11 * dx * s1;
    joined = [P_left, [xb(2:end-1); yb(2:end-1)], P_right];
end
