function compare_m_display_options()
addpath('Robust_Fiber_Top_Code');
data = load('Robust_Fiber_Top_Code/IDCP_concurrency_paper/idcp_concurrency_results.mat');
runs = data.output.mRuns;
tableData = data.output.mTable;
artifactDir = 'C:/Users/dell/.gemini/antigravity/brain/05f9fefc-7554-4500-b4b7-a34dc08af4b5';

% Precompute ls and xSmooth for each run
xSmooth = cell(3,1);
ls = zeros(3,1);
for i = 1:3
    r = runs{i};
    [xSmooth{i}, ls(i)] = post_process_smooth(r.xPhys, r.xRhoi, r.xTheta, r.m);
    close(gcf);
end

% ==================== OPTION 1: Continuous Streamlines ====================
fprintf('Generating Option 1: Streamlines...\n');
fig1 = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 9.2]);
t1 = tiledlayout(fig1, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:3
    ax = nexttile(t1);
    r = runs{i};
    render_streamline_to_ax(ax, r.xPhys, r.xRhoi, r.xTheta, r.m, ls(i), xSmooth{i});
    panel = char('a' + i - 1);
    title(ax, sprintf('(%s) $m=%d$, $J=%.3f$', panel, tableData.m(i), tableData.FinalObjective(i)), ...
        'Interpreter', 'latex', 'FontSize', 11, 'FontName', 'Times New Roman');
end
exportgraphics(fig1, fullfile(artifactDir, 'option1_streamlines.png'), 'Resolution', 300);
exportgraphics(fig1, fullfile(artifactDir, 'option1_streamlines.pdf'), 'ContentType', 'vector');
close(fig1);

% ==================== OPTION 2A: Tuned Discrete Elements (stride=2, len=1.8, lw=0.8) ====================
fprintf('Generating Option 2A: Tuned Segments (stride=2)...\n');
fig2a = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 9.2]);
t2a = tiledlayout(fig2a, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:3
    ax = nexttile(t2a);
    r = runs{i};
    render_tuned_segments_to_ax(ax, r.xPhys, r.xRhoi, r.xTheta, r.m, ls(i), xSmooth{i}, 2, 1.6, 0.8);
    panel = char('a' + i - 1);
    title(ax, sprintf('(%s) $m=%d$, $J=%.3f$', panel, tableData.m(i), tableData.FinalObjective(i)), ...
        'Interpreter', 'latex', 'FontSize', 11, 'FontName', 'Times New Roman');
end
exportgraphics(fig2a, fullfile(artifactDir, 'option2a_stride2.png'), 'Resolution', 300);
close(fig2a);

% ==================== OPTION 2B: Tuned Discrete Elements (stride=3, len=2.4, lw=1.0) ====================
fprintf('Generating Option 2B: Tuned Segments (stride=3)...\n');
fig2b = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 9.2]);
t2b = tiledlayout(fig2b, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:3
    ax = nexttile(t2b);
    r = runs{i};
    render_tuned_segments_to_ax(ax, r.xPhys, r.xRhoi, r.xTheta, r.m, ls(i), xSmooth{i}, 3, 2.2, 1.0);
    panel = char('a' + i - 1);
    title(ax, sprintf('(%s) $m=%d$, $J=%.3f$', panel, tableData.m(i), tableData.FinalObjective(i)), ...
        'Interpreter', 'latex', 'FontSize', 11, 'FontName', 'Times New Roman');
end
exportgraphics(fig2b, fullfile(artifactDir, 'option2b_stride3.png'), 'Resolution', 300);
exportgraphics(fig2b, fullfile(artifactDir, 'option2b_stride3.pdf'), 'ContentType', 'vector');
close(fig2b);

fprintf('All comparison options generated successfully!\n');
end

function render_streamline_to_ax(ax, x_phys, x_rhoi, x_theta, m, ls, x_plot)
    [nely_orig, nelx_orig] = size(x_phys);
    n_sub = 2^m;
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
    pad = 8;
    nely = nely_orig + 2*pad;
    nelx = nelx_orig + 2*pad;
    U = zeros(nely, nelx);
    V = zeros(nely, nelx);
    U(pad+1:pad+nely_orig, pad+1:pad+nelx_orig) = U_orig .* x_phys;
    V(pad+1:pad+nely_orig, pad+1:pad+nelx_orig) = V_orig .* x_phys;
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
    
    x_phys_pad = padarray(x_plot, [1 1], 0);
    [X_pad, Y_pad] = meshgrid(0:nelx_orig+1, 0:nely_orig+1);
    contourf(ax, X_pad, Y_pad, x_phys_pad, [ls, max(x_plot(:))+1], 'LineColor', 'none', 'FaceColor', [0.88 0.88 0.88]);
    hold(ax, 'on');
    
    [X_grid, Y_grid] = meshgrid(1:nelx_orig, 1:nely_orig);
    scale = 4;
    [X_fine, Y_fine] = meshgrid(linspace(1, nelx_orig, nelx_orig*scale), linspace(1, nely_orig, nely_orig*scale));
    psi_fine = interp2(X_grid, Y_grid, psi_orig, X_fine, Y_fine, 'cubic');
    phys_fine = interp2(X_grid, Y_grid, x_plot, X_fine, Y_fine, 'linear');
    solid_fine = interp2(X_grid, Y_grid, double(x_plot >= ls), X_fine, Y_fine, 'nearest', 0) > 0.5;
    psi_fine((phys_fine < (ls + 0.05)) | ~solid_fine) = NaN;
    spacing = 2;
    psi_active = psi_fine(~isnan(psi_fine));
    if ~isempty(psi_active)
        psi_min = min(psi_active); psi_max = max(psi_active);
        margin = 0.5 * spacing;
        levels = (psi_min + margin) : spacing : (psi_max - margin);
        if isempty(levels); levels = (psi_min + psi_max)/2; end
        if length(levels) == 1; levels = [levels, levels]; end
        contour(ax, X_fine, Y_fine, psi_fine, levels, 'Color', [0.00 0.20 0.85], 'LineWidth', 1.1);
    end
    outside_pad = double(x_phys_pad < ls);
    contourf(ax, X_pad, Y_pad, outside_pad, [0.5 1.5], 'LineColor', 'none', 'FaceColor', 'w');
    contour(ax, X_pad, Y_pad, x_phys_pad, [ls, ls], 'LineColor', 'k', 'LineWidth', 1.5);
    set(ax, 'YDir', 'reverse'); axis(ax, 'equal'); axis(ax, 'tight'); axis(ax, 'off');
end

function render_tuned_segments_to_ax(ax, x_phys, x_rhoi, x_theta, m, ls, x_plot, stride, len_mult, lw)
    [nely, nelx] = size(x_phys);
    x_phys_pad = padarray(x_plot, [1 1], 0);
    [X_pad, Y_pad] = meshgrid(0:nelx+1, 0:nely+1);
    
    contourf(ax, X_pad, Y_pad, x_phys_pad, [ls, max(x_plot(:))+1], 'LineColor', 'none', 'FaceColor', [0.88 0.88 0.88]);
    hold(ax, 'on');
    
    n_sub = 2^m;
    color_map = lines(n_sub);
    half_len = 0.5 * stride * len_mult;
    
    for k_plot = 1:n_sub
        plot_x = []; plot_y = [];
        for i = round(stride/2):stride:nelx
            for j = round(stride/2):stride:nely
                if x_plot(j, i) >= ls
                    max_W = -1; k_max = 1;
                    for k = 1:n_sub
                        bin_path = dec2bin(k-1, m);
                        W_k = 1.0;
                        for v = 1:m
                            rho_v = x_rhoi(j, i, v);
                            if bin_path(v) == '0'; W_k = W_k * (1 - rho_v);
                            else; W_k = W_k * rho_v; end
                        end
                        if W_k > max_W; max_W = W_k; k_max = k; end
                    end
                    if k_max == k_plot
                        theta_mid = (2*k_max - 1 - n_sub) / (2 * n_sub) * pi;
                        theta_total = theta_mid + x_theta(j, i);
                        dx = half_len * cos(theta_total);
                        dy = -half_len * sin(theta_total);
                        
                        % check endpoint containment
                        plot_x = [plot_x, i - dx, i + dx, NaN];
                        plot_y = [plot_y, j - dy, j + dy, NaN];
                    end
                end
            end
        end
        if ~isempty(plot_x)
            plot(ax, plot_x, plot_y, 'Color', color_map(k_plot, :), 'LineWidth', lw);
        end
    end
    
    outside_pad = double(x_phys_pad < ls);
    contourf(ax, X_pad, Y_pad, outside_pad, [0.5 1.5], 'LineColor', 'none', 'FaceColor', 'w');
    contour(ax, X_pad, Y_pad, x_phys_pad, [ls, ls], 'LineColor', 'k', 'LineWidth', 1.5);
    set(ax, 'YDir', 'reverse'); axis(ax, 'equal'); axis(ax, 'tight'); axis(ax, 'off');
end
