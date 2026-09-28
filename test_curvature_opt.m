function test_curvature_opt()
clc; close all;
scriptDir = fileparts(mfilename('fullpath'));
addpath(scriptDir);
load(fullfile(scriptDir, 'MixedLoad_extension_refined_200x100', 'mixed_load_extension_results.mat'));
r1 = output.results(1);
r2 = output.results(2);
cfg = output.cfg;

[~, ls1] = post_process_smooth(r1.xPhys, r1.xRhoi, r1.xTheta, cfg.m); close all;
[~, ls2] = post_process_smooth(r2.xPhys, r2.xRhoi, r2.xTheta, cfg.m); close all;

gammas = [0.0, 0.05, 0.15, 0.30];
for g = 1:length(gammas)
    gamma = gammas(g);
    fig = figure('Color','w','Position',[100 100 1200 380],'Visible','off');
    t = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    ax1 = nexttile(t);
    render_opt_panel(ax1, cfg, r1, output.scenarios(1), ls1, gamma);
    
    ax2 = nexttile(t);
    render_opt_panel(ax2, cfg, r2, output.scenarios(2), ls2, gamma);
    
    pngPath = sprintf('Figures/test_gamma_%.2f.png', gamma);
    exportgraphics(fig, pngPath, 'Resolution', 300);
    close(fig);
    fprintf('Generated test image for gamma = %.2f: %s\n', gamma, pngPath);
end
end

function render_opt_panel(ax, cfg, result, scenario, ls, gamma)
    hold(ax, 'on');
    x_phys = result.xPhys;
    x_rhoi = result.xRhoi;
    x_theta = result.xTheta;
    m = cfg.m;
    
    [nely_orig, nelx_orig] = size(x_phys);
    n_sub = 2^m;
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

    % 1. Harmonic potential field for natural, continuous polarity alignment
    % Clamped left end as source (x=1), right end as sink (x=nelx)
    N_all = nely_orig * nelx_orig;
    idx_map = reshape(1:N_all, nely_orig, nelx_orig);
    [X_coord, Y_coord] = meshgrid(1:nelx_orig, 1:nely_orig);
    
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
    
    left_nodes = idx_map(X_coord == 1 & is_solid);
    right_nodes = idx_map(X_coord == nelx_orig & is_solid);
    air_nodes = idx_map(~is_solid);
    
    is_known = false(N_all, 1);
    is_known(left_nodes) = true;
    is_known(right_nodes) = true;
    is_known(air_nodes) = true;
    is_unknown = ~is_known;
    
    x_k = zeros(N_all, 1);
    x_k(left_nodes) = 1; % Left support is positive pole
    
    L_uu = L_phi(is_unknown, is_unknown);
    L_uk = L_phi(is_unknown, is_known);
    b_u = -L_uk * x_k(is_known);
    
    x_u = L_uu \ b_u;
    phi_vec = zeros(N_all, 1);
    phi_vec(is_known) = x_k(is_known);
    phi_vec(is_unknown) = x_u;
    phi = reshape(phi_vec, nely_orig, nelx_orig);
    
    [~, nearest_idx] = bwdist(is_solid);
    phi_ext = phi;
    phi_ext(~is_solid) = phi(nearest_idx(~is_solid));
    [gx, gy] = gradient(phi_ext);
    Gx = -gx; Gy = -gy;
    
    dot_val = U_raw .* Gx + V_raw .* Gy;
    flip_mask = (dot_val < 0) & is_solid;
    U_orig = U_raw; V_orig = V_raw;
    U_orig(flip_mask) = -U_orig(flip_mask);
    V_orig(flip_mask) = -V_orig(flip_mask);

    % 2. Multi-pass smoothing with boundary projection
    K_smooth = ones(5,5); W_mask = double(is_solid);
    for pass = 1:3
        U_sum = conv2(U_orig .* W_mask, K_smooth, 'same');
        V_sum = conv2(V_orig .* W_mask, K_smooth, 'same');
        W_sum = conv2(W_mask, K_smooth, 'same'); 
        U_orig(is_solid) = U_sum(is_solid) ./ W_sum(is_solid);
        V_orig(is_solid) = V_sum(is_solid) ./ W_sum(is_solid);
        mag = sqrt(U_orig.^2 + V_orig.^2) + 1e-6;
        U_orig(is_solid) = U_orig(is_solid) ./ mag(is_solid);
        V_orig(is_solid) = V_orig(is_solid) ./ mag(is_solid);
    end

    % Boundary tangential projection
    x_phys_smooth = conv2(x_phys, ones(5,5)/25, 'same');
    [nx_raw, ny_raw] = gradient(x_phys_smooth);
    n_mag = sqrt(nx_raw.^2 + ny_raw.^2);
    max_grad = max(n_mag(:)) + 1e-6;
    is_boundary = (n_mag > 0.12 * max_grad) & is_solid;
    
    % Exclude left support and rightmost loaded edge from boundary projection
    is_boundary(:, 1:2) = false;
    is_boundary(:, end-1:end) = false;
    
    nx = zeros(size(x_phys)); ny = zeros(size(x_phys));
    nx(is_boundary) = nx_raw(is_boundary) ./ n_mag(is_boundary);
    ny(is_boundary) = ny_raw(is_boundary) ./ n_mag(is_boundary);
    
    dot_un = U_orig .* nx + V_orig .* ny;
    U_orig(is_boundary) = U_orig(is_boundary) - dot_un(is_boundary) .* nx(is_boundary);
    V_orig(is_boundary) = V_orig(is_boundary) - dot_un(is_boundary) .* ny(is_boundary);
    mag = sqrt(U_orig.^2 + V_orig.^2) + 1e-6;
    U_orig(is_solid) = U_orig(is_solid) ./ mag(is_solid);
    V_orig(is_solid) = V_orig(is_solid) ./ mag(is_solid);

    % 3. Graph Laplacian with J4 vorticity/curvature penalty (gamma)
    solid_idx = find(is_solid);
    N_solid = length(solid_idx);
    grid_to_solid = zeros(nely_orig, nelx_orig);
    grid_to_solid(solid_idx) = 1:N_solid;
    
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
    L_solid = A_solid - D_solid;
    
    target_x = -0.5 * (V_orig(node1_x) + V_orig(node2_x));
    target_y =  0.5 * (U_orig(node1_y) + U_orig(node2_y));
    
    b_solid = accumarray(s_node1_x, target_x, [N_solid, 1]) + ...
              accumarray(s_node2_x, -target_x, [N_solid, 1]) + ...
              accumarray(s_node1_y, target_y, [N_solid, 1]) + ...
              accumarray(s_node2_y, -target_y, [N_solid, 1]);
          
    if gamma > 0
        L_solid_sq = L_solid * L_solid;
        L_solid_reg = L_solid - gamma * L_solid_sq - 1e-6 * sparse(1:N_solid, 1:N_solid, ones(N_solid, 1), N_solid, N_solid);
    else
        L_solid_reg = L_solid - 1e-6 * sparse(1:N_solid, 1:N_solid, ones(N_solid, 1), N_solid, N_solid);
    end
    psi_solid = L_solid_reg \ b_solid;
    
    psi_orig = zeros(nely_orig, nelx_orig);
    psi_orig(is_solid) = psi_solid;
    
    psi_ext = psi_orig;
    psi_ext(~is_solid) = psi_orig(nearest_idx(~is_solid));
    K_psi = ones(3,3)/9;
    for p = 1:2
        psi_ext = conv2(psi_ext, K_psi, 'same');
    end

    % 4. Render on high-res grid
    [X_grid, Y_grid] = meshgrid(1:nelx_orig, 1:nely_orig);
    scale = 3;
    [X_fine, Y_fine] = meshgrid(linspace(1, nelx_orig, nelx_orig*scale), linspace(1, nely_orig, nely_orig*scale));
    
    psi_fine = interp2(X_grid, Y_grid, psi_ext, X_fine, Y_fine, 'cubic');
    phys_fine = interp2(X_grid, Y_grid, x_phys, X_fine, Y_fine, 'linear');
    psi_fine(phys_fine < (ls + 0.03)) = NaN;
    
    % Draw solid plate
    x_phys_pad = padarray(x_phys, [1 1], 0);
    [X_pad, Y_pad] = meshgrid(0:nelx_orig+1, 0:nely_orig+1);
    contourf(ax, X_pad, Y_pad, x_phys_pad, [ls, max(x_phys(:))+1], ...
        'LineColor', 'none', 'FaceColor', [0.88 0.88 0.88]);
    contour(ax, X_pad, Y_pad, x_phys_pad, [ls ls], ...
        'LineColor', 'k', 'LineWidth', 1.3);
    
    % Adaptive streamline spacing
    spacing = 1.3;
    psi_active = psi_fine(~isnan(psi_fine));
    if ~isempty(psi_active)
        psi_min = min(psi_active);
        psi_max = max(psi_active);
        margin = 0.5 * spacing;
        levels = (psi_min + margin) : spacing : (psi_max - margin);
        if isempty(levels), levels = (psi_min + psi_max)/2; end
        if length(levels) == 1, levels = [levels, levels]; end
        contour(ax, X_fine, Y_fine, psi_fine, levels, 'Color', 'b', 'LineWidth', 0.95);
    end
    
    set(ax, 'YDir', 'reverse');
    axis(ax, 'equal'); axis(ax, 'tight'); axis(ax, 'off');
    
    title(ax, {sprintf('%s, $N_f=%d$', scenario.name, scenario.Nf), ...
        sprintf('$\\mu_C=%.3f$, $\\sigma_C=%.3f$, $J=%.3f$', ...
        result.muC, result.sigmaC, result.J)}, ...
        'Interpreter', 'latex', 'FontSize', 11, 'FontName', 'Times New Roman', ...
        'FontWeight', 'normal');
    hold(ax, 'off');
end
