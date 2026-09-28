function test_smooth_cant()
clc; close all;
scriptDir = fileparts(mfilename('fullpath'));
addpath(scriptDir);

load(fullfile(scriptDir, 'MixedLoad_extension_refined_200x100', 'mixed_load_extension_results.mat'));
r1 = output.results(1);
r2 = output.results(2);
cfg = output.cfg;

[~, ls1] = post_process_smooth(r1.xPhys, r1.xRhoi, r1.xTheta, cfg.m); close all;
[~, ls2] = post_process_smooth(r2.xPhys, r2.xRhoi, r2.xTheta, cfg.m); close all;

for gamma = [0.0, 0.05, 0.10]
    fig = figure('Color','w','Position',[100 100 1200 380],'Visible','off');
    t = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    ax1 = nexttile(t);
    render_smooth_cantilever(ax1, cfg, r1, output.scenarios(1), ls1, gamma);
    
    ax2 = nexttile(t);
    render_smooth_cantilever(ax2, cfg, r2, output.scenarios(2), ls2, gamma);
    
    pngPath = fullfile(scriptDir, '..', 'Figures', sprintf('test_smooth_cant_gamma_%.2f.png', gamma));
    exportgraphics(fig, pngPath, 'Resolution', 300);
    close(fig);
    fprintf('Generated: %s\n', pngPath);
end
end

function render_smooth_cantilever(ax, cfg, result, scenario, ls, gamma)
    hold(ax, 'on');
    x_phys = result.xPhys;
    x_rhoi = result.xRhoi;
    x_theta = result.xTheta;
    m = cfg.m;
    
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

    % Standard cantilever upper/lower polarity
    [ry, ~] = find(is_solid);
    mid_y = mean(ry); 
    for i = 1:nelx_orig
        for j = 1:nely_orig
            if is_solid(j, i) && j > mid_y && U_orig(j, i) > 0
                U_orig(j, i) = -U_orig(j, i);
                V_orig(j, i) = -V_orig(j, i);
            end
        end
    end

    % Smoothing: Gaussian kernel matched to physical element size
    K_smooth = fspecial('gaussian', [7 7], 1.5);
    W_mask = double(is_solid);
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

    % Boundary projection to smooth wall transitions
    x_phys_smooth = conv2(x_phys, ones(5,5)/25, 'same');
    [nx_raw, ny_raw] = gradient(x_phys_smooth);
    n_mag = sqrt(nx_raw.^2 + ny_raw.^2);
    max_grad = max(n_mag(:)) + 1e-6;
    is_bnd = (n_mag > 0.12 * max_grad) & is_solid;
    is_bnd(:, 1:2) = false;
    
    nx = nx_raw ./ (n_mag + 1e-6);
    ny = ny_raw ./ (n_mag + 1e-6);
    dot_un = U_orig .* nx + V_orig .* ny;
    U_orig(is_bnd) = U_orig(is_bnd) - 0.75 * dot_un(is_bnd) .* nx(is_bnd);
    V_orig(is_bnd) = V_orig(is_bnd) - 0.75 * dot_un(is_bnd) .* ny(is_bnd);
    mag = sqrt(U_orig.^2 + V_orig.^2) + 1e-6;
    U_orig(is_solid) = U_orig(is_solid) ./ mag(is_solid);
    V_orig(is_solid) = V_orig(is_solid) ./ mag(is_solid);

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

    if gamma > 0
        L_reg = L - gamma * (L * L) - 1e-6 * speye(N_all);
    else
        L_reg = L;
        L_reg(1,:) = 0; L_reg(1,1) = 1; b_vec(1) = 0;
    end
    psi_vec = L_reg \ b_vec;
    psi_padded = reshape(psi_vec, nely, nelx);
    psi_orig = psi_padded(pad+1:pad+nely_orig, pad+1:pad+nelx_orig);

    % Stream function smoothing to eliminate local kinks
    K_psi = fspecial('gaussian', [5 5], 1.2);
    psi_orig = conv2(psi_orig, K_psi, 'same');

    % Render solid
    x_phys_pad = padarray(x_phys, [1 1], 0);
    [X_pad, Y_pad] = meshgrid(0:nelx_orig+1, 0:nely_orig+1);
    contourf(ax, X_pad, Y_pad, x_phys_pad, [ls, max(x_phys(:))+1], ...
        'LineColor', 'none', 'FaceColor', [0.88 0.88 0.88]);
    contour(ax, X_pad, Y_pad, x_phys_pad, [ls ls], ...
        'LineColor', 'k', 'LineWidth', 1.3);

    % Render streamlines
    [X_grid, Y_grid] = meshgrid(1:nelx_orig, 1:nely_orig);
    scale = 3;
    [X_fine, Y_fine] = meshgrid(linspace(1, nelx_orig, nelx_orig*scale), ...
                                linspace(1, nely_orig, nely_orig*scale));
    psi_fine = interp2(X_grid, Y_grid, psi_orig, X_fine, Y_fine, 'cubic');
    phys_fine = interp2(X_grid, Y_grid, x_phys, X_fine, Y_fine, 'linear');
    psi_fine(phys_fine < (ls + 0.03)) = NaN;

    spacing = 1.25;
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
