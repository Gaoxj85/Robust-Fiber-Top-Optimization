function generate_mixed_load_streamline_comparison(varargin)
% GENERATE_MIXED_LOAD_STREAMLINE_COMPARISON
% Re-generates Figure 17(b) using smooth boundary extraction (post_process_smooth)
% and continuous streamline reconstruction matching the exact styling of Figure 10
% (pure Graph Laplacian flow, scaled line spacing, crisp solid plate and contours).
% 
% Syntax:
%   generate_mixed_load_streamline_comparison()          % uses optimal spacing = 2.2
%   generate_mixed_load_streamline_comparison(spacing)   % custom spacing (e.g. 2.0, 2.2)

if nargin >= 1 && ~isempty(varargin{1})
    spacing = varargin{1};
else
    spacing = 2.2; % Optimal scaled spacing for 200x100 mesh matching Figure 10 density
end

clc; close all;
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
addpath(scriptDir);

matPath = fullfile(scriptDir, 'MixedLoad_extension_refined_200x100', 'mixed_load_extension_results.mat');
if ~exist(matPath, 'file')
    error('Cannot find results file: %s', matPath);
end

data = load(matPath);
output = data.output;
cfg = output.cfg;
scenarios = output.scenarios;
results = output.results;

fprintf('Loaded results for %d scenarios on %dx%d mesh (spacing = %.2f).\n', ...
    length(results), cfg.nelx, cfg.nely, spacing);

% 1. Compute volume-preserving level-set thresholds for both designs
ls_thresh = zeros(1, 2);
for i = 1:2
    fprintf('Computing level-set threshold for %s ...\n', scenarios(i).name);
    [~, ls_thresh(i)] = post_process_smooth(results(i).xPhys, results(i).xRhoi, results(i).xTheta, cfg.m);
    close(gcf);
end

% 2. Render side-by-side high-resolution streamline figure matching Figure 10
fig = figure('Color', 'w', 'Position', [100 100 1200 380], 'Visible', 'off');
t = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

for i = 1:2
    ax = nexttile(t);
    render_fig10_panel(ax, cfg, results(i), scenarios(i), ls_thresh(i), spacing);
end

% 3. Export to target directories
targetDirs = {
    fullfile(scriptDir, 'MixedLoad_extension_refined_200x100'), ...
    fullfile(scriptDir, '..', 'Robust_Fiber_Top_submitted'), ...
    fullfile(scriptDir, '..', 'Figures')
};

for d = 1:length(targetDirs)
    outDir = targetDirs{d};
    if exist(outDir, 'dir')
        pdfPath = fullfile(outDir, 'mixed_load_design_comparison.pdf');
        pngPath = fullfile(outDir, 'mixed_load_design_comparison.png');
        exportgraphics(fig, pdfPath, 'ContentType', 'vector');
        exportgraphics(fig, pngPath, 'Resolution', 400);
        fprintf('Saved PDF and PNG to %s\n', outDir);
        
        if contains(outDir, 'Robust_Fiber_Top_submitted')
            previewPath = fullfile(outDir, 'mixed_load_design_comparison_preview.png');
            exportgraphics(fig, previewPath, 'Resolution', 300);
            fprintf('Saved preview PNG to %s\n', previewPath);
        end
    end
end

close(fig);
fprintf('Figure 17(b) Figure-10-styled re-generation completed successfully!\n');
end

function render_fig10_panel(ax, cfg, result, scenario, ls, spacing)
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

    % Exactly as in Figure 10 (post_process_streamline.m)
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

    % Gaussian direction smoothing matched to physical filter scale on 200x100 mesh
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
        V_orig(is_solid) = V_sum(is_solid) ./ mag(is_solid);
    end

    % Domain padding
    pad = 8;
    nely = nely_orig + 2*pad;
    nelx = nelx_orig + 2*pad;
    U = zeros(nely, nelx);
    V = zeros(nely, nelx);
    U(pad+1:pad+nely_orig, pad+1:pad+nelx_orig) = U_orig .* x_phys;
    V(pad+1:pad+nely_orig, pad+1:pad+nelx_orig) = V_orig .* x_phys;

    % Pure Graph Laplacian solver (identical to Figure 10)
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

    % Render crisp solid plate & boundary
    x_phys_pad = padarray(x_phys, [1 1], 0);
    [X_pad, Y_pad] = meshgrid(0:nelx_orig+1, 0:nely_orig+1);
    contourf(ax, X_pad, Y_pad, x_phys_pad, [ls, max(x_phys(:))+1], ...
        'LineColor', 'none', 'FaceColor', [0.88 0.88 0.88]);
    contour(ax, X_pad, Y_pad, x_phys_pad, [ls ls], ...
        'LineColor', 'k', 'LineWidth', 1.5);

    % Render streamlines with scaled spacing
    [X_grid, Y_grid] = meshgrid(1:nelx_orig, 1:nely_orig);
    scale = 4;
    [X_fine, Y_fine] = meshgrid(linspace(1, nelx_orig, nelx_orig*scale), ...
                                linspace(1, nely_orig, nely_orig*scale));
    psi_fine = interp2(X_grid, Y_grid, psi_orig, X_fine, Y_fine, 'cubic');
    phys_fine = interp2(X_grid, Y_grid, x_phys, X_fine, Y_fine, 'linear');
    psi_fine(phys_fine < (ls + 0.03)) = NaN;

    psi_active = psi_fine(~isnan(psi_fine));
    if ~isempty(psi_active)
        psi_min = min(psi_active);
        psi_max = max(psi_active);
        margin = 0.5 * spacing;
        levels = (psi_min + margin) : spacing : (psi_max - margin);
        if isempty(levels), levels = (psi_min + psi_max)/2; end
        if length(levels) == 1, levels = [levels, levels]; end
        contour(ax, X_fine, Y_fine, psi_fine, levels, 'Color', 'b', 'LineWidth', 1.2);
    end

    set(ax, 'YDir', 'reverse');
    axis(ax, 'equal'); axis(ax, 'tight'); axis(ax, 'off');
    name_clean = strrep(scenario.name, 'Mixed directions: ', '');
    title(ax, {sprintf('%s, $N_f=%d$', name_clean, scenario.Nf), ...
        sprintf('$\\mu_C=%.3f$, $\\sigma_C=%.3f$, $J=%.3f$', ...
        result.muC, result.sigmaC, result.J)}, ...
        'Interpreter', 'latex', 'FontSize', 18, 'FontName', 'Times New Roman', ...
        'FontWeight', 'normal');
    hold(ax, 'off');
end
