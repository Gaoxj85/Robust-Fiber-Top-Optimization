% Independent validation of moment-based compliance statistics
% -------------------------------------------------------------------------
% This script compares the moment-based mean and standard deviation of
% compliance with independent direct Monte Carlo sampling for fixed
% deterministic and robust designs. Direct sample compliances are evaluated
% from the exact basis-compliance quadratic form. A subset is independently
% checked by solving the finite element equilibrium equations.

clear; clc; close all;

script_dir = fileparts(mfilename('fullpath'));
addpath(script_dir);
workspace_dir = fileparts(script_dir);
output_dir = fullfile(script_dir, 'Phase4_validation_results');
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

%% Reproducible settings
cfg.N_offline = 1e7;
cfg.N_validation = 1e6;
cfg.batch_size = 2e5;
cfg.num_batches_ci = 20;
cfg.num_direct_fea_checks = 100;
cfg.seed_offline_column = 4101;
cfg.seed_validation_column = 5101;
cfg.seed_offline_lshape = 4102;
cfg.seed_validation_lshape = 5102;
cfg.tcrit95 = 2.093024054; % t_(0.975,19)

column_det = fullfile(script_dir, 'Column_Deterministic_results.mat');
lshape_det = fullfile(script_dir, 'LShape_Deterministic_results.mat');
column_rob = fullfile(workspace_dir, 'Robust-Fiber-top-20260624', ...
    '结果图修改', '柱', '计算结果', 'Column_Sig30_Beta3_results.mat');
lshape_rob = fullfile(workspace_dir, 'Robust-Fiber-top-20260624', ...
    'pdf_results', 'L梁', '计算结果', ...
    'LShape_SigTheta30_SigF0.30_results.mat');

required_files = {column_det, column_rob, lshape_det, lshape_rob};
for i = 1:numel(required_files)
    if ~isfile(required_files{i})
        error(['Required fixed-design file is missing:\n%s\n' ...
            'Generate the deterministic designs before running this script.'], ...
            required_files{i});
    end
end

designs = struct( ...
    'label', {'Column: deterministic', 'Column: robust', ...
              'L-shaped: deterministic', 'L-shaped: robust'}, ...
    'short_label', {'Column deterministic', 'Column robust', ...
                    'L-shaped deterministic', 'L-shaped robust'}, ...
    'geometry', {'column', 'column', 'lshape', 'lshape'}, ...
    'load_model', {'column', 'column', 'lshape', 'lshape'}, ...
    'file', {column_det, column_rob, lshape_det, lshape_rob});

models.column = struct('mu_h', 1.0, 'sigma_h', 0.0, ...
    'mu_theta', -pi/2, 'sigma_theta', pi/6);
models.lshape = struct('mu_h', 1.0, 'sigma_h', 0.30, ...
    'mu_theta', -pi/2, 'sigma_theta', pi/6);

%% Independent offline and validation samples
fprintf('Estimating offline load moments with independent seeds...\n');
[moments.column.Xi2, moments.column.Xi4] = estimate_load_moments( ...
    models.column, cfg.N_offline, cfg.batch_size, cfg.seed_offline_column);
[moments.lshape.Xi2, moments.lshape.Xi4] = estimate_load_moments( ...
    models.lshape, cfg.N_offline, cfg.batch_size, cfg.seed_offline_lshape);
[exact_moments.column.Xi2, exact_moments.column.Xi4] = ...
    analytical_load_moments(models.column);
[exact_moments.lshape.Xi2, exact_moments.lshape.Xi4] = ...
    analytical_load_moments(models.lshape);

fprintf('Generating independent direct Monte Carlo validation samples...\n');
xi_validation.column = generate_load_coefficients( ...
    models.column, cfg.N_validation, cfg.seed_validation_column);
xi_validation.lshape = generate_load_coefficients( ...
    models.lshape, cfg.N_validation, cfg.seed_validation_lshape);

%% Fixed-design response evaluation
n_designs = numel(designs);
summary = repmat(struct(), n_designs, 1);
histogram_data = repmat(struct(), n_designs, 1);

for id = 1:n_designs
    fprintf('\n[%d/%d] %s\n', id, n_designs, designs(id).label);
    S = load(designs(id).file);
    response = assemble_fixed_design_response(S, designs(id).geometry);

    Xi2 = moments.(designs(id).load_model).Xi2;
    Xi4 = moments.(designs(id).load_model).Xi4;
    [mu_mom, sigma_mom] = compliance_moments( ...
        Xi2, Xi4, response.C_basis);
    Xi2_exact = exact_moments.(designs(id).load_model).Xi2;
    Xi4_exact = exact_moments.(designs(id).load_model).Xi4;
    [mu_exact, sigma_exact] = compliance_moments( ...
        Xi2_exact, Xi4_exact, response.C_basis);

    Xi_val = xi_validation.(designs(id).load_model);
    compliance_samples = quadratic_compliance_samples( ...
        Xi_val, response.C_basis);
    mu_mc = mean(compliance_samples);
    sigma_mc = std(compliance_samples, 1);

    [mu_ci, sigma_ci] = batch_confidence_intervals( ...
        compliance_samples, cfg.num_batches_ci, cfg.tcrit95);

    ncheck = min(cfg.num_direct_fea_checks, size(Xi_val, 1));
    idx_check = round(linspace(1, size(Xi_val, 1), ncheck));
    fea_check = direct_fea_compliance_check( ...
        response, Xi_val(idx_check, :));

    summary(id).Design = string(designs(id).short_label);
    summary(id).LoadModel = string(designs(id).load_model);
    summary(id).ExactMomentMean = mu_exact;
    summary(id).OfflineMomentMean = mu_mom;
    summary(id).MonteCarloMean = mu_mc;
    summary(id).MeanRelErrorPercent = 100 * abs(mu_mom-mu_mc) / abs(mu_mc);
    summary(id).OfflineMeanErrorFromExactPercent = ...
        100 * abs(mu_mom-mu_exact) / abs(mu_exact);
    summary(id).MonteCarloMeanErrorFromExactPercent = ...
        100 * abs(mu_mc-mu_exact) / abs(mu_exact);
    summary(id).MeanCI95HalfWidth = mu_ci;
    summary(id).ExactMomentStd = sigma_exact;
    summary(id).OfflineMomentStd = sigma_mom;
    summary(id).MonteCarloStd = sigma_mc;
    summary(id).StdRelErrorPercent = 100 * abs(sigma_mom-sigma_mc) / abs(sigma_mc);
    summary(id).OfflineStdErrorFromExactPercent = ...
        100 * abs(sigma_mom-sigma_exact) / abs(sigma_exact);
    summary(id).MonteCarloStdErrorFromExactPercent = ...
        100 * abs(sigma_mc-sigma_exact) / abs(sigma_exact);
    summary(id).StdCI95HalfWidth = sigma_ci;
    summary(id).MaxFEAQuadraticRelDifference = fea_check;

    [counts, edges] = histcounts(compliance_samples, 80, ...
        'Normalization', 'pdf');
    histogram_data(id).counts = counts;
    histogram_data(id).edges = edges;
    histogram_data(id).mu_mom = mu_mom;
    histogram_data(id).sigma_mom = sigma_mom;
    histogram_data(id).mu_mc = mu_mc;
    histogram_data(id).sigma_mc = sigma_mc;

    fprintf('  Exact moments: mu = %.10g, sigma = %.10g\n', ...
        mu_exact, sigma_exact);
    fprintf('  Offline moments: mu = %.10g, sigma = %.10g\n', ...
        mu_mom, sigma_mom);
    fprintf('  Direct MC: mu = %.10g, sigma = %.10g\n', mu_mc, sigma_mc);
    fprintf('  Relative errors: mu = %.5f%%, sigma = %.5f%%\n', ...
        summary(id).MeanRelErrorPercent, summary(id).StdRelErrorPercent);
    fprintf('  Max direct-FEA/quadratic discrepancy = %.3e\n', fea_check);
end

summary_table = struct2table(summary);
writetable(summary_table, fullfile(output_dir, ...
    'compliance_statistics_validation.csv'));
save(fullfile(output_dir, 'compliance_statistics_validation.mat'), ...
    'cfg', 'designs', 'models', 'moments', 'exact_moments', 'summary_table', ...
    'histogram_data');

%% Publication-quality validation figure
colors = struct('hist', [0.72 0.78 0.84], ...
    'edge', [0.36 0.43 0.50], 'mean', [0.00 0.45 0.70], ...
    'std', [0.84 0.37 0.00], 'mc', [0.20 0.20 0.20]);

fig = figure('Color', 'w', 'Units', 'centimeters', ...
    'Position', [2 2 17.4 12.2]);
t = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', ...
    'Padding', 'compact');

for id = 1:n_designs
    ax = nexttile(t);
    h = histogram_data(id);
    centers = 0.5 * (h.edges(1:end-1) + h.edges(2:end));
    widths = diff(h.edges);
    bar(ax, centers, h.counts, 1.0, 'FaceColor', colors.hist, ...
        'EdgeColor', colors.edge, 'LineWidth', 0.35, ...
        'HandleVisibility', 'off');
    hold(ax, 'on');
    xline(ax, h.mu_mom, '-', 'Color', colors.mean, ...
        'LineWidth', 1.35, 'DisplayName', 'Moment mean');
    xline(ax, h.mu_mom-h.sigma_mom, '--', 'Color', colors.std, ...
        'LineWidth', 1.10, 'DisplayName', 'Moment mean $\pm$ std.');
    xline(ax, h.mu_mom+h.sigma_mom, '--', 'Color', colors.std, ...
        'LineWidth', 1.10, 'HandleVisibility', 'off');
    xline(ax, h.mu_mc, ':', 'Color', colors.mc, ...
        'LineWidth', 1.15, 'DisplayName', 'Direct MC mean');

    xlim(ax, [h.edges(1), h.edges(end)]);
    ylim_current = ylim(ax);
    if id == 1
        text_x = h.edges(1)+0.03*(h.edges(end)-h.edges(1));
        text_align = 'left';
    else
        text_x = h.edges(end)-0.03*(h.edges(end)-h.edges(1));
        text_align = 'right';
    end
    text(ax, text_x, 0.88*ylim_current(2), ...
        sprintf('$\\epsilon_\\mu=%.3f\\%%,\\ \\epsilon_\\sigma=%.3f\\%%$', ...
        summary(id).MeanRelErrorPercent, summary(id).StdRelErrorPercent), ...
        'Interpreter', 'latex', 'VerticalAlignment', 'top', ...
        'HorizontalAlignment', text_align, ...
        'FontName', 'Times New Roman', 'FontSize', 8.2);

    title(ax, designs(id).short_label, 'FontName', 'Times New Roman', ...
        'FontSize', 9.2, 'FontWeight', 'normal');
    xlabel(ax, 'Compliance', 'FontName', 'Times New Roman', 'FontSize', 9);
    ylabel(ax, 'Probability density', 'FontName', 'Times New Roman', ...
        'FontSize', 9);
    set(ax, 'FontName', 'Times New Roman', 'FontSize', 8.3, ...
        'LineWidth', 0.75, 'TickDir', 'in', 'Box', 'on');
    grid(ax, 'on');
    ax.GridAlpha = 0.12;
end

lgd = legend(t.Children(end), 'Location', 'northeast', ...
    'Interpreter', 'latex', 'FontName', 'Times New Roman', ...
    'FontSize', 7.7, 'Box', 'off');
lgd.ItemTokenSize = [13 8];

exportgraphics(fig, fullfile(output_dir, ...
    'compliance_statistics_validation.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(output_dir, ...
    'compliance_statistics_validation.png'), 'Resolution', 600);
close(fig);

fprintf('\nSaved validation outputs in:\n%s\n', output_dir);
disp(summary_table);

%% Local functions
function Xi = generate_load_coefficients(model, N, seed)
    rng(seed, 'twister');
    theta = model.mu_theta + model.sigma_theta * randn(N, 1);
    if model.sigma_h == 0
        h = model.mu_h;
    else
        h = model.mu_h + model.sigma_h * randn(N, 1);
    end
    Xi = [h .* cos(theta), h .* sin(theta)];
end

function [Xi2, Xi4] = estimate_load_moments(model, N, batch_size, seed)
    rng(seed, 'twister');
    sum2 = zeros(2, 2);
    sum4 = zeros(2, 2, 2, 2);
    n_done = 0;
    while n_done < N
        n_batch = min(batch_size, N-n_done);
        theta = model.mu_theta + model.sigma_theta * randn(n_batch, 1);
        if model.sigma_h == 0
            h = model.mu_h;
        else
            h = model.mu_h + model.sigma_h * randn(n_batch, 1);
        end
        Xi = [h .* cos(theta), h .* sin(theta)];
        sum2 = sum2 + Xi' * Xi;
        for i = 1:2
            for j = 1:2
                for k = 1:2
                    for l = 1:2
                        sum4(i,j,k,l) = sum4(i,j,k,l) + ...
                            sum(Xi(:,i).*Xi(:,j).*Xi(:,k).*Xi(:,l));
                    end
                end
            end
        end
        n_done = n_done + n_batch;
    end
    Xi2 = sum2 / N;
    Xi4 = sum4 / N;
end

function [Xi2, Xi4] = analytical_load_moments(model)
    Eh2 = model.mu_h^2 + model.sigma_h^2;
    Eh4 = model.mu_h^4 + 6*model.mu_h^2*model.sigma_h^2 ...
        + 3*model.sigma_h^4;
    moments2 = zeros(3,1);
    moments4 = zeros(5,1);
    for nx = 0:2
        ny = 2-nx;
        moments2(3-nx) = Eh2*trigonometric_moment( ...
            nx,ny,model.mu_theta,model.sigma_theta);
    end
    for nx = 0:4
        ny = 4-nx;
        moments4(5-nx) = Eh4*trigonometric_moment( ...
            nx,ny,model.mu_theta,model.sigma_theta);
    end
    Xi2 = [moments2(1) moments2(2); moments2(2) moments2(3)];
    Xi4 = zeros(2,2,2,2);
    for i=1:2
        for j=1:2
            for k=1:2
                for l=1:2
                    nx = sum([i j k l]==1);
                    Xi4(i,j,k,l) = moments4(5-nx);
                end
            end
        end
    end
end

function value = trigonometric_moment(a,b,mu,sigma)
    total = 0;
    for ir=0:a
        for is=0:b
            harmonic = a+b-2*(ir+is);
            coefficient = nchoosek(a,ir)*nchoosek(b,is)*(-1)^is;
            characteristic = exp(1i*harmonic*mu ...
                -0.5*harmonic^2*sigma^2);
            total = total+coefficient*characteristic;
        end
    end
    value = real(total/(2^(a+b)*(1i)^b));
end

function response = assemble_fixed_design_response(S, geometry)
    [D0, D_void] = init_material();
    K_basis = compute_K_basis();
    D_candidates = generate_candidates(D0, 2^S.m);
    penal_topo = 3.0;
    penal_rho = 1.0;

    switch geometry
        case 'column'
            [F_basis, freedofs, ~, Iar, ndof] = ...
                column_mesh(S.nelx, S.nely);
        case 'lshape'
            [F_basis, freedofs, ~, Iar, ndof] = ...
                lshape_mesh(S.nelx, S.nely);
        otherwise
            error('Unknown geometry: %s', geometry);
    end

    sK = compute_element_stiffness(S.x_phys, S.x_rhoi, S.x_theta, ...
        D_candidates, D_void, penal_topo, penal_rho, K_basis);
    K = sparse(Iar(:,1), Iar(:,2), sK, ndof, ndof);
    K = (K + K') / 2;
    K_free = K(freedofs, freedofs);
    U_basis = zeros(ndof, size(F_basis, 2));
    U_basis(freedofs, :) = K_free \ F_basis(freedofs, :);

    response.K_free = K_free;
    response.K = K;
    response.F_basis = F_basis;
    response.freedofs = freedofs;
    response.U_basis = U_basis;
    response.C_basis = U_basis' * F_basis;
end

function [mu_C, sigma_C] = compliance_moments(Xi2, Xi4, C_basis)
    n = size(C_basis, 1);
    mu_C = sum(Xi2 .* C_basis, 'all');
    var_C = 0.0;
    for i = 1:n
        for j = 1:n
            for k = 1:n
                for l = 1:n
                    covariance_term = Xi4(i,j,k,l) - Xi2(i,j)*Xi2(k,l);
                    var_C = var_C + covariance_term * ...
                        C_basis(i,j) * C_basis(k,l);
                end
            end
        end
    end
    sigma_C = sqrt(max(var_C, 0.0));
end

function C = quadratic_compliance_samples(Xi, C_basis)
    C = sum((Xi * C_basis) .* Xi, 2);
end

function [mu_ci, sigma_ci] = batch_confidence_intervals(C, n_batches, tcrit)
    n_per_batch = floor(numel(C) / n_batches);
    C = C(1:n_per_batch*n_batches);
    C = reshape(C, n_per_batch, n_batches);
    batch_mu = mean(C, 1);
    batch_sigma = std(C, 1, 1);
    mu_ci = tcrit * std(batch_mu, 0, 2) / sqrt(n_batches);
    sigma_ci = tcrit * std(batch_sigma, 0, 2) / sqrt(n_batches);
end

function max_rel = direct_fea_compliance_check(response, Xi)
    F_samples = response.F_basis * Xi';
    U_samples = zeros(size(F_samples));
    U_samples(response.freedofs, :) = response.K_free \ ...
        F_samples(response.freedofs, :);
    C_fea = sum(F_samples .* U_samples, 1)';
    C_quadratic = quadratic_compliance_samples(Xi, response.C_basis);
    rel = abs(C_fea-C_quadratic) ./ max(abs(C_fea), eps);
    max_rel = max(rel);
end

function [F_basis, freedofs, edofMat, Iar, ndof] = column_mesh(nelx, nely)
    ndof = 2 * (nelx+1) * (nely+1);
    nodenrs = reshape(1:(nelx+1)*(nely+1), nely+1, nelx+1);
    fixednodes = nodenrs(nely+1, :);
    fixeddofs = [2*fixednodes-1, 2*fixednodes];
    freedofs = setdiff(1:ndof, fixeddofs);
    load_node = nodenrs(1, round(nelx/2)+1);
    F_basis = sparse([2*load_node-1, 2*load_node], [1, 2], ...
        [1, 1], ndof, 2);
    [edofMat, Iar] = element_dof_data(nodenrs, nelx, nely);
end

function [F_basis, freedofs, edofMat, Iar, ndof] = lshape_mesh(nelx, nely)
    ndof = 2 * (nelx+1) * (nely+1);
    nodenrs = reshape(1:(nelx+1)*(nely+1), nely+1, nelx+1);
    fixednodes = nodenrs(1, 1:(nelx/2+1));
    fixeddofs = [2*fixednodes-1, 2*fixednodes];
    freedofs = setdiff(1:ndof, fixeddofs);
    load_node = nodenrs(round(0.75*nely)+1, nelx+1);
    F_basis = sparse([2*load_node-1, 2*load_node], [1, 2], ...
        [1, 1], ndof, 2);
    [edofMat, Iar] = element_dof_data(nodenrs, nelx, nely);
end

function [edofMat, Iar] = element_dof_data(nodenrs, nelx, nely)
    edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1, nelx*nely, 1);
    edofMat = repmat(edofVec, 1, 8) + ...
        repmat([0 1 2*nely+[2 3 0 1] -2 -1], nelx*nely, 1);
    iK = reshape(kron(edofMat, ones(8,1))', 64*nelx*nely, 1);
    jK = reshape(kron(edofMat, ones(1,8))', 64*nelx*nely, 1);
    Iar = [iK, jK];
end
