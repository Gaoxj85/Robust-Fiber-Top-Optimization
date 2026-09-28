% Sampling-convergence study for the offline load-moment estimation
% -------------------------------------------------------------------------
% This script addresses Reviewer 1, Comment 1.3 and Reviewer 3, Comment 3.8.
% It evaluates the complete second- and fourth-order moment tensors for two
% analytically tractable load models used in the manuscript:
%   1) direction uncertainty at constant load magnitude;
%   2) independent magnitude and direction uncertainty.
%
% For each sample size, M independent Monte Carlo estimates are compared
% with the analytical tensors. The reported confidence intervals quantify
% the uncertainty in the mean relative tensor error across the M runs.
% Samples are nested within each run, but different runs are independent.

clear; clc; close all;

%% Study settings
rng(2026, 'twister');

sample_sizes = [1e3, 1e4, 1e5, 1e6, 1e7];
M = 20;
batch_size = 2e5;
t_crit_95 = 2.093024054; % Student-t quantile: t_(0.975,19)

cases(1) = struct( ...
    'name', 'Direction uncertainty', ...
    'short_name', 'Direction', ...
    'mu_h', 1.0, ...
    'sigma_h', 0.0, ...
    'mu_theta', -pi/2, ...
    'sigma_theta', pi/6);

cases(2) = struct( ...
    'name', 'Combined magnitude-direction uncertainty', ...
    'short_name', 'Combined', ...
    'mu_h', 1.0, ...
    'sigma_h', 0.30, ...
    'mu_theta', -pi/2, ...
    'sigma_theta', pi/6);

n_cases = numel(cases);
n_sizes = numel(sample_sizes);
err2 = zeros(n_cases, M, n_sizes);
err4 = zeros(n_cases, M, n_sizes);
est2 = zeros(n_cases, M, n_sizes, 2, 2);
est4 = zeros(n_cases, M, n_sizes, 2, 2, 2, 2);
exact2 = zeros(n_cases, 2, 2);
exact4 = zeros(n_cases, 2, 2, 2, 2);

fprintf('Offline load-moment sampling-convergence study\n');
fprintf('Sample sizes: %s\n', sprintf('%.0e ', sample_sizes));
fprintf('Independent repetitions per sample size: %d\n\n', M);

%% Repeated Monte Carlo estimates
for icase = 1:n_cases
    [exact2_case, exact4_case] = analytical_moment_tensors(cases(icase));
    exact2(icase, :, :) = exact2_case;
    exact4(icase, :, :, :, :) = exact4_case;

    fprintf('Case %d/%d: %s\n', icase, n_cases, cases(icase).name);
    for irun = 1:M
        [Xi2_all, Xi4_all] = nested_mc_moments( ...
            cases(icase), sample_sizes, batch_size);

        for iN = 1:n_sizes
            Xi2 = Xi2_all(:, :, iN);
            Xi4 = Xi4_all(:, :, :, :, iN);
            err2(icase, irun, iN) = ...
                norm(Xi2 - exact2_case, 'fro') / norm(exact2_case, 'fro');
            err4(icase, irun, iN) = ...
                norm(Xi4(:) - exact4_case(:)) / norm(exact4_case(:));
            est2(icase, irun, iN, :, :) = Xi2;
            est4(icase, irun, iN, :, :, :, :) = Xi4;
        end

        fprintf('  repetition %2d/%d completed\n', irun, M);
    end
    fprintf('\n');
end

%% Error statistics
mean_err2 = 100 * squeeze(mean(err2, 2));
mean_err4 = 100 * squeeze(mean(err4, 2));
ci_err2 = 100 * t_crit_95 * squeeze(std(err2, 0, 2)) / sqrt(M);
ci_err4 = 100 * t_crit_95 * squeeze(std(err4, 0, 2)) / sqrt(M);
rmse_err2 = 100 * squeeze(sqrt(mean(err2.^2, 2)));
rmse_err4 = 100 * squeeze(sqrt(mean(err4.^2, 2)));

slope2 = zeros(n_cases, 1);
slope4 = zeros(n_cases, 1);
for icase = 1:n_cases
    fit2 = polyfit(log10(sample_sizes), log10(mean_err2(icase, :)), 1);
    fit4 = polyfit(log10(sample_sizes), log10(mean_err4(icase, :)), 1);
    slope2(icase) = fit2(1);
    slope4(icase) = fit4(1);
end

%% Console summary
fprintf('==============================================================================================\n');
fprintf('Mean relative Frobenius error and 95%% confidence interval across %d independent runs\n', M);
fprintf('==============================================================================================\n');
for icase = 1:n_cases
    fprintf('%s\n', cases(icase).name);
    fprintf('%12s | %21s | %21s\n', 'N_MC', 'Xi_2 error (%)', 'Xi_4 error (%)');
    fprintf('-------------|-----------------------|-----------------------\n');
    for iN = 1:n_sizes
        fprintf('%12.0e | %8.5f +/- %-8.5f | %8.5f +/- %-8.5f\n', ...
            sample_sizes(iN), ...
            mean_err2(icase, iN), ci_err2(icase, iN), ...
            mean_err4(icase, iN), ci_err4(icase, iN));
    end
    fprintf('Empirical log-log slope: Xi_2 = %.3f, Xi_4 = %.3f\n\n', ...
        slope2(icase), slope4(icase));
end

%% Machine-readable outputs
script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir)
    script_dir = pwd;
end

case_column = strings(n_cases * n_sizes, 1);
N_column = zeros(n_cases * n_sizes, 1);
mean2_column = zeros(n_cases * n_sizes, 1);
ci2_column = zeros(n_cases * n_sizes, 1);
rmse2_column = zeros(n_cases * n_sizes, 1);
mean4_column = zeros(n_cases * n_sizes, 1);
ci4_column = zeros(n_cases * n_sizes, 1);
rmse4_column = zeros(n_cases * n_sizes, 1);

irow = 0;
for icase = 1:n_cases
    for iN = 1:n_sizes
        irow = irow + 1;
        case_column(irow) = cases(icase).short_name;
        N_column(irow) = sample_sizes(iN);
        mean2_column(irow) = mean_err2(icase, iN);
        ci2_column(irow) = ci_err2(icase, iN);
        rmse2_column(irow) = rmse_err2(icase, iN);
        mean4_column(irow) = mean_err4(icase, iN);
        ci4_column(irow) = ci_err4(icase, iN);
        rmse4_column(irow) = rmse_err4(icase, iN);
    end
end

summary_table = table(case_column, N_column, ...
    mean2_column, ci2_column, rmse2_column, ...
    mean4_column, ci4_column, rmse4_column, ...
    'VariableNames', {'LoadCase', 'N_MC', ...
    'MeanRelErrorXi2_percent', 'CI95Xi2_percent', 'RMSEXi2_percent', ...
    'MeanRelErrorXi4_percent', 'CI95Xi4_percent', 'RMSEXi4_percent'});

writetable(summary_table, fullfile(script_dir, ...
    'sampling_convergence_summary.csv'));
save(fullfile(script_dir, 'sampling_convergence_results.mat'), ...
    'cases', 'sample_sizes', 'M', 'exact2', 'exact4', 'est2', 'est4', ...
    'err2', 'err4', 'mean_err2', 'mean_err4', 'ci_err2', 'ci_err4', ...
    'rmse_err2', 'rmse_err4', 'slope2', 'slope4');

%% Publication-quality convergence panels
colors = [0.2314, 0.3294, 0.5451; ... % muted blue
          0.9020, 0.2941, 0.2078; ... % vermilion
          0.35,   0.35,   0.35];      % gray

for icase = 1:n_cases
    fig = figure('Color', 'w', 'Units', 'centimeters', ...
        'Position', [2, 2, 8.5, 6.2]);
    ax = axes(fig, 'Position', [0.15, 0.18, 0.81, 0.78]);
    ax.Toolbar.Visible = 'off';
    disableDefaultInteractivity(ax);
    hold(ax, 'on');

    errorbar(ax, sample_sizes, mean_err2(icase, :), ci_err2(icase, :), ...
        '-o', 'Color', colors(1, :), 'MarkerFaceColor', 'w', ...
        'MarkerSize', 4.5, 'LineWidth', 1.15, 'CapSize', 5, ...
        'DisplayName', '$\Xi_2$');
    errorbar(ax, sample_sizes, mean_err4(icase, :), ci_err4(icase, :), ...
        '-s', 'Color', colors(2, :), 'MarkerFaceColor', 'w', ...
        'MarkerSize', 4.5, 'LineWidth', 1.15, 'CapSize', 5, ...
        'DisplayName', '$\Xi_4$');

    reference = mean_err4(icase, 1) * ...
        (sample_sizes / sample_sizes(1)).^(-0.5);
    loglog(ax, sample_sizes, reference, '--', 'Color', colors(3, :), ...
        'LineWidth', 1.0, 'DisplayName', '$N_{\mathrm{MC}}^{-1/2}$');

    set(ax, 'XScale', 'log', 'YScale', 'log', ...
        'FontName', 'Times New Roman', 'FontSize', 8.5, ...
        'LineWidth', 0.75, 'TickDir', 'in', 'Box', 'on', ...
        'XMinorTick', 'on', 'YMinorTick', 'on');
    grid(ax, 'on');
    ax.GridAlpha = 0.16;
    ax.MinorGridAlpha = 0.08;
    xlim(ax, [sample_sizes(1), sample_sizes(end)]);
    xticks(ax, sample_sizes);
    xlabel(ax, 'Number of Monte Carlo samples, $N_{\mathrm{MC}}$', ...
        'FontName', 'Times New Roman', 'FontSize', 9, 'Interpreter', 'latex');

    ylabel(ax, 'Mean relative tensor error (%)', ...
        'FontName', 'Times New Roman', 'FontSize', 9);

    legend(ax, 'Location', 'southwest', 'FontName', 'Times New Roman', ...
        'FontSize', 7.5, 'Interpreter', 'latex', 'Box', 'off');

    panel_letter = char('a' + icase - 1);
    pdf_file = fullfile(script_dir, ...
        sprintf('sampling_convergence_%c.pdf', panel_letter));
    png_file = fullfile(script_dir, ...
        sprintf('sampling_convergence_%c.png', panel_letter));
    exportgraphics(fig, pdf_file, 'ContentType', 'vector');
    exportgraphics(fig, png_file, 'Resolution', 600);
    close(fig);
    fprintf('Saved panel:   %s\n', pdf_file);
end

fprintf('Saved summary: %s\n', fullfile(script_dir, ...
    'sampling_convergence_summary.csv'));

%% Local functions
function [Xi2_all, Xi4_all] = nested_mc_moments(load_case, sample_sizes, batch_size)
% Estimate all tensor components at nested sample-size checkpoints.

    n_sizes = numel(sample_sizes);
    Xi2_all = zeros(2, 2, n_sizes);
    Xi4_all = zeros(2, 2, 2, 2, n_sizes);

    sums2 = zeros(3, 1); % x^2, xy, y^2
    sums4 = zeros(5, 1); % x^4, x^3y, x^2y^2, xy^3, y^4
    n_accumulated = 0;

    for iN = 1:n_sizes
        n_target = sample_sizes(iN);
        while n_accumulated < n_target
            n_batch = min(batch_size, n_target - n_accumulated);

            theta = load_case.mu_theta + load_case.sigma_theta * ...
                randn(n_batch, 1);
            if load_case.sigma_h == 0
                h = load_case.mu_h;
            else
                h = load_case.mu_h + load_case.sigma_h * randn(n_batch, 1);
            end

            x = h .* cos(theta);
            y = h .* sin(theta);
            x2 = x .* x;
            y2 = y .* y;
            xy = x .* y;

            sums2 = sums2 + [sum(x2); sum(xy); sum(y2)];
            sums4 = sums4 + [sum(x2 .* x2); sum(x2 .* xy); ...
                sum(x2 .* y2); sum(xy .* y2); sum(y2 .* y2)];
            n_accumulated = n_accumulated + n_batch;
        end

        [Xi2_all(:, :, iN), Xi4_all(:, :, :, :, iN)] = ...
            moment_vectors_to_tensors(sums2 / n_target, sums4 / n_target);
    end
end

function [Xi2, Xi4] = analytical_moment_tensors(load_case)
% Analytical moments for h independent of theta, both normally distributed.

    Eh2 = load_case.mu_h^2 + load_case.sigma_h^2;
    Eh4 = load_case.mu_h^4 + 6 * load_case.mu_h^2 * ...
        load_case.sigma_h^2 + 3 * load_case.sigma_h^4;

    moments2 = zeros(3, 1);
    moments4 = zeros(5, 1);
    for ia = 0:2
        ib = 2 - ia;
        moments2(3 - ia) = Eh2 * trigonometric_moment( ...
            ia, ib, load_case.mu_theta, load_case.sigma_theta);
    end
    for ia = 0:4
        ib = 4 - ia;
        moments4(5 - ia) = Eh4 * trigonometric_moment( ...
            ia, ib, load_case.mu_theta, load_case.sigma_theta);
    end

    [Xi2, Xi4] = moment_vectors_to_tensors(moments2, moments4);
end

function value = trigonometric_moment(a, b, mu, sigma)
% E[cos(theta)^a sin(theta)^b] for theta ~ N(mu,sigma^2).

    total = 0;
    for ir = 0:a
        for is = 0:b
            harmonic = a + b - 2 * (ir + is);
            coefficient = nchoosek(a, ir) * nchoosek(b, is) * (-1)^is;
            characteristic = exp(1i * harmonic * mu ...
                - 0.5 * harmonic^2 * sigma^2);
            total = total + coefficient * characteristic;
        end
    end
    value = real(total / (2^(a + b) * (1i)^b));
end

function [Xi2, Xi4] = moment_vectors_to_tensors(moments2, moments4)
% Expand the unique monomial moments into the complete symmetric tensors.

    Xi2 = [moments2(1), moments2(2); ...
           moments2(2), moments2(3)];

    Xi4 = zeros(2, 2, 2, 2);
    for i = 1:2
        for j = 1:2
            for k = 1:2
                for l = 1:2
                    n_x = sum([i, j, k, l] == 1);
                    Xi4(i, j, k, l) = moments4(5 - n_x);
                end
            end
        end
    end
end
