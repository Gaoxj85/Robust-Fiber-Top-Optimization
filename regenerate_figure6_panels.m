function regenerate_figure6_panels()
% REGENERATE_FIGURE6_PANELS
% Replot Figure 6 panels (a and b) with Nature-style low-saturation palette
% and clean hollow markers (circle, square, triangle) in both curves and legend.
%
% Panel (a): Direct response sampling (Moment-EVD, Direct FE MC, Basis-response MC)
% Panel (b): Basis-response sampling (Moment-EVD, Basis-response MC)

root = fileparts(mfilename('fullpath'));
outdir = fullfile(root, '..', 'Robust_Fiber_Top_submitted');
caseData = readtable(fullfile(root, 'Comment26_efficiency_paper_case', 'timings_summary.csv'));
largeData = readtable(fullfile(root, 'Comment26_efficiency_paper_large', 'timings_summary.csv'));

% Export vector PDFs for manuscript
plot_panel(caseData, [1 2 3], true, fullfile(outdir, 'computational_efficiency_a.pdf'));
plot_panel(largeData, [1 3], false, fullfile(outdir, 'computational_efficiency_b.pdf'));

% Also export high-resolution PNGs for quick preview and verification
plot_panel(caseData, [1 2 3], true, fullfile(outdir, 'computational_efficiency_a.png'));
plot_panel(largeData, [1 3], false, fullfile(outdir, 'computational_efficiency_b.png'));

fprintf('Figure 6 panels successfully generated in %s\n', outdir);
end

function plot_panel(T, methods, logY, filename)
names = {'Moment-EVD', 'Direct FE Monte Carlo', 'Basis-response Monte Carlo'};

% Nature-compatible, color-blind-safe palette (Wong/Nature-style):
% 1. blue (#0072B2): Moment-EVD
% 2. vermilion (#D55E00): Direct FE Monte Carlo
% 3. green (#009E73): Basis-response Monte Carlo
colors = [
    0.000, 0.447, 0.698;
    0.835, 0.369, 0.000;
    0.000, 0.620, 0.450
];

% Hollow markers: circle ('o'), square ('s'), triangle ('^')
markers = {'o', 's', '^'};
styles = {'-', '--', '-.'};
% Keep marker sizes comparable across the three methods.
msizes = [6.5, 6.5, 6.5];

fig = figure('Color', 'w', 'Visible', 'off', 'Units', 'centimeters', ...
    'Position', [2 2 9.0 7.0]);
ax = axes(fig, 'Position', [0.18 0.18 0.77 0.75]);
hold(ax, 'on');

% Step 1: Create dedicated legend handles to guarantee clean, hollow legend icons
h_leg = gobjects(length(methods), 1);
for k = 1:length(methods)
    j = methods(k);
    h_leg(k) = plot(ax, NaN, NaN, 'LineStyle', styles{j}, 'Color', colors(j,:), ...
        'Marker', markers{j}, 'MarkerFaceColor', 'none', 'MarkerEdgeColor', colors(j,:), ...
        'MarkerSize', 6.0, 'LineWidth', 1.25, 'DisplayName', names{j});
end

% Step 2: Plot curves without error bars and without horizontal offset
for k = 1:length(methods)
    j = methods(k);
    idx = strcmp(T.Study, 'samples') & strcmp(T.Method, names{j});
    x = T.Samples(idx);
    [x, order] = sort(x);
    y = T.TotalMedian(idx); y = y(order);
    
    plot(ax, x, y, 'LineStyle', styles{j}, 'Color', colors(j,:), ...
        'Marker', markers{j}, 'MarkerFaceColor', 'none', 'MarkerEdgeColor', colors(j,:), ...
        'MarkerSize', msizes(j), 'LineWidth', 1.25, 'HandleVisibility', 'off');
end

if logY
    y_scale = 'log';
else
    y_scale = 'linear';
end

set(ax, 'XScale', 'log', 'YScale', y_scale, ...
    'FontName', 'Times New Roman', 'FontSize', 9, 'LineWidth', 0.8, ...
    'Box', 'on', 'Layer', 'top', 'XGrid', 'on', 'YGrid', 'on', ...
    'GridAlpha', 0.12, 'XMinorGrid', 'off', 'YMinorGrid', 'off');
xlabel(ax, 'Response sample count', 'FontName', 'Times New Roman', 'FontSize', 9.5);
ylabel(ax, 'Online evaluation time (s)', 'FontName', 'Times New Roman', 'FontSize', 9.5);
legend(ax, h_leg, names(methods), 'Location', 'northwest', 'Box', 'off', ...
    'FontName', 'Times New Roman', 'FontSize', 8);

if logY
    xlim(ax, [80 12500]);
    ylim(ax, [0.28 14]);
else
    xlim(ax, [8e3 1.25e7]);
    ylim(ax, [0 0.68]);
end

if endsWith(filename, '.pdf')
    exportgraphics(fig, filename, 'ContentType', 'vector');
else
    exportgraphics(fig, filename, 'Resolution', 300);
end
close(fig);
end
