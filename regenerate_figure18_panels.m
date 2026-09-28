function regenerate_figure18_panels()
% Regenerate Figure 18 as two title-free vector PDFs.
% The subfigure labels/titles are supplied by manuscript.tex.

root = fileparts(mfilename('fullpath'));
outdir = fullfile(root, '..', 'Robust_Fiber_Top_submitted');
dataFile = fullfile(root, 'MixedLoad_extension_refined_200x100', ...
    'basis_dimension_timing.csv');
T = readtable(dataFile);

% Nature-compatible, color-blind-safe palette (blue, vermilion, green).
C = [0.000 0.447 0.698; 0.835 0.369 0.000; 0.000 0.620 0.450];
set(groot,'defaultAxesFontName','Times New Roman');
set(groot,'defaultTextFontName','Times New Roman');

% Panel (a): online-kernel decomposition.
f = figure('Color','w','Visible','off','Units','centimeters', ...
    'Position',[2 2 9.0 7.0]);
ax = axes(f,'Position',[0.18 0.18 0.77 0.75]); hold(ax,'on'); box(ax,'on');
Y = [T.SolveMedianSeconds,T.StatisticsMedianSeconds,T.SensitivityMedianSeconds];
hbar = bar(ax,T.Nf,Y,'stacked','LineWidth',0.5);
for k = 1:3
    hbar(k).FaceColor = C(k,:);
    hbar(k).EdgeColor = C(k,:);
end
% Online IQRs are small relative to the median heights and are reported
% quantitatively in the manuscript caption. Whiskers and per-bar numbers
% would be illegible at final print size, so panel (a) shows medians only.
xlabel(ax,'Load-basis dimension, $N_f$','Interpreter','latex','FontSize',9.5);
ylabel(ax,'Median online kernel time (s)','FontSize',9.5);
legend(ax,hbar(:), ...
    {'factorization and solves','statistics and eigendecomposition', ...
     'sensitivities'}, ...
    'Location','northwest','FontSize',7.5,'Box','off');
styleAxes(ax,T.Nf);
xlim(ax,[0.5 max(T.Nf)+0.5]); ylim(ax,[0 7.2]);
exportgraphics(f,fullfile(outdir,'basis_dimension_scaling_a.pdf'),'ContentType','vector');
close(f);

% Panel (b): offline moment-construction time.
f = figure('Color','w','Visible','off','Units','centimeters', ...
    'Position',[2 2 9.0 7.0]);
ax = axes(f,'Position',[0.18 0.18 0.77 0.75]); hold(ax,'on'); box(ax,'on');
errorbar(ax,T.Nf,T.OfflineMedianSeconds, ...
    T.OfflineMedianSeconds-T.OfflineQ1Seconds, ...
    T.OfflineQ3Seconds-T.OfflineMedianSeconds, ...
    '-o','Color',C(1,:),'MarkerEdgeColor',[0.000 0.31 0.49], ...
    'MarkerFaceColor',C(1,:),'MarkerSize',5.5,'LineWidth',1.25,'CapSize',5);
xlabel(ax,'Load-basis dimension, $N_f$','Interpreter','latex','FontSize',9.5);
ylabel(ax,'Median offline moment time (s)','FontSize',9.5);
styleAxes(ax,T.Nf);
xlim(ax,[0.5 max(T.Nf)+0.5]); ylim(ax,[0 2.7]);
exportgraphics(f,fullfile(outdir,'basis_dimension_scaling_b.pdf'),'ContentType','vector');
close(f);
fprintf('Figure 18 panels successfully generated in %s\n',outdir);
end

function styleAxes(ax,xvals)
set(ax,'FontName','Times New Roman','FontSize',9,'LineWidth',0.8, ...
    'XTick',xvals,'XLim',[0.5 max(xvals)+0.5], ...
    'Box','on','Layer','top','TickDir','in','XGrid','on','YGrid','on', ...
    'GridAlpha',0.12,'XMinorGrid','off','YMinorGrid','off');
end
