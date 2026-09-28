function regenerate_figure13()
% Regenerate the column convergence-history plot in the manuscript style.
% Data are read from the archived MATLAB result file; no values are altered.

root = fileparts(mfilename('fullpath'));
dataFile = fullfile(root,'..','Robust-Fiber-top-20260624', ...
    '结果图修改','柱','计算结果','Column_Sig30_Beta3_results.mat');
outFile = fullfile(root,'..','Robust_Fiber_Top_submitted', ...
    'Column_Sig30_Beta3_Conv.pdf');
s = load(dataFile);
n = min([s.iter, numel(s.c_history), numel(s.mu_history), ...
    numel(s.std_history), numel(s.vol_history)]);
k = (1:n).';

% Nature-compatible, color-blind-safe colors.
C = [0.000 0.447 0.698;   % blue: robust objective
     0.835 0.369 0.000;   % vermilion: mean compliance
     0.000 0.620 0.450;   % green: compliance standard deviation
     0.494 0.184 0.556];  % purple: volume fraction
M = {'o','s','^','d'};
L = {'-','--','-.',':'};

set(groot,'defaultAxesFontName','Times New Roman');
set(groot,'defaultTextFontName','Times New Roman');
f = figure('Color','w','Visible','off','Units','centimeters', ...
    'Position',[2 2 12.0 7.0]);
ax = axes(f,'Position',[0.14 0.18 0.75 0.73]); hold(ax,'on'); box(ax,'on');

yyaxis(ax,'left');
h1 = plot(ax,k,s.c_history(1:n),'LineStyle',L{1},'Color',C(1,:), ...
    'Marker',M{1},'MarkerFaceColor','none','MarkerEdgeColor',C(1,:), ...
    'MarkerSize',5.5,'LineWidth',1.25,'MarkerIndices',1:5:n);
h2 = plot(ax,k,s.mu_history(1:n),'LineStyle',L{2},'Color',C(2,:), ...
    'Marker',M{2},'MarkerFaceColor','none','MarkerEdgeColor',C(2,:), ...
    'MarkerSize',5.5,'LineWidth',1.25,'MarkerIndices',1:5:n);
h3 = plot(ax,k,s.std_history(1:n),'LineStyle',L{3},'Color',C(3,:), ...
    'Marker',M{3},'MarkerFaceColor','none','MarkerEdgeColor',C(3,:), ...
    'MarkerSize',5.5,'LineWidth',1.25,'MarkerIndices',1:5:n);
xlabel(ax,'Iteration','FontSize',9.5);
ylabel(ax,'Compliance measures','FontSize',9.5);
ylim(ax,[0 650]);

yyaxis(ax,'right');
h4 = plot(ax,k,s.vol_history(1:n),'LineStyle',L{4},'Color',C(4,:), ...
    'Marker',M{4},'MarkerFaceColor','none','MarkerEdgeColor',C(4,:), ...
    'MarkerSize',5.5,'LineWidth',1.25,'MarkerIndices',1:5:n);
ylabel(ax,'Volume fraction','FontSize',9.5);
ylim(ax,[0 0.6]);

set(ax,'FontName','Times New Roman','FontSize',9,'LineWidth',0.8, ...
    'Box','on','Layer','top','TickDir','in','XGrid','on','YGrid','on', ...
    'GridAlpha',0.12,'XMinorGrid','off','YMinorGrid','off');
% Keep both coordinate axes neutral black; color encodes the data series only.
ax.YAxis(1).Color = [0.15 0.15 0.15];
ax.YAxis(2).Color = [0.15 0.15 0.15];
xlim(ax,[0 n]);
legend(ax,[h1 h2 h3 h4],{'$J$','$\mu_C$','$\sigma_C$','$V$'}, ...
    'Interpreter','latex','Location','northeast','Box','off','FontSize',8);
exportgraphics(f,outFile,'ContentType','vector');
close(f);
fprintf('Figure 13 regenerated: %s\n',outFile);
end
