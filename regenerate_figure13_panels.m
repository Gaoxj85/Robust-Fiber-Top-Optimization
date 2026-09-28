function regenerate_figure13_panels()
% Publication-quality two-panel convergence history for Figure 13.
% (a) full optimization history; (b) enlarged late-stage history.

root = fileparts(mfilename('fullpath'));
dataFile = fullfile(root,'..','Robust-Fiber-top-20260624', ...
    '结果图修改','柱','计算结果','Column_Sig30_Beta3_results.mat');
outdir = fullfile(root,'..','Robust_Fiber_Top_submitted');
s = load(dataFile);
n = min([s.iter, numel(s.c_history), numel(s.mu_history), ...
    numel(s.std_history), numel(s.vol_history)]);
k = (1:n).';

C = [0.000 0.447 0.698; 0.835 0.369 0.000; ...
     0.000 0.620 0.450; 0.494 0.184 0.556];
M = {'o','s','^','d'}; L = {'-','--','-.',':'};
set(groot,'defaultAxesFontName','Times New Roman');
set(groot,'defaultTextFontName','Times New Roman');

drawPanel(k,s,n,C,M,L,[1 n], [0 650], [0 0.6], ...
    fullfile(outdir,'Column_Sig30_Beta3_Conv_a.pdf'), ...
    'full');

late = k >= 20;
drawPanel(k(late),s,n,C,M,L,[20 n], [0 38], [0.285 0.305], ...
    fullfile(outdir,'Column_Sig30_Beta3_Conv_b.pdf'), ...
    'late');
fprintf('Figure 13 panels regenerated in %s\n',outdir);
end

function drawPanel(k,s,n,C,M,L,xlimv,ylimL,ylimR,outFile,mode)
f = figure('Color','w','Visible','off','Units','centimeters', ...
    'Position',[2 2 9.0 7.0]);
ax = axes(f,'Position',[0.16 0.18 0.78 0.73]); hold(ax,'on'); box(ax,'on');
yyaxis(ax,'left');
h(1) = plot(ax,k,s.c_history(k),'Color',C(1,:),'LineStyle',L{1}, ...
    'Marker',M{1},'MarkerFaceColor','none','MarkerEdgeColor',C(1,:), ...
    'MarkerSize',5.3,'LineWidth',1.2,'MarkerIndices',markerIdx(numel(k),mode));
h(2) = plot(ax,k,s.mu_history(k),'Color',C(2,:),'LineStyle',L{2}, ...
    'Marker',M{2},'MarkerFaceColor','none','MarkerEdgeColor',C(2,:), ...
    'MarkerSize',5.3,'LineWidth',1.2,'MarkerIndices',markerIdx(numel(k),mode));
h(3) = plot(ax,k,s.std_history(k),'Color',C(3,:),'LineStyle',L{3}, ...
    'Marker',M{3},'MarkerFaceColor','none','MarkerEdgeColor',C(3,:), ...
    'MarkerSize',5.3,'LineWidth',1.2,'MarkerIndices',markerIdx(numel(k),mode));
xlabel(ax,'Iteration','FontSize',9.5);
ylabel(ax,'Compliance measures','FontSize',9.5);
ylim(ax,ylimL);
yyaxis(ax,'right');
h(4) = plot(ax,k,s.vol_history(k),'Color',C(4,:),'LineStyle',L{4}, ...
    'Marker',M{4},'MarkerFaceColor','none','MarkerEdgeColor',C(4,:), ...
    'MarkerSize',5.3,'LineWidth',1.2,'MarkerIndices',markerIdx(numel(k),mode));
ylabel(ax,'Volume fraction','FontSize',9.5);
ylim(ax,ylimR);
set(ax,'FontName','Times New Roman','FontSize',9,'LineWidth',0.8, ...
    'Box','on','Layer','top','TickDir','in','XGrid','on','YGrid','on', ...
    'GridAlpha',0.12,'XMinorGrid','off','YMinorGrid','off');
ax.YAxis(1).Color=[0.15 0.15 0.15];
ax.YAxis(2).Color=[0.15 0.15 0.15];
xlim(ax,xlimv);
legend(ax,h,{'$J$','$\mu_C$','$\sigma_C$','$V$'},'Interpreter','latex', ...
    'Location','northeast','Box','off','FontSize',7.5);
exportgraphics(f,outFile,'ContentType','vector');
close(f);
end

function idx = markerIdx(n,mode)
if strcmp(mode,'full')
    idx = 1:5:n;
else
    idx = 1:4:n;
end
end
