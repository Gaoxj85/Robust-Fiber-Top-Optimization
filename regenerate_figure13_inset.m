function regenerate_figure13_inset()
% Figure 13: full convergence history with an embedded late-stage inset.
% All curves use solid lines; marker shapes retain non-color identification.

root = fileparts(mfilename('fullpath'));
dataFile = fullfile(root,'..','Robust-Fiber-top-20260624', ...
    '结果图修改','柱','计算结果','Column_Sig30_Beta3_results.mat');
outFile = fullfile(root,'..','Robust_Fiber_Top_submitted', ...
    'Column_Sig30_Beta3_Conv.pdf');
s = load(dataFile);
n = min([s.iter,numel(s.c_history),numel(s.mu_history), ...
    numel(s.std_history),numel(s.vol_history)]);
k = (1:n).';
C = [0.000 0.447 0.698; 0.835 0.369 0.000; ...
     0.000 0.620 0.450; 0.494 0.184 0.556];
M = {'o','s','^','d'};

set(groot,'defaultAxesFontName','Times New Roman');
set(groot,'defaultTextFontName','Times New Roman');
f = figure('Color','w','Visible','off','Units','centimeters', ...
    'Position',[2 2 12.0 7.0]);

% Main axes: complete convergence history.
ax = axes(f,'Position',[0.13 0.18 0.76 0.73]); hold(ax,'on'); box(ax,'on');
yyaxis(ax,'left');
h(1)=plot(ax,k,s.c_history(1:n),'-','Color',C(1,:),'Marker',M{1}, ...
    'MarkerFaceColor','none','MarkerEdgeColor',C(1,:),'MarkerSize',5.2, ...
    'LineWidth',1.2,'MarkerIndices',1:5:n);
h(2)=plot(ax,k,s.mu_history(1:n),'-','Color',C(2,:),'Marker',M{2}, ...
    'MarkerFaceColor','none','MarkerEdgeColor',C(2,:),'MarkerSize',5.2, ...
    'LineWidth',1.2,'MarkerIndices',1:5:n);
h(3)=plot(ax,k,s.std_history(1:n),'-','Color',C(3,:),'Marker',M{3}, ...
    'MarkerFaceColor','none','MarkerEdgeColor',C(3,:),'MarkerSize',5.2, ...
    'LineWidth',1.2,'MarkerIndices',1:5:n);
xlabel(ax,'Iteration','FontSize',9.5); ylabel(ax,'Compliance measures','FontSize',9.5);
% Leave a small margin below zero so the near-zero curves/markers do not
% sit directly on the bottom axis.
ylim(ax,[-10 650]);
yyaxis(ax,'right');
h(4)=plot(ax,k,s.vol_history(1:n),'-','Color',C(4,:),'Marker',M{4}, ...
    'MarkerFaceColor','none','MarkerEdgeColor',C(4,:),'MarkerSize',5.2, ...
    'LineWidth',1.2,'MarkerIndices',1:5:n);
ylabel(ax,'Volume fraction','FontSize',9.5); ylim(ax,[0 1]);
styleAxes(ax,9); xlim(ax,[1 n]);
ax.YAxis(1).Color=[0.15 0.15 0.15]; ax.YAxis(2).Color=[0.15 0.15 0.15];

% One shared legend for both the main plot and inset.
legend(ax,h,{'$J$','$\mu_C$','$\sigma_C$','$V$'},'Interpreter','latex', ...
    'Location','northwest','Box','off','FontSize',8);

% Embedded late-stage inset. It deliberately uses the requested right-axis ticks.
% The figure width is 12 cm, so moving left by 1 cm changes the normalized
% horizontal position by 1/12.
in = axes(f,'Position',[0.52-1/12 0.48 0.33 0.35], ...
    'Color','w'); hold(in,'on'); box(in,'on');
late = k>=20;
yyaxis(in,'left');
plot(in,k(late),s.c_history(k(late)),'-','Color',C(1,:),'Marker',M{1}, ...
    'MarkerFaceColor','none','MarkerEdgeColor',C(1,:),'MarkerSize',4.0, ...
    'LineWidth',1.0,'MarkerIndices',1:4:sum(late));
plot(in,k(late),s.mu_history(k(late)),'-','Color',C(2,:),'Marker',M{2}, ...
    'MarkerFaceColor','none','MarkerEdgeColor',C(2,:),'MarkerSize',4.0, ...
    'LineWidth',1.0,'MarkerIndices',1:4:sum(late));
plot(in,k(late),s.std_history(k(late)),'-','Color',C(3,:),'Marker',M{3}, ...
    'MarkerFaceColor','none','MarkerEdgeColor',C(3,:),'MarkerSize',4.0, ...
    'LineWidth',1.0,'MarkerIndices',1:4:sum(late));
% The inset intentionally omits repeated axis titles; the main axes provide
% the shared labels, while the inset keeps the numerical tick information.
ylim(in,[0 38]); xlim(in,[20 n]);
yyaxis(in,'right');
plot(in,k(late),s.vol_history(k(late)),'-','Color',C(4,:),'Marker',M{4}, ...
    'MarkerFaceColor','none','MarkerEdgeColor',C(4,:),'MarkerSize',4.0, ...
    'LineWidth',1.0,'MarkerIndices',1:4:sum(late));
ylim(in,[0.29 0.31]);
yticks(in,[0.29 0.295 0.30 0.305 0.31]);
yticklabels(in,{'0.290','0.295','0.300','0.305','0.310'});
styleAxes(in,8); in.YAxis(1).Color=[0.15 0.15 0.15]; in.YAxis(2).Color=[0.15 0.15 0.15];

exportgraphics(f,outFile,'ContentType','vector');
close(f);
fprintf('Figure 13 inset regenerated: %s\n',outFile);
end

function styleAxes(ax,fontSize)
set(ax,'FontName','Times New Roman','FontSize',fontSize,'LineWidth',0.8, ...
    'Box','on','Layer','top','TickDir','in','XGrid','on','YGrid','on', ...
    'GridAlpha',0.12,'XMinorGrid','off','YMinorGrid','off');
end
