function regenerate_figure6_panels_v2()
% Regenerate Figure 6 with hollow markers and Nature-inspired colors.
root = fileparts(mfilename('fullpath'));
outdir = fullfile(fileparts(root), 'Robust_Fiber_Top_submitted');
small = readtable(fullfile(root,'Comment26_efficiency_paper_case','timings_summary.csv'));
large = readtable(fullfile(root,'Comment26_efficiency_paper_large','timings_summary.csv'));

% Nature-like palette: blue, vermilion, green.
C = [0.000 0.447 0.698; 0.835 0.369 0.000; 0.000 0.620 0.450];
M = {'o','s','^'}; L = {'-','--','-.'};

set(groot,'defaultAxesFontName','Times New Roman');
set(groot,'defaultTextFontName','Times New Roman');

f = figure('Color','w','Units','inches','Position',[1 1 4.8 3.15]);
ax = axes(f); hold(ax,'on'); box(ax,'on');
drawSeries(ax,small,1,C(1,:),M{1},L{1});
drawSeries(ax,small,2,C(2,:),M{2},L{2});
drawSeries(ax,small,3,C(3,:),M{3},L{3});
set(ax,'XScale','log','YScale','log','FontSize',9,'LineWidth',0.8,'TickDir','out');
xlabel(ax,'Number of samples','FontSize',10); ylabel(ax,'Computational time (s)','FontSize',10);
xlim(ax,[80 12500]); ylim(ax,[0.28 14]);
legend(ax,{'Moment-EVD','Direct FE Monte Carlo','Basis-response Monte Carlo'},'Location','northwest','Box','off','FontSize',8,'Interpreter','none');
exportgraphics(f,fullfile(outdir,'computational_efficiency_a.pdf'),'ContentType','vector'); close(f);

% Panel (b) intentionally contains exactly two curves.
f = figure('Color','w','Units','inches','Position',[1 1 4.8 3.15]);
ax = axes(f); hold(ax,'on'); box(ax,'on');
drawSeries(ax,large,1,C(1,:),M{1},L{1});
drawSeries(ax,large,3,C(3,:),M{3},L{3});
set(ax,'XScale','log','FontSize',9,'LineWidth',0.8,'TickDir','out');
xlabel(ax,'Number of samples','FontSize',10); ylabel(ax,'Computational time (s)','FontSize',10);
xlim(ax,[8e3 1.25e7]); ylim(ax,[0 0.68]);
legend(ax,{'Moment-EVD','Basis-response Monte Carlo'},'Location','northwest','Box','off','FontSize',8,'Interpreter','none');
exportgraphics(f,fullfile(outdir,'computational_efficiency_b.pdf'),'ContentType','vector'); close(f);
end

function drawSeries(ax,T,method,col,mkr,ls)
% The source tables are grouped by method; support a Method column if present.
names = T.Properties.VariableNames;
mi = find(strcmpi(names,'Method'),1);
if ~isempty(mi)
    S = T(strcmpi(string(T.(names{mi})),string(method)),:);
else
    n = height(T); k = max(1,floor(n/3));
    S = T((method-1)*k+1:min(method*k,n),:);
end
x = pick(T,S,{'NumSamples','Samples','nSamples','N','SampleCount'});
y = pick(T,S,{'MeanTime','Time','ElapsedTime','mean_time','ComputationalTime'});
e = pickOptional(T,S,{'StdTime','TimeStd','std_time','Error','Std'});
if isempty(e)
    h = errorbar(ax,x,y,'LineStyle',ls,'Color',col,'Marker',mkr,'MarkerSize',6.5,'LineWidth',1.35,'CapSize',7);
else
    h = errorbar(ax,x,y,e,'LineStyle',ls,'Color',col,'Marker',mkr,'MarkerSize',6.5,'LineWidth',1.35,'CapSize',7);
end
set(h,'MarkerFaceColor','none','MarkerEdgeColor',col);
end

function v = pick(T,S,cands)
v = pickOptional(T,S,cands);
if isempty(v), error('Required timing column not found.'); end
end

function v = pickOptional(T,S,cands)
v = [];
for i=1:numel(cands)
    j = find(strcmpi(T.Properties.VariableNames,cands{i}),1);
    if ~isempty(j), v = S.(T.Properties.VariableNames{j}); return; end
end
end
