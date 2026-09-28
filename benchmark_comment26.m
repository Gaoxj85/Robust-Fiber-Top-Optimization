function results = benchmark_comment26(mode)
% Matched objective-and-gradient timing; no manuscript files are modified.
% All methods reuse one Cholesky factorization at a frozen design. The direct
% FE baseline uses batched right-hand sides and cached constitutive derivatives.
% Timing excludes MMA, plotting and file I/O. It is NOT optimization-to-convergence.
if nargin == 0, mode = 'full'; end
root = fileparts(mfilename('fullpath'));
addpath(root);
if strcmp(mode,'replot')
    kinds={'full','large_sample','paper_case','paper_large'};
    for i=1:numel(kinds)
        folder=fullfile(root,['Comment26_efficiency_' kinds{i}]);
        if exist(fullfile(folder,'benchmark_results.mat'),'file')
            data=load(fullfile(folder,'benchmark_results.mat'));
            plot_results(data.S,data.O,data.cfg,folder);
        end
    end
    paper=fullfile(root,'Comment26_efficiency_paper_case','benchmark_results.mat');
    large=fullfile(root,'Comment26_efficiency_paper_large','benchmark_results.mat');
    if exist(paper,'file') && exist(large,'file')
        P=load(paper,'S'); L=load(large,'S');
        plot_publication_comparison(P.S,L.S,fullfile(root,'Comment26_efficiency_paper_case'));
    end
    results=[]; return;
end
outdir = fullfile(root, ['Comment26_efficiency_' mode]);
if ~exist(outdir,'dir'), mkdir(outdir); end
cfg.repeats = 5; cfg.batch = 100; cfg.alpha = 1.3;
cfg.seed = 260913; cfg.offlineN = 1e7;
cfg.sampleN = [100 1000 10000]; cfg.mesh = [60 30];
cfg.meshes = [30 15;60 30;100 50]; cfg.nf = [2 4 8];
if strcmp(mode,'smoke')
    cfg.repeats = 2; cfg.offlineN = 1000;
    cfg.sampleN = [20 100]; cfg.mesh = [12 6];
    cfg.meshes = [12 6;16 8]; cfg.nf = [2 4];
end
if strcmp(mode,'large_sample')
    cfg.sampleN=[1e4 1e5 1e6 1e7]; cfg.nf=4;
end
if strcmp(mode,'paper_case')
    cfg.sampleN=[100 1000 10000]; cfg.mesh=[100 50];
    cfg.meshes=[100 50]; cfg.nf=4;
end
if strcmp(mode,'paper_large')
    cfg.sampleN=[1e4 1e5 1e6 1e7]; cfg.mesh=[100 50];
    cfg.meshes=[100 50]; cfg.nf=4;
end
meta.matlab = version; meta.computer = computer;
meta.created = char(datetime('now')); meta.threads = maxNumCompThreads;
[~,meta.cpu] = system('powershell -NoProfile -Command "(Get-CimInstance Win32_Processor).Name"');
save(fullfile(outdir,'configuration.mat'),'cfg','meta');
rows = struct([]); checks = struct([]); offline = struct([]);

% Independent one-off preprocessing measurements, including RNG and moments.
for nf = cfg.nf
    [mu,L] = load_model(nf);
    offline_moments(mu,L,1000,cfg.seed); % warm up
    for rep=1:cfg.repeats
        t=tic; offline_moments(mu,L,cfg.offlineN,cfg.seed+rep);
        item=struct('Nf',nf,'Samples',cfg.offlineN,'Repeat',rep,'Seconds',toc(t));
        offline=append_row(offline,item);
        fprintf('Offline nf=%d repeat=%d: %.3f s\n',nf,rep,offline(end).Seconds);
    end
    writetable(struct2table(offline),fullfile(outdir,'offline_raw.csv'));
end

jobs = struct([]);
for n=cfg.sampleN
    jobs=append_row(jobs,struct('Study','samples','nx',cfg.mesh(1),'ny',cfg.mesh(2), ...
        'nf',4,'ns',n));
end
for nf=cfg.nf
    jobs=append_row(jobs,struct('Study','basis','nx',cfg.mesh(1),'ny',cfg.mesh(2), ...
        'nf',nf,'ns',cfg.sampleN(min(2,end))));
end
for k=1:size(cfg.meshes,1)
    jobs=append_row(jobs,struct('Study','mesh','nx',cfg.meshes(k,1),'ny',cfg.meshes(k,2), ...
        'nf',4,'ns',cfg.sampleN(min(2,end))));
end
if strcmp(mode,'smoke')
    for k=1:numel(jobs), jobs(k).nf=min(jobs(k).nf,4); end
end
if strcmp(mode,'large_sample') || strcmp(mode,'paper_case') || strcmp(mode,'paper_large')
    jobs=jobs(strcmp({jobs.Study},'samples'));
end
names = {'Moment-EVD','Direct FE Monte Carlo','Basis-response Monte Carlo'};
for k=1:numel(jobs)
    j=jobs(k); p=problem(j.nx,j.ny,j.nf); [mu,L]=load_model(j.nf);
    rng(cfg.seed+j.nf,'twister'); X=mu+L*randn(j.nf,j.ns);
    t=tic; moments=sample_moments(X); reductionTime=toc(t);
    a=assemble(p); validate_cache(p,a);
    ref=evaluate(a,p,X,moments,cfg,1);
    methods=1:3;
    if strcmp(mode,'large_sample') || strcmp(mode,'paper_large'), methods=[1 3]; end
    for method=methods
        z=evaluate(a,p,X,moments,cfg,method); % JIT warmup and matching test
        err=norm(z.gradient-ref.gradient)/max(norm(ref.gradient),eps);
        item=struct('Study',j.Study,'Nel',j.nx*j.ny,'Nf',j.nf, ...
            'Samples',j.ns,'Method',names{method},'ObjectiveError', ...
            abs(z.J-ref.J)/abs(ref.J),'GradientError',err);
        checks=append_row(checks,item);
        assert(err<1e-7 && checks(end).ObjectiveError<1e-9, ...
            'Matched-sample comparison failed.');
    end
    % Each repetition rebuilds/factorizes the state. Method order rotates.
    for rep=1:cfg.repeats
        a=assemble(p);
        order=circshift(methods,[0 mod(rep-1,numel(methods))]);
        for method=order
            z=evaluate(a,p,X,moments,cfg,method);
            item=struct('Study',j.Study,'Nelx',j.nx,'Nely',j.ny, ...
                'Nel',j.nx*j.ny,'FreeDofs',numel(p.free),'Nf',j.nf, ...
                'Samples',j.ns,'Repeat',rep,'Method',names{method}, ...
                'AssemblyAndCache',a.buildSeconds,'Factorization',a.factorSeconds, ...
                'Solve',z.solveSeconds,'Statistics',z.statSeconds, ...
                'Gradient',z.gradientSeconds,'Kernel',z.seconds, ...
                'Total',a.buildSeconds+a.factorSeconds+z.seconds, ...
                'MomentReduction',reductionTime,'J',z.J);
            rows=append_row(rows,item);
            fprintf('%s %dx%d nf=%d N=%d rep=%d %s total=%.4f s\n', ...
                j.Study,j.nx,j.ny,j.nf,j.ns,rep,names{method},rows(end).Total);
        end
        writetable(struct2table(rows),fullfile(outdir,'timings_raw.csv'));
    end
    writetable(struct2table(checks),fullfile(outdir,'agreement.csv'));
end
results=struct2table(rows); O=struct2table(offline);
S=summarize(results); writetable(S,fullfile(outdir,'timings_summary.csv'));
save(fullfile(outdir,'benchmark_results.mat'),'cfg','meta','results','checks','O','S');
plot_results(S,O,cfg,outdir);
fprintf('Completed: %s\n',outdir);
end

function a=append_row(a,b)
if isempty(a), a=b; else, a(end+1)=b; end
end

function p=problem(nx,ny,nf)
p.nx=nx; p.ny=ny; p.nf=nf; p.ne=nx*ny; p.nd=2*(nx+1)*(ny+1);
n=reshape(1:(nx+1)*(ny+1),ny+1,nx+1);
v=reshape(2*n(1:end-1,1:end-1)+1,[],1);
p.edof=v+[0 1 2*ny+[2 3 0 1] -2 -1];
p.iK=reshape(kron(p.edof,ones(8,1))',[],1);
p.jK=reshape(kron(p.edof,ones(1,8))',[],1);
p.free=setdiff(1:p.nd,[2*n(:,1)-1;2*n(:,1)]);
nodes=[n(1,end) n(end,end) n(1,round(nx/2)+1) n(end,round(nx/2)+1)];
nodes=nodes(1:nf/2); dofs=reshape([2*nodes-1;2*nodes],[],1);
p.F=sparse(dofs,1:nf,ones(nf,1),p.nd,nf);
assert(rank(full(p.F'*p.F))==nf,'Load bases must be independent.');
[p.D0,p.Dvoid]=init_material(); p.Kb=compute_K_basis();
p.candidates=generate_candidates(p.D0,4);
[p.H,p.Hs]=prepare_filter(nx,ny,2.2);
[x,y]=meshgrid(linspace(0,1,nx),linspace(0,1,ny));
p.topo=.48+.16*sin(2*pi*x).*cos(pi*y)+.04*cos(3*pi*y);
p.rhoi=cat(3,.44+.14*cos(1.5*pi*x).*sin(pi*y), ...
    .56+.13*sin(pi*x).*cos(1.5*pi*y));
p.theta=(pi/8)*(.55*sin(1.5*pi*x).*sin(pi*y)+.12*cos(2*pi*y));
end

function [mu,L]=load_model(n)
mu=repmat([.12;1;-.08;-.88],ceil(n/4),1); mu=mu(1:n);
s=repmat([.08;.13;.06;.11],ceil(n/4),1); s=s(1:n);
R=toeplitz(.35.^(0:n-1)); L=chol((s*s').*R,'lower');
end

function M=sample_moments(X)
n=size(X,1); N=size(X,2); s=zeros(n*n,1); t=zeros(n*n);
for first=1:20000:N
    Y=X(:,first:min(N,first+19999)); b=size(Y,2);
    Z=reshape(reshape(Y,n,1,b).*reshape(Y,1,n,b),n*n,b);
    s=s+sum(Z,2); t=t+Z*Z';
end
M.second=s/N; M.fourth=t/N;
end

function M=offline_moments(mu,L,N,seed)
rng(seed,'twister'); n=numel(mu); s=zeros(n*n,1); t=zeros(n*n);
for first=1:20000:N
    b=min(20000,N-first+1); X=mu+L*randn(n,b);
    Z=reshape(reshape(X,n,1,b).*reshape(X,1,n,b),n*n,b);
    s=s+sum(Z,2); t=t+Z*Z';
end
M.second=s/N; M.fourth=t/N;
end

function a=assemble(p)
t=tic;
[a.tilde,a.phys]=filter_variables(p.topo,p.H,p.Hs,2,.5);
sK=compute_element_stiffness(a.phys,p.rhoi,p.theta,p.candidates,p.Dvoid,3,1,p.Kb);
K=sparse(p.iK,p.jK,sK,p.nd,p.nd); K=(K+K')/2;
a.dK=derivative_cache(p,a.phys);
Kf=K(p.free,p.free); a.buildSeconds=toc(t);
t=tic; a.factor=decomposition(Kf,'chol'); a.factorSeconds=toc(t);
end

function D=derivative_cache(p,phys)
D=zeros(8,8,p.ne,4);
makeK=@(A) A(1,1)*p.Kb(:,:,1)+A(2,2)*p.Kb(:,:,2)+A(3,3)*p.Kb(:,:,3) ...
    +A(1,2)*p.Kb(:,:,4)+A(1,3)*p.Kb(:,:,5)+A(2,3)*p.Kb(:,:,6);
Kv=makeK(p.Dvoid); r=reshape(p.rhoi,p.ne,2);
for e=1:p.ne
    Dn=zeros(3); dDn=zeros(3,3,2);
    for k=1:4
        bits=dec2bin(k-1,2); f=r(e,:); df=ones(1,2);
        for v=1:2
            if bits(v)=='0', f(v)=1-f(v); df(v)=-1; end
        end
        Dn=Dn+prod(f)*p.candidates{k};
        dDn(:,:,1)=dDn(:,:,1)+df(1)*f(2)*p.candidates{k};
        dDn(:,:,2)=dDn(:,:,2)+df(2)*f(1)*p.candidates{k};
    end
    th=p.theta(e); c=cos(th); s=sin(th);
    T=[c*c s*s .5*sin(2*th);s*s c*c -.5*sin(2*th);-sin(2*th) sin(2*th) cos(2*th)];
    dT=[-sin(2*th) sin(2*th) cos(2*th);sin(2*th) -sin(2*th) -cos(2*th); ...
        -2*cos(2*th) 2*cos(2*th) -2*sin(2*th)];
    rho=phys(e);
    D(:,:,e,1)=3*rho^2*(makeK(T'*Dn*T)-Kv);
    D(:,:,e,2)=rho^3*makeK(T'*dDn(:,:,1)*T);
    D(:,:,e,3)=rho^3*makeK(T'*dDn(:,:,2)*T);
    D(:,:,e,4)=rho^3*makeK(dT'*Dn*T+T'*Dn*dT);
end
end

function G=energies(U,p,a)
b=size(U,2); E=reshape(U(p.edof',:),8,p.ne,b); E=permute(E,[1 3 2]);
G=zeros(p.ne*4,b);
for v=1:4
    val=-sum(E.*pagemtimes(a.dK(:,:,:,v),E),1);
    G((v-1)*p.ne+(1:p.ne),:)=reshape(permute(val,[3 2 1]),p.ne,b);
end
end

function validate_cache(p,a)
U=zeros(p.nd,1); U(p.free)=a.factor\full(p.F(p.free,1));
G=energies(U,p,a);
[g0,gi,gt]=compute_sensitivities(a.phys,p.rhoi,p.theta,U,p.edof,p.candidates,p.Dvoid,3,1,p.Kb);
g=[g0(:);gi(:);gt(:)]; assert(norm(g-G)/max(norm(g),eps)<1e-11, ...
    'Derivative cache differs from original production implementation.');
end

function out=evaluate(a,p,X,M,cfg,method)
alltime=tic; st=0; gt=0; sol=0; N=size(X,2);
if method==2
    g0=zeros(4*p.ne,1); g1=g0; sumc=0; sumc2=0;
    for first=1:cfg.batch:N
        ix=first:min(N,first+cfg.batch-1); t=tic;
        F=p.F*X(:,ix); U=zeros(p.nd,numel(ix));
        U(p.free,:)=a.factor\full(F(p.free,:)); sol=sol+toc(t);
        t=tic; c=sum(F.*U,1); sumc=sumc+sum(c); sumc2=sumc2+sum(c.^2); st=st+toc(t);
        t=tic; G=energies(U,p,a); g0=g0+sum(G,2); g1=g1+G*c'; gt=gt+toc(t);
    end
    t=tic; mu=sumc/N; sig=sqrt(max(sumc2/N-mu^2,0));
    g=g0/N+cfg.alpha/sig*(g1/N-mu*g0/N); st=st+toc(t);
else
    t=tic; Ub=zeros(p.nd,p.nf); Ub(p.free,:)=a.factor\full(p.F(p.free,:)); sol=toc(t);
    t=tic; C=Ub'*p.F; C=(C+C')/2;
    if method==1
        mu=M.second'*C(:); V=M.fourth-M.second*M.second';
        sig=sqrt(max(C(:)'*V*C(:),0));
        W=reshape(M.second+cfg.alpha/sig*(V*C(:)),p.nf,p.nf);
    else
        c=sum(X.*(C*X),1); mu=mean(c); sig=sqrt(mean((c-mu).^2));
        w=(1+cfg.alpha/sig*(c-mu))/N; W=(X.*w)*X';
    end
    W=(W+W')/2; st=toc(t);
    t=tic; [Q,L]=eig(W); Ueq=Ub*Q;
    g=energies(Ueq,p,a)*diag(L); gt=toc(t);
end
t=tic; g(1:p.ne)=reshape(filter_sensitivities(reshape(g(1:p.ne),p.ny,p.nx), ...
    a.tilde,p.H,p.Hs,2,.5),[],1); gt=gt+toc(t);
out=struct('J',mu+cfg.alpha*sig,'mu',mu,'sigma',sig,'gradient',g, ...
    'seconds',toc(alltime),'solveSeconds',sol,'statSeconds',st,'gradientSeconds',gt);
end

function S=summarize(T)
keys=unique(T(:,{'Study','Nelx','Nely','Nel','FreeDofs','Nf','Samples','Method'}),'rows','stable');
S=keys;
for i=1:height(keys)
    mask=strcmp(T.Study,keys.Study{i}) & T.Nel==keys.Nel(i) & T.Nf==keys.Nf(i) ...
        & T.Samples==keys.Samples(i) & strcmp(T.Method,keys.Method{i});
    for f={'Total','Kernel','AssemblyAndCache','Factorization','Solve','Statistics','Gradient'}
        name=f{1}; vals=T.(name)(mask);
        S.([name 'Median'])(i)=median(vals);
        S.([name 'Min'])(i)=min(vals); S.([name 'Max'])(i)=max(vals);
    end
end
end

function plot_results(S,O,cfg,outdir)
colors=[0 .45 .70;.84 .37 0;0 .62 .45]; markers={'o','s','^'};
names={'Moment-EVD','Direct FE Monte Carlo','Basis-response Monte Carlo'};
studies={'samples','basis','mesh'}; fields={'Samples','Nf','Nel'};
labels={'Response sample count','Number of load basis vectors','Number of elements'};
for k=1:3
    if ~any(strcmp(S.Study,studies{k})), continue; end
    fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 12 9]);
    ax=axes(fig,'Position',[.16 .17 .80 .79]); hold(ax,'on');
    for method=1:3
        idx=strcmp(S.Study,studies{k}) & strcmp(S.Method,names{method});
        if ~any(idx), continue; end
        x=S.(fields{k})(idx); y=S.TotalMedian(idx);
        errorbar(ax,x,y,y-S.TotalMin(idx),S.TotalMax(idx)-y, ...
            ['-' markers{method}],'Color',colors(method,:),'LineWidth',1.1, ...
            'MarkerSize',4,'MarkerFaceColor','w','DisplayName',names{method});
    end
    set(ax,'YScale','log','FontName','Times New Roman','FontSize',9, ...
        'LineWidth',.8,'Box','on');
    if k==1, set(ax,'XScale','log'); end
    xlabel(ax,labels{k},'FontName','Times New Roman');
    ylabel(ax,'Online evaluation time (s)','FontName','Times New Roman');
    legend(ax,'Location','best','Box','off','FontSize',8);
    grid(ax,'on'); ax.GridAlpha=.15; ax.XMinorGrid='off'; ax.YMinorGrid='off';
    xx=S.(fields{k})(strcmp(S.Study,studies{k}));
    yl=S.TotalMin(strcmp(S.Study,studies{k}));
    yh=S.TotalMax(strcmp(S.Study,studies{k}));
    ylim(ax,[min(yl)/1.25,max(yh)*1.25]);
    if k==1
        xlim(ax,[min(xx)/1.25,max(xx)*1.25]);
    else
        dx=max(xx)-min(xx);
        if dx>0, xlim(ax,[min(xx)-.08*dx,max(xx)+.08*dx]); end
        xticks(ax,unique(xx));
    end
    exportgraphics(fig,fullfile(outdir,['timing_' studies{k} '.pdf']),'ContentType','vector');
    exportgraphics(fig,fullfile(outdir,['timing_' studies{k} '.png']),'Resolution',400);
    close(fig);
end
if ~isempty(O)
    fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 10 7.5]);
    ax=axes(fig); hold(ax,'on'); yy=zeros(size(cfg.nf)); lo=yy; hi=yy;
    for i=1:numel(cfg.nf)
        v=O.Seconds(O.Nf==cfg.nf(i)); yy(i)=median(v); lo(i)=min(v); hi(i)=max(v);
    end
    errorbar(ax,cfg.nf,yy,yy-lo,hi-yy,'o-','Color',colors(1,:),'LineWidth',1.1);
    set(ax,'FontName','Times New Roman','FontSize',9,'Box','on');
    xlabel(ax,'Number of load basis vectors');
    ylabel(ax,'Offline sampling and moment evaluation (s)');
    exportgraphics(fig,fullfile(outdir,'offline_cost.pdf'),'ContentType','vector');
    exportgraphics(fig,fullfile(outdir,'offline_cost.png'),'Resolution',400);
    close(fig);
end
end

function plot_publication_comparison(P,L,outdir)
colors=[0 .45 .70;.84 .37 0;0 .62 .45];
fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18 7.2]);
ax1=subplot(1,2,1); hold(ax1,'on');
names={'Moment-EVD','Direct FE Monte Carlo','Basis-response Monte Carlo'};
marks={'o','s','^'};
for j=1:3
    q=strcmp(P.Study,'samples') & strcmp(P.Method,names{j});
    errorbar(ax1,P.Samples(q),P.TotalMedian(q),P.TotalMedian(q)-P.TotalMin(q), ...
        P.TotalMax(q)-P.TotalMedian(q),['-' marks{j}],'Color',colors(j,:), ...
        'LineWidth',1.05,'MarkerSize',4,'MarkerFaceColor','w','DisplayName',names{j});
end
set(ax1,'XScale','log','YScale','log'); xlabel(ax1,'Response sample count');
ylabel(ax1,'Online evaluation time (s)');
title(ax1,'(a) Direct response sampling','FontName','Times New Roman', ...
    'FontSize',9,'FontWeight','normal');
legend(ax1,'Location','northwest','Box','off','FontSize',7.5);
ax2=subplot(1,2,2); hold(ax2,'on');
for j=[1 3]
    q=strcmp(L.Study,'samples') & strcmp(L.Method,names{j});
    errorbar(ax2,L.Samples(q),L.TotalMedian(q),L.TotalMedian(q)-L.TotalMin(q), ...
        L.TotalMax(q)-L.TotalMedian(q),['-' marks{j}],'Color',colors(j,:), ...
        'LineWidth',1.05,'MarkerSize',4,'MarkerFaceColor','w','DisplayName',names{j});
end
set(ax2,'XScale','log','YScale','linear'); xlabel(ax2,'Response sample count');
ylabel(ax2,'Online evaluation time (s)');
title(ax2,'(b) Basis-response sampling','FontName','Times New Roman', ...
    'FontSize',9,'FontWeight','normal');
ylim(ax2,[0 1.1*max(L.TotalMax(strcmp(L.Study,'samples')))]);
legend(ax2,'Location','northwest','Box','off','FontSize',7.5);
for ax=[ax1 ax2]
    set(ax,'FontName','Times New Roman','FontSize',8.5,'LineWidth',.75,'Box','on');
    grid(ax,'on'); ax.GridAlpha=.15; ax.XMinorGrid='off'; ax.YMinorGrid='off';
end
exportgraphics(fig,fullfile(outdir,'efficiency_comparison.pdf'),'ContentType','vector');
exportgraphics(fig,fullfile(outdir,'efficiency_comparison.png'),'Resolution',600);
close(fig);
end
