function output = benchmark_four_load_revision(mode)
%BENCHMARK_FOUR_LOAD_REVISION Multi-point uncertain-load revision study.
%   OUTPUT = BENCHMARK_FOUR_LOAD_REVISION('smoke') performs a small
%   end-to-end check. OUTPUT = BENCHMARK_FOUR_LOAD_REVISION('full') runs
%   the paper-scale study used to address Comments 2.5 and 3.15.
%
%   The study deliberately uses a minimal load basis: each prescribed
%   vertical point load is represented by one deterministic basis vector.
%   Consequently, N_f is both the number of active random coefficients and
%   the number of right-hand sides solved in each online iteration.

if nargin < 1 || isempty(mode)
    mode = 'full';
end
mode = lower(string(mode));
if ~ismember(mode, ["smoke", "full"])
    error('mode must be ''smoke'' or ''full''.');
end

root = fileparts(mfilename('fullpath'));
addpath(root);
cfg = default_configuration(mode, root);
if ~exist(cfg.outputDir, 'dir')
    mkdir(cfg.outputDir);
end

fprintf('===============================================================\n');
fprintf(' Four-load revision study (%s mode)\n', upper(char(mode)));
fprintf(' Output: %s\n', cfg.outputDir);
fprintf('===============================================================\n');

write_environment_record(cfg);
[material, mesh] = prepare_problem(cfg);
scenarios = build_scenarios();

nCases = numel(scenarios);
resultCells = cell(nCases, 1);
momentCells = cell(nCases, 1);

for s = 1:nCases
    scenario = scenarios(s);
    fprintf('\n[%d/%d] %s, N_f=%d\n', s, nCases, scenario.name, scenario.Nf);

    [Xi2Exact, Xi4Exact] = gaussian_raw_moments(...
        cfg.loadMean * ones(scenario.Nf, 1), ...
        cfg.loadStd^2 * scenario.correlation);

    seed = cfg.baseSeed + 1000 * s;
    [Xi2, Xi4, sampleInfo] = estimate_load_moments(...
        scenario.Nf, scenario.correlation, cfg.Nmc, cfg.chunkSize, ...
        cfg.loadMean, cfg.loadStd, seed);

    sampleInfo.errorXi2 = relative_frobenius(Xi2, Xi2Exact);
    sampleInfo.errorXi4 = relative_frobenius(Xi4, Xi4Exact);
    sampleInfo.caseName = scenario.name;
    sampleInfo.Nf = scenario.Nf;
    momentCells{s} = sampleInfo;

    result = optimize_scenario(cfg, material, mesh, scenario, Xi2, Xi4);
    result.Xi2 = Xi2;
    result.Xi4 = Xi4;
    result.Xi2Exact = Xi2Exact;
    result.Xi4Exact = Xi4Exact;
    result.momentInfo = sampleInfo;
    resultCells{s} = result;
    save(fullfile(cfg.outputDir, sprintf('case_%02d_%s.mat', ...
        s, scenario.fileTag)), 'scenario', 'sampleInfo', 'result', '-v7.3');
end

results = vertcat(resultCells{:});
momentRows = vertcat(momentCells{:});

validation = validate_four_load_statistics(cfg, material, mesh, results, scenarios);
efficiency = benchmark_basis_dimension(cfg, material, mesh);

optimizationTable = build_optimization_table(results, scenarios);
momentTable = build_moment_table(momentRows);
writetable(optimizationTable, fullfile(cfg.outputDir, 'optimization_summary.csv'));
writetable(momentTable, fullfile(cfg.outputDir, 'moment_estimation_summary.csv'));
writetable(validation, fullfile(cfg.outputDir, 'four_load_validation.csv'));
writetable(efficiency.summary, fullfile(cfg.outputDir, 'basis_dimension_timing.csv'));
writetable(efficiency.raw, fullfile(cfg.outputDir, 'basis_dimension_timing_raw.csv'));

make_load_configuration_figure(cfg, scenarios(4));
make_design_figures(cfg, results, scenarios);
make_convergence_figure(cfg, results, scenarios);
make_efficiency_figure(cfg, efficiency.summary);
write_latex_rows(cfg, optimizationTable, validation, efficiency.summary);

output = struct();
output.cfg = cfg;
output.scenarios = scenarios;
output.results = results;
output.momentSummary = momentTable;
output.validation = validation;
output.efficiency = efficiency;
save(fullfile(cfg.outputDir, 'four_load_revision_results.mat'), 'output', '-v7.3');

fprintf('\nCompleted. Results written to:\n%s\n', cfg.outputDir);
end

function cfg = default_configuration(mode, root)
cfg = struct();
cfg.mode = char(mode);
cfg.root = root;
cfg.volfrac = 0.40;
cfg.rminStart = 6.0;
cfg.rminEnd = 4.0;
cfg.rminDecay = 0.99;
cfg.penal = 3.0;
cfg.penalRho = 1.0;
cfg.eta = 0.5;
cfg.alpha = 1.0;
cfg.m = 2;
cfg.nSub = 2^cfg.m;
cfg.loadMean = 1.0;
cfg.loadStd = 0.10;
cfg.baseSeed = 260915;
cfg.Nc = 5;
cfg.tol = 5e-4;

if mode == "smoke"
    cfg.nelx = 24;
    cfg.nely = 12;
    cfg.Nmc = 2e4;
    cfg.validationSamples = 5e4;
    cfg.chunkSize = 2e4;
    cfg.maxIter = 18;
    cfg.timingWarmup = 1;
    cfg.timingRepeats = 2;
    cfg.offlineTimingRepeats = 1;
    cfg.outputDir = fullfile(root, 'FourLoad_revision_smoke');
else
    cfg.nelx = 100;
    cfg.nely = 50;
    cfg.Nmc = 1e7;
    cfg.validationSamples = 1e6;
    cfg.chunkSize = 2e5;
    cfg.maxIter = 600;
    cfg.timingWarmup = 2;
    cfg.timingRepeats = 7;
    cfg.offlineTimingRepeats = 3;
    cfg.outputDir = fullfile(root, 'FourLoad_revision_full');
end
end

function scenarios = build_scenarios()
names = {'Case I: one load', 'Case II: two loads', ...
    'Case III: three loads', 'Case IV: four independent loads', ...
    'Case V: four correlated loads'};
tags = {'nf1_ind', 'nf2_ind', 'nf3_ind', 'nf4_ind', 'nf4_corr'};
Nfs = [1, 2, 3, 4, 4];
scenarios = repmat(struct(), numel(Nfs), 1);
for i = 1:numel(Nfs)
    d = Nfs(i);
    scenarios(i).name = names{i};
    scenarios(i).fileTag = tags{i};
    scenarios(i).Nf = d;
    scenarios(i).activeLoads = 1:d;
    scenarios(i).correlation = eye(d);
    scenarios(i).correlationLabel = 'independent';
end

rho = 0.50;
scenarios(5).correlation = (1-rho) * eye(4) + rho * ones(4);
scenarios(5).correlationLabel = sprintf('equicorrelated, rho=%.2f', rho);
end

function [material, mesh] = prepare_problem(cfg)
[material.D0, material.Dvoid] = init_material();
material.Kbasis = compute_K_basis();
material.Dcandidates = generate_candidates(material.D0, cfg.nSub);
mesh = make_mesh(cfg.nelx, cfg.nely);
end

function mesh = make_mesh(nelx, nely)
mesh.nelx = nelx;
mesh.nely = nely;
mesh.ndof = 2 * (nelx + 1) * (nely + 1);

nodenrs = reshape(1:(1+nelx)*(1+nely), 1+nely, 1+nelx);
edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1, nelx*nely, 1);
mesh.edofMat = repmat(edofVec, 1, 8) + ...
    repmat([0 1 2*nely+[2 3 0 1] -2 -1], nelx*nely, 1);
iK = reshape(kron(mesh.edofMat, ones(8,1))', 64*nelx*nely, 1);
jK = reshape(kron(mesh.edofMat, ones(1,8))', 64*nelx*nely, 1);
mesh.Iar = [iK, jK];

fixedNodes = 1:(nely+1);
mesh.fixedDofs = [2*fixedNodes-1, 2*fixedNodes];
mesh.freeDofs = setdiff(1:mesh.ndof, mesh.fixedDofs);

mesh.loadNodes = [nelx*(nely+1)+1, ...
    (nelx+1)*(nely+1), ...
    round(nelx/2)*(nely+1)+1, ...
    (round(nelx/2)+1)*(nely+1)];
mesh.loadSigns = [1, -1, 1, -1];
end

function Fbasis = make_load_basis(mesh, activeLoads)
d = numel(activeLoads);
Fbasis = sparse(mesh.ndof, d);
for q = 1:d
    loadId = activeLoads(q);
    node = mesh.loadNodes(loadId);
    Fbasis(2*node, q) = mesh.loadSigns(loadId);
end
end

function result = optimize_scenario(cfg, material, mesh, scenario, Xi2, Xi4)
nelx = cfg.nelx;
nely = cfg.nely;
Fbasis = make_load_basis(mesh, scenario.activeLoads);

xTopo = 0.5 * ones(nely, nelx);
xRhoi = 0.5 * ones(nely, nelx, cfg.m);
xTheta = zeros(nely, nelx);
mmaState = struct();

historyJ = nan(cfg.maxIter, 1);
historyMu = nan(cfg.maxIter, 1);
historySigma = nan(cfg.maxIter, 1);
historyVol = nan(cfg.maxIter, 1);
historyErr = nan(cfg.maxIter, 1);
historyRmin = nan(cfg.maxIter, 1);
historyBeta = nan(cfg.maxIter, 1);

onlineTimer = tic;
converged = false;
finalIter = cfg.maxIter;

for iter = 1:cfg.maxIter
    rmin = max(cfg.rminEnd, cfg.rminStart * cfg.rminDecay^(iter-1));
    beta = min(8.0, 1.0 + 7.0 * ((iter-1) / 100));
    [H, Hs] = prepare_filter(nelx, nely, rmin);
    [xTilde, xPhys] = filter_variables(xTopo, H, Hs, beta, cfg.eta);

    [sK, ~, ~] = compute_element_stiffness(...
        xPhys, xRhoi, xTheta, material.Dcandidates, material.Dvoid, ...
        cfg.penal, cfg.penalRho, material.Kbasis);
    K = sparse(mesh.Iar(:,1), mesh.Iar(:,2), sK, mesh.ndof, mesh.ndof);
    K = (K + K') / 2;

    U = zeros(mesh.ndof, scenario.Nf);
    U(mesh.freeDofs,:) = K(mesh.freeDofs,mesh.freeDofs) \ ...
        Fbasis(mesh.freeDofs,:);
    Cbasis = U' * Fbasis;
    [muC, sigmaC, W] = robust_statistics(Xi2, Xi4, Cbasis, cfg.alpha);
    J = muC + cfg.alpha * sigmaC;

    [Q, Lambda] = eig((W + W')/2);
    weights = diag(Lambda);
    Ueq = U * Q;

    dTopoPhys = zeros(nely, nelx);
    dRhoi = zeros(nely, nelx, cfg.m);
    dTheta = zeros(nely, nelx);
    for q = 1:scenario.Nf
        [g0, gi, gt] = compute_sensitivities(...
            xPhys, xRhoi, xTheta, Ueq(:,q), mesh.edofMat, ...
            material.Dcandidates, material.Dvoid, cfg.penal, ...
            cfg.penalRho, material.Kbasis);
        dTopoPhys = dTopoPhys + weights(q) * g0;
        dRhoi = dRhoi + weights(q) * gi;
        dTheta = dTheta + weights(q) * gt;
    end

    dTopo = filter_sensitivities(dTopoPhys, xTilde, H, Hs, beta, cfg.eta);
    [vol, dvTopo, dvRhoi, dvTheta] = compute_volume_constraints(...
        xPhys, xTilde, H, Hs, beta, cfg.eta, cfg.m);

    historyJ(iter) = J;
    historyMu(iter) = muC;
    historySigma(iter) = sigmaC;
    historyVol(iter) = vol;
    historyRmin(iter) = rmin;
    historyBeta(iter) = beta;

    [xTopo, xRhoi, xTheta, mmaState] = update_variables_mma(...
        xTopo, xRhoi, xTheta, dTopo, dRhoi, dTheta, ...
        vol, dvTopo, dvRhoi, dvTheta, cfg.volfrac, cfg.nSub, ...
        iter, mmaState, J);

    [isConverged, err] = convergence_from_history(historyJ, iter, cfg.Nc, cfg.tol);
    historyErr(iter) = err;
    if mod(iter,20) == 0 || iter == 1 || isConverged
        fprintf('  it=%3d J=%10.4f mu=%9.4f sigma=%9.4f V=%.5f err=%.3e\n', ...
            iter, J, muC, sigmaC, vol, err);
    end
    if isConverged
        converged = true;
        finalIter = iter;
        break;
    end
end
onlineSeconds = toc(onlineTimer);

% Re-evaluate the design after the final MMA update.
finalRmin = max(cfg.rminEnd, cfg.rminStart * cfg.rminDecay^(finalIter-1));
finalBeta = min(8.0, 1.0 + 7.0 * ((finalIter-1) / 100));
[H, Hs] = prepare_filter(nelx, nely, finalRmin);
[xTilde, xPhys] = filter_variables(xTopo, H, Hs, finalBeta, cfg.eta);
[finalState, Cbasis] = evaluate_design(cfg, material, mesh, Fbasis, ...
    xPhys, xRhoi, xTheta, Xi2, Xi4);

result = struct();
result.name = scenario.name;
result.fileTag = scenario.fileTag;
result.Nf = scenario.Nf;
result.correlationLabel = scenario.correlationLabel;
result.xTopo = xTopo;
result.xRhoi = xRhoi;
result.xTheta = xTheta;
result.xTilde = xTilde;
result.xPhys = xPhys;
result.Cbasis = Cbasis;
result.muC = finalState.muC;
result.sigmaC = finalState.sigmaC;
result.J = finalState.J;
result.volume = mean(xPhys(:));
result.iterations = finalIter;
result.converged = converged;
result.onlineSeconds = onlineSeconds;
result.historyJ = historyJ(1:finalIter);
result.historyMu = historyMu(1:finalIter);
result.historySigma = historySigma(1:finalIter);
result.historyVol = historyVol(1:finalIter);
result.historyErr = historyErr(1:finalIter);
result.historyRmin = historyRmin(1:finalIter);
result.historyBeta = historyBeta(1:finalIter);
end

function [state, Cbasis] = evaluate_design(cfg, material, mesh, Fbasis, ...
    xPhys, xRhoi, xTheta, Xi2, Xi4)
[sK, ~, ~] = compute_element_stiffness(...
    xPhys, xRhoi, xTheta, material.Dcandidates, material.Dvoid, ...
    cfg.penal, cfg.penalRho, material.Kbasis);
K = sparse(mesh.Iar(:,1), mesh.Iar(:,2), sK, mesh.ndof, mesh.ndof);
K = (K + K') / 2;
U = zeros(mesh.ndof, size(Fbasis,2));
U(mesh.freeDofs,:) = K(mesh.freeDofs,mesh.freeDofs) \ Fbasis(mesh.freeDofs,:);
Cbasis = U' * Fbasis;
[muC, sigmaC] = robust_statistics(Xi2, Xi4, Cbasis, cfg.alpha);
state.muC = muC;
state.sigmaC = sigmaC;
state.J = muC + cfg.alpha * sigmaC;
end

function [muC, sigmaC, W] = robust_statistics(Xi2, Xi4, Cbasis, alpha)
d = size(Cbasis, 1);
muC = sum(Xi2 .* Cbasis, 'all');
varC = 0;
Wsigma = zeros(d, d);
for i = 1:d
    for j = 1:d
        for k = 1:d
            for l = 1:d
                delta = Xi4(i,j,k,l) - Xi2(i,j) * Xi2(k,l);
                varC = varC + delta * Cbasis(i,j) * Cbasis(k,l);
                Wsigma(i,j) = Wsigma(i,j) + delta * Cbasis(k,l);
            end
        end
    end
end
sigmaC = sqrt(max(varC, 0));
if sigmaC > 1e-14
    W = Xi2 + (alpha / sigmaC) * Wsigma;
else
    W = Xi2;
end
W = (W + W') / 2;
end

function [isConverged, err] = convergence_from_history(history, iter, Nc, tol)
isConverged = false;
err = inf;
if iter >= 2*Nc
    recent = sum(history(iter-Nc+1:iter));
    previous = sum(history(iter-2*Nc+1:iter-Nc));
    err = abs(recent - previous) / max(abs(recent), eps);
    isConverged = err <= tol;
end
end

function [Xi2, Xi4, info] = estimate_load_moments(d, correlation, N, ...
    chunkSize, loadMean, loadStd, seed)
rng(seed, 'twister');
L = chol(correlation, 'lower');
sum1 = zeros(d, 1);
sum2 = zeros(d, d);
sum4Pair = zeros(d*d, d*d);
processed = 0;
timer = tic;
while processed < N
    n = min(chunkSize, N-processed);
    X = loadMean + loadStd * (randn(n,d) * L');
    sum1 = sum1 + sum(X,1)';
    sum2 = sum2 + X' * X;
    P = pair_products(X);
    sum4Pair = sum4Pair + P' * P;
    processed = processed + n;
end
elapsed = toc(timer);
Xi2 = sum2 / N;
Xi4 = pair_matrix_to_tensor(sum4Pair / N, d);
sampleMean = sum1 / N;
sampleCov = (sum2 - N * (sampleMean * sampleMean')) / max(N-1,1);
if d == 1
    sampleCorr = 1;
else
    sd = sqrt(max(diag(sampleCov), 0));
    sampleCorr = sampleCov ./ max(sd*sd', eps);
end

info = struct();
info.seed = seed;
info.samples = N;
info.elapsedSeconds = elapsed;
info.sampleMeanMaxError = max(abs(sampleMean-loadMean));
info.sampleStdMaxError = max(abs(sqrt(diag(sampleCov))-loadStd));
info.sampleCorrelationMaxError = max(abs(sampleCorr-correlation), [], 'all');
end

function P = pair_products(X)
[n,d] = size(X);
P = zeros(n, d*d);
q = 0;
for i = 1:d
    for j = 1:d
        q = q + 1;
        P(:,q) = X(:,i) .* X(:,j);
    end
end
end

function Xi4 = pair_matrix_to_tensor(M, d)
Xi4 = zeros(d,d,d,d);
for i = 1:d
    for j = 1:d
        ij = (i-1)*d + j;
        for k = 1:d
            for l = 1:d
                kl = (k-1)*d + l;
                Xi4(i,j,k,l) = M(ij,kl);
            end
        end
    end
end
end

function [Xi2, Xi4] = gaussian_raw_moments(mu, Sigma)
d = numel(mu);
Xi2 = Sigma + mu*mu';
Xi4 = zeros(d,d,d,d);
for i = 1:d
    for j = 1:d
        for k = 1:d
            for l = 1:d
                Xi4(i,j,k,l) = mu(i)*mu(j)*mu(k)*mu(l) ...
                    + Sigma(i,j)*mu(k)*mu(l) ...
                    + Sigma(i,k)*mu(j)*mu(l) ...
                    + Sigma(i,l)*mu(j)*mu(k) ...
                    + Sigma(j,k)*mu(i)*mu(l) ...
                    + Sigma(j,l)*mu(i)*mu(k) ...
                    + Sigma(k,l)*mu(i)*mu(j) ...
                    + Sigma(i,j)*Sigma(k,l) ...
                    + Sigma(i,k)*Sigma(j,l) ...
                    + Sigma(i,l)*Sigma(j,k);
            end
        end
    end
end
end

function value = relative_frobenius(A, B)
value = norm(A(:)-B(:)) / max(norm(B(:)), eps);
end

function validation = validate_four_load_statistics(cfg, material, mesh, results, scenarios)
ids = [4, 5];
rows = repmat(struct(), numel(ids), 1);
for r = 1:numel(ids)
    idx = ids(r);
    scenario = scenarios(idx);
    result = results(idx);
    d = scenario.Nf;
    mu = cfg.loadMean * ones(d,1);
    Sigma = cfg.loadStd^2 * scenario.correlation;
    [Xi2Exact, Xi4Exact] = gaussian_raw_moments(mu, Sigma);
    [muExact, sigmaExact] = robust_statistics(...
        Xi2Exact, Xi4Exact, result.Cbasis, cfg.alpha);

    rng(cfg.baseSeed + 90000 + idx, 'twister');
    L = chol(scenario.correlation, 'lower');
    remaining = cfg.validationSamples;
    sumC = 0;
    sumC2 = 0;
    while remaining > 0
        n = min(cfg.chunkSize, remaining);
        X = cfg.loadMean + cfg.loadStd * (randn(n,d) * L');
        C = sum((X * result.Cbasis) .* X, 2);
        sumC = sumC + sum(C);
        sumC2 = sumC2 + sum(C.^2);
        remaining = remaining - n;
    end
    muDirect = sumC / cfg.validationSamples;
    varDirect = (sumC2 - cfg.validationSamples*muDirect^2) / ...
        max(cfg.validationSamples-1, 1);
    sigmaDirect = sqrt(max(varDirect,0));

    rows(r).Case = string(scenario.name);
    rows(r).Nf = d;
    rows(r).ValidationSamples = cfg.validationSamples;
    rows(r).MuMoment = muExact;
    rows(r).MuDirect = muDirect;
    rows(r).MuRelativeError = abs(muDirect-muExact)/abs(muExact);
    rows(r).SigmaMoment = sigmaExact;
    rows(r).SigmaDirect = sigmaDirect;
    rows(r).SigmaRelativeError = abs(sigmaDirect-sigmaExact)/abs(sigmaExact);
    rows(r).JMoment = muExact + cfg.alpha*sigmaExact;
    rows(r).JDirect = muDirect + cfg.alpha*sigmaDirect;
    rows(r).JRelativeError = abs(rows(r).JDirect-rows(r).JMoment) / ...
        abs(rows(r).JMoment);
end
validation = struct2table(rows);
end

function efficiency = benchmark_basis_dimension(cfg, material, mesh)
nRows = 4 * cfg.timingRepeats;
rawRows = repmat(struct(), nRows, 1);
summaryRows = repmat(struct(), 4, 1);
row = 0;

% A common design isolates the effect of the load-basis dimension.
xTopo = 0.5 * ones(cfg.nely, cfg.nelx);
xRhoi = 0.5 * ones(cfg.nely, cfg.nelx, cfg.m);
xTheta = zeros(cfg.nely, cfg.nelx);
beta = 8.0;
[H, Hs] = prepare_filter(cfg.nelx, cfg.nely, cfg.rminEnd);
[xTilde, xPhys] = filter_variables(xTopo, H, Hs, beta, cfg.eta);
[sK, ~, ~] = compute_element_stiffness(...
    xPhys, xRhoi, xTheta, material.Dcandidates, material.Dvoid, ...
    cfg.penal, cfg.penalRho, material.Kbasis);
K = sparse(mesh.Iar(:,1), mesh.Iar(:,2), sK, mesh.ndof, mesh.ndof);
K = (K + K')/2;

for d = 1:4
    Fbasis = make_load_basis(mesh, 1:d);
    [Xi2, Xi4] = gaussian_raw_moments(...
        cfg.loadMean*ones(d,1), cfg.loadStd^2*eye(d));

    for w = 1:cfg.timingWarmup
        timing_kernel(K, Fbasis, mesh, Xi2, Xi4, cfg, material, ...
            xPhys, xRhoi, xTheta, xTilde, H, Hs, beta);
    end

    solveTimes = zeros(cfg.timingRepeats,1);
    statsTimes = zeros(cfg.timingRepeats,1);
    sensitivityTimes = zeros(cfg.timingRepeats,1);
    totalTimes = zeros(cfg.timingRepeats,1);
    for r = 1:cfg.timingRepeats
        t = timing_kernel(K, Fbasis, mesh, Xi2, Xi4, cfg, material, ...
            xPhys, xRhoi, xTheta, xTilde, H, Hs, beta);
        solveTimes(r) = t.solve;
        statsTimes(r) = t.statistics;
        sensitivityTimes(r) = t.sensitivity;
        totalTimes(r) = t.total;
        row = row + 1;
        rawRows(row).Nf = d;
        rawRows(row).Repeat = r;
        rawRows(row).SolveSeconds = t.solve;
        rawRows(row).StatisticsSeconds = t.statistics;
        rawRows(row).SensitivitySeconds = t.sensitivity;
        rawRows(row).TotalSeconds = t.total;
    end

    offlineTimes = zeros(cfg.offlineTimingRepeats,1);
    for r = 1:cfg.offlineTimingRepeats
        [~,~,info] = estimate_load_moments(d, eye(d), cfg.Nmc, ...
            cfg.chunkSize, cfg.loadMean, cfg.loadStd, ...
            cfg.baseSeed + 50000 + 100*d + r);
        offlineTimes(r) = info.elapsedSeconds;
    end

    summaryRows(d).Nf = d;
    summaryRows(d).RHSPerIteration = d;
    summaryRows(d).SolveMedianSeconds = median(solveTimes);
    summaryRows(d).StatisticsMedianSeconds = median(statsTimes);
    summaryRows(d).SensitivityMedianSeconds = median(sensitivityTimes);
    summaryRows(d).TotalMedianSeconds = median(totalTimes);
    summaryRows(d).TotalIQRSeconds = local_iqr(totalTimes);
    summaryRows(d).OfflineMedianSeconds = median(offlineTimes);
    summaryRows(d).OfflineIQRSeconds = local_iqr(offlineTimes);
end

efficiency.raw = struct2table(rawRows);
efficiency.summary = struct2table(summaryRows);
end

function t = timing_kernel(K, Fbasis, mesh, Xi2, Xi4, cfg, material, ...
    xPhys, xRhoi, xTheta, xTilde, H, Hs, beta)
timerTotal = tic;

timer = tic;
U = zeros(mesh.ndof, size(Fbasis,2));
U(mesh.freeDofs,:) = K(mesh.freeDofs,mesh.freeDofs) \ Fbasis(mesh.freeDofs,:);
t.solve = toc(timer);

timer = tic;
Cbasis = U' * Fbasis;
[~,~,W] = robust_statistics(Xi2, Xi4, Cbasis, cfg.alpha);
[Q,Lambda] = eig((W+W')/2);
weights = diag(Lambda);
Ueq = U*Q;
t.statistics = toc(timer);

timer = tic;
dTopoPhys = zeros(cfg.nely,cfg.nelx);
dRhoi = zeros(cfg.nely,cfg.nelx,cfg.m);
dTheta = zeros(cfg.nely,cfg.nelx);
for q = 1:size(Fbasis,2)
    [g0,gi,gt] = compute_sensitivities(...
        xPhys, xRhoi, xTheta, Ueq(:,q), mesh.edofMat, ...
        material.Dcandidates, material.Dvoid, cfg.penal, ...
        cfg.penalRho, material.Kbasis);
    dTopoPhys = dTopoPhys + weights(q)*g0;
    dRhoi = dRhoi + weights(q)*gi;
    dTheta = dTheta + weights(q)*gt;
end
filter_sensitivities(dTopoPhys, xTilde, H, Hs, beta, cfg.eta);
% Prevent the JIT from treating the orientation derivatives as unused.
checksum = sum(dRhoi(:)) + sum(dTheta(:)); %#ok<NASGU>
t.sensitivity = toc(timer);
t.total = toc(timerTotal);
end

function q = local_iqr(x)
x = sort(x(:));
q = local_quantile(x,0.75) - local_quantile(x,0.25);
end

function value = local_quantile(x,p)
if numel(x) == 1
    value = x;
    return;
end
pos = 1 + (numel(x)-1)*p;
lo = floor(pos);
hi = ceil(pos);
if lo == hi
    value = x(lo);
else
    value = x(lo) + (pos-lo)*(x(hi)-x(lo));
end
end

function T = build_optimization_table(results, scenarios)
rows = repmat(struct(), numel(results), 1);
for i = 1:numel(results)
    rows(i).Case = string(scenarios(i).name);
    rows(i).Nf = scenarios(i).Nf;
    rows(i).Correlation = string(scenarios(i).correlationLabel);
    rows(i).MuC = results(i).muC;
    rows(i).SigmaC = results(i).sigmaC;
    rows(i).J = results(i).J;
    rows(i).Iterations = results(i).iterations;
    rows(i).Converged = results(i).converged;
    rows(i).VolumeFraction = results(i).volume;
    rows(i).OnlineSeconds = results(i).onlineSeconds;
end
T = struct2table(rows);
end

function T = build_moment_table(momentRows)
rows = repmat(struct(), numel(momentRows), 1);
for i = 1:numel(momentRows)
    rows(i).Case = string(momentRows(i).caseName);
    rows(i).Nf = momentRows(i).Nf;
    rows(i).Samples = momentRows(i).samples;
    rows(i).Seed = momentRows(i).seed;
    rows(i).ElapsedSeconds = momentRows(i).elapsedSeconds;
    rows(i).Xi2RelativeError = momentRows(i).errorXi2;
    rows(i).Xi4RelativeError = momentRows(i).errorXi4;
    rows(i).MeanMaxError = momentRows(i).sampleMeanMaxError;
    rows(i).StdMaxError = momentRows(i).sampleStdMaxError;
    rows(i).CorrelationMaxError = momentRows(i).sampleCorrelationMaxError;
end
T = struct2table(rows);
end

function make_load_configuration_figure(cfg, scenario)
fig = figure('Color','w','Visible','off','Position',[100 100 900 430]);
ax = axes(fig); hold(ax,'on'); axis(ax,'equal'); axis(ax,'off');
rectangle(ax,'Position',[0 0 cfg.nelx cfg.nely], ...
    'FaceColor',[0.96 0.96 0.96],'EdgeColor','k','LineWidth',1.2);

for y = -4:4:cfg.nely+4
    plot(ax,[-3 0],[y y+3],'k-','LineWidth',0.8);
end
plot(ax,[0 0],[0 cfg.nely],'k-','LineWidth',1.2);

xPos = [cfg.nelx cfg.nelx cfg.nelx/2 cfg.nelx/2];
yPos = [0 cfg.nely 0 cfg.nely];
signs = [-1 1 -1 1];
for i = scenario.activeLoads
    quiver(ax,xPos(i),yPos(i),0,signs(i)*8,0,'Color',[0 0.25 0.8], ...
        'LineWidth',1.8,'MaxHeadSize',0.8);
    text(ax,xPos(i)-3,yPos(i)+signs(i)*5,sprintf('$F_%d$',i), ...
        'Interpreter','latex','FontName','Times New Roman','FontSize',12, ...
        'HorizontalAlignment','right');
end
xlim(ax,[-8 cfg.nelx+6]); ylim(ax,[-12 cfg.nely+12]);
set(ax,'YDir','reverse');
exportgraphics(fig,fullfile(cfg.outputDir,'four_load_configuration.pdf'), ...
    'ContentType','vector');
exportgraphics(fig,fullfile(cfg.outputDir,'four_load_configuration.png'), ...
    'Resolution',400);
close(fig);
end

function make_design_figures(cfg, results, scenarios)
fig = figure('Color','w','Visible','off','Position',[100 100 1100 620]);
t = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
for i = 1:4
    ax = nexttile(t);
    plot_design_panel(ax, cfg, results(i), scenarios(i), true);
end
exportgraphics(fig,fullfile(cfg.outputDir,'independent_load_designs.pdf'), ...
    'ContentType','vector');
exportgraphics(fig,fullfile(cfg.outputDir,'independent_load_designs.png'), ...
    'Resolution',400);
close(fig);

fig = figure('Color','w','Visible','off','Position',[100 100 1100 320]);
t = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
for p = 1:2
    idx = 3+p;
    ax = nexttile(t);
    plot_design_panel(ax, cfg, results(idx), scenarios(idx), true);
end
exportgraphics(fig,fullfile(cfg.outputDir,'four_load_correlation_comparison.pdf'), ...
    'ContentType','vector');
exportgraphics(fig,fullfile(cfg.outputDir,'four_load_correlation_comparison.png'), ...
    'Resolution',400);
close(fig);
end

function plot_design_panel(ax, cfg, result, scenario, showLoads)
hold(ax,'on');
imagesc(ax,result.xPhys);
grayMap = repmat(linspace(1,0.82,256)',1,3);
colormap(ax,grayMap);
caxis(ax,[0 1]);
contour(ax,result.xPhys,[0.5 0.5],'k','LineWidth',0.8);

theta = dominant_orientation(result.xRhoi,result.xTheta,cfg.m);
step = max(2,round(cfg.nelx/34));
for j = 1:step:cfg.nely
    for i = 1:step:cfg.nelx
        if result.xPhys(j,i) > 0.55
            len = 0.42*step;
            dx = len*cos(theta(j,i));
            dy = -len*sin(theta(j,i));
            plot(ax,[i-dx i+dx],[j-dy j+dy],'-', ...
                'Color',[0.05 0.28 0.70],'LineWidth',0.55);
        end
    end
end

if showLoads
    xPos = [cfg.nelx cfg.nelx cfg.nelx/2 cfg.nelx/2];
    yPos = [1 cfg.nely 1 cfg.nely];
    signs = [-1 1 -1 1];
    for loadId = scenario.activeLoads
        quiver(ax,xPos(loadId),yPos(loadId),0,signs(loadId)*3.5,0, ...
            'Color',[0.75 0.05 0.05],'LineWidth',1.1,'MaxHeadSize',1.2);
    end
end

axis(ax,'equal'); axis(ax,'off');
xlim(ax,[0.5 cfg.nelx+0.5]); ylim(ax,[-4 cfg.nely+4]);
set(ax,'YDir','reverse','FontName','Times New Roman');
title(ax,{sprintf('%s, $N_f=%d$', scenario.name, scenario.Nf), ...
    sprintf('$\\mu_C=%.3f$, $\\sigma_C=%.3f$, $J=%.3f$', ...
    result.muC,result.sigmaC,result.J)}, ...
    'Interpreter','latex','FontSize',10,'FontWeight','normal');
end

function theta = dominant_orientation(xRhoi,xTheta,m)
[nely,nelx,~] = size(xRhoi);
nSub = 2^m;
weights = zeros(nely,nelx,nSub);
for k = 1:nSub
    bits = dec2bin(k-1,m);
    W = ones(nely,nelx);
    for v = 1:m
        if bits(v) == '0'
            W = W .* (1-xRhoi(:,:,v));
        else
            W = W .* xRhoi(:,:,v);
        end
    end
    weights(:,:,k) = W;
end
[~,selected] = max(weights,[],3);
thetaMid = (2*selected-1-nSub)/(2*nSub)*pi;
theta = thetaMid+xTheta;
end

function make_convergence_figure(cfg, results, scenarios)
fig = figure('Color','w','Visible','off','Position',[100 100 760 480]);
ax = axes(fig); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
colors = lines(numel(results));
for i = 1:numel(results)
    plot(ax,1:numel(results(i).historyJ),results(i).historyJ, ...
        'LineWidth',1.4,'Color',colors(i,:), ...
        'DisplayName',sprintf('%s',scenarios(i).name));
end
xlabel(ax,'Iteration','FontName','Times New Roman');
ylabel(ax,'Robust objective, J','FontName','Times New Roman');
legend(ax,'Location','northeast','FontName','Times New Roman','FontSize',8);
set(ax,'FontName','Times New Roman','FontSize',10,'LineWidth',0.9);
exportgraphics(fig,fullfile(cfg.outputDir,'convergence_histories.pdf'), ...
    'ContentType','vector');
exportgraphics(fig,fullfile(cfg.outputDir,'convergence_histories.png'), ...
    'Resolution',400);
close(fig);
end

function make_efficiency_figure(cfg, T)
fig = figure('Color','w','Visible','off','Position',[100 100 1000 380]);
t = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');

ax = nexttile(t);
Y = [T.SolveMedianSeconds, T.StatisticsMedianSeconds, T.SensitivityMedianSeconds];
bar(ax,T.Nf,Y,'stacked','LineWidth',0.8);
xlabel(ax,'Load-basis dimension, $N_f$','Interpreter','latex');
ylabel(ax,'Median online kernel time [s]');
legend(ax,{'factorization and solves','statistics and eigendecomposition','sensitivities'}, ...
    'Location','northwest','FontSize',8);
grid(ax,'on'); box(ax,'on');
title(ax,'(a) Online analysis and sensitivity','FontWeight','normal');

ax = nexttile(t);
plot(ax,T.Nf,T.OfflineMedianSeconds, ...
    'o-','LineWidth',1.3,'MarkerFaceColor',[0.20 0.55 0.30], ...
    'Color',[0.20 0.55 0.30]);
xlabel(ax,'Load-basis dimension, $N_f$','Interpreter','latex');
ylabel(ax,'Median offline moment time [s]');
grid(ax,'on'); box(ax,'on');
expN = round(log10(cfg.Nmc));
if abs(cfg.Nmc-10^expN) <= eps(cfg.Nmc)*10
    titleText = sprintf('(b) Offline moments, $N_{\\mathrm{MC}}=10^{%d}$',expN);
else
    titleText = sprintf('(b) Offline moments, $N_{\\mathrm{MC}}=%.0f$',cfg.Nmc);
end
title(ax,titleText,'Interpreter','latex','FontWeight','normal');

allAxes = findall(fig,'Type','axes');
set(allAxes,'FontName','Times New Roman','FontSize',10,'LineWidth',0.9, ...
    'XTick',1:4,'XLim',[0.7 4.3]);
exportgraphics(fig,fullfile(cfg.outputDir,'basis_dimension_scaling.pdf'), ...
    'ContentType','vector');
exportgraphics(fig,fullfile(cfg.outputDir,'basis_dimension_scaling.png'), ...
    'Resolution',400);
close(fig);
end

function write_environment_record(cfg)
fid = fopen(fullfile(cfg.outputDir,'environment.txt'),'w');
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'Mode: %s\n',cfg.mode);
fprintf(fid,'MATLAB: %s\n',version);
fprintf(fid,'Computer: %s\n',computer);
fprintf(fid,'Logical cores reported by MATLAB: %d\n',feature('numcores'));
fprintf(fid,'Processor identifier: %s\n',getenv('PROCESSOR_IDENTIFIER'));
fprintf(fid,'Date: %s\n',datestr(now,31));
fprintf(fid,'Mesh: %d x %d\n',cfg.nelx,cfg.nely);
fprintf(fid,'N_MC: %.0f\n',cfg.Nmc);
fprintf(fid,'Base random seed: %d\n',cfg.baseSeed);
end

function write_latex_rows(cfg, optimizationTable, validation, timing)
fid = fopen(fullfile(cfg.outputDir,'latex_table_rows.txt'),'w');
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%% Optimization summary\n');
for i = 1:height(optimizationTable)
    fprintf(fid,'%s & %d & %.4f & %.4f & %.4f & %d & %.4f \\\\\n', ...
        char(optimizationTable.Case(i)), optimizationTable.Nf(i), ...
        optimizationTable.MuC(i), optimizationTable.SigmaC(i), ...
        optimizationTable.J(i), optimizationTable.Iterations(i), ...
        optimizationTable.VolumeFraction(i));
end
fprintf(fid,'\n%% Direct-sampling validation\n');
for i = 1:height(validation)
    fprintf(fid,'%s & %.3e & %.3e & %.3e \\\\\n', ...
        char(validation.Case(i)), validation.MuRelativeError(i), ...
        validation.SigmaRelativeError(i), validation.JRelativeError(i));
end
fprintf(fid,'\n%% Basis-dimension timing\n');
for i = 1:height(timing)
    fprintf(fid,'%d & %.4f & %.4f & %.4f & %.4f & %.4f \\\\\n', ...
        timing.Nf(i), timing.SolveMedianSeconds(i), ...
        timing.StatisticsMedianSeconds(i), timing.SensitivityMedianSeconds(i), ...
        timing.TotalMedianSeconds(i), timing.OfflineMedianSeconds(i));
end
end
