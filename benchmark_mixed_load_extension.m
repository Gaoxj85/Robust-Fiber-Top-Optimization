function output = benchmark_mixed_load_extension(mode)
%BENCHMARK_MIXED_LOAD_EXTENSION Mixed-direction and basis-scaling study.
%   OUTPUT = BENCHMARK_MIXED_LOAD_EXTENSION('smoke') performs a small
%   end-to-end check. OUTPUT = BENCHMARK_MIXED_LOAD_EXTENSION('full') runs
%   the paper-scale extension used to strengthen Comments 2.5 and 3.15.
%
%   The complete optimizations compare independent and non-equicorrelated
%   four-dimensional load models with identical mixed-direction basis
%   vectors. A separate fixed-design benchmark measures N_f = 1,2,4,6,8.

if nargin < 1 || isempty(mode)
    mode = 'full';
end
mode = lower(string(mode));
if ~ismember(mode, ["smoke", "full", "refined", "plot"])
    error('mode must be ''smoke'', ''full'', ''refined'', or ''plot''.');
end

root = fileparts(mfilename('fullpath'));
addpath(root);
cfg = default_configuration(mode, root);
if ~exist(cfg.outputDir, 'dir')
    mkdir(cfg.outputDir);
end

if mode == "plot"
    data = load(fullfile(cfg.outputDir,'mixed_load_extension_results.mat'),'output');
    output = data.output;
    [~,mesh] = prepare_problem(cfg);
    scenarios = output.scenarios;
    results = output.results;
    cross_evaluate_models(cfg,results,scenarios);
    make_load_configuration_figure(cfg,mesh,scenarios(2));
    make_design_figures(cfg,mesh,results,scenarios);
    make_convergence_figure(cfg,results,scenarios);
    make_efficiency_figure(cfg,output.efficiency.summary);
    return;
end

fprintf('===============================================================\n');
fprintf(' Mixed-load extension study (%s mode)\n', upper(char(mode)));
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
    seed = cfg.baseSeed + 1000*s;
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
crossEvaluation = cross_evaluate_models(cfg, results, scenarios);

optimizationTable = build_optimization_table(results, scenarios);
momentTable = build_moment_table(momentRows);
writetable(optimizationTable, fullfile(cfg.outputDir, 'optimization_summary.csv'));
writetable(momentTable, fullfile(cfg.outputDir, 'moment_estimation_summary.csv'));
writetable(validation, fullfile(cfg.outputDir, 'mixed_load_validation.csv'));
writetable(crossEvaluation, fullfile(cfg.outputDir, 'mixed_load_cross_evaluation.csv'));
writetable(efficiency.summary, fullfile(cfg.outputDir, 'basis_dimension_timing.csv'));
writetable(efficiency.raw, fullfile(cfg.outputDir, 'basis_dimension_timing_raw.csv'));

make_load_configuration_figure(cfg, mesh, scenarios(2));
make_design_figures(cfg, mesh, results, scenarios);
make_convergence_figure(cfg, results, scenarios);
make_efficiency_figure(cfg, efficiency.summary);
write_latex_rows(cfg, optimizationTable, validation, efficiency.summary);

output = struct();
output.cfg = cfg;
output.scenarios = scenarios;
output.results = results;
output.momentSummary = momentTable;
output.validation = validation;
output.crossEvaluation = crossEvaluation;
output.efficiency = efficiency;
save(fullfile(cfg.outputDir, 'mixed_load_extension_results.mat'), 'output', '-v7.3');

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
cfg.baseSeed = 280915;
cfg.Nc = 5;
cfg.tol = 5e-4;
cfg.timingDimensions = [1 2 4 6 8];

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
    cfg.outputDir = fullfile(root, 'MixedLoad_extension_smoke');
elseif mode == "refined"
    % The physical domain is unchanged relative to the 100x50 case.
    % Doubling both mesh dimensions therefore requires doubling the
    % element-based filter radii to preserve the physical regularization.
    cfg.nelx = 200;
    cfg.nely = 100;
    cfg.rminStart = 12.0;
    cfg.rminEnd = 8.0;
    cfg.Nmc = 1e7;
    cfg.validationSamples = 1e6;
    cfg.chunkSize = 1e5;
    cfg.maxIter = 600;
    cfg.timingWarmup = 2;
    cfg.timingRepeats = 7;
    cfg.offlineTimingRepeats = 3;
    cfg.outputDir = fullfile(root, 'MixedLoad_extension_refined_200x100');
else
    cfg.nelx = 100;
    cfg.nely = 50;
    cfg.Nmc = 1e7;
    cfg.validationSamples = 1e6;
    cfg.chunkSize = 1e5;
    cfg.maxIter = 600;
    cfg.timingWarmup = 2;
    cfg.timingRepeats = 7;
    cfg.offlineTimingRepeats = 3;
    cfg.outputDir = fullfile(root, 'MixedLoad_extension_full');
end
end


function scenarios = build_scenarios()
R = [1.00  0.40 -0.20  0.10; ...
     0.40  1.00  0.15 -0.20; ...
    -0.20  0.15  1.00  0.30; ...
     0.10 -0.20  0.30  1.00];
if min(eig(R)) <= 0
    error('The prescribed non-equicorrelation matrix is not positive definite.');
end

scenarios = repmat(struct(), 2, 1);
scenarios(1).name = 'Mixed directions: independent';
scenarios(1).fileTag = 'mixed_independent';
scenarios(1).Nf = 4;
scenarios(1).activeLoads = 1:4;
scenarios(1).correlation = eye(4);
scenarios(1).correlationLabel = 'independent';

scenarios(2).name = 'Mixed directions: non-equicorrelated';
scenarios(2).fileTag = 'mixed_nonequicorrelated';
scenarios(2).Nf = 4;
scenarios(2).activeLoads = 1:4;
scenarios(2).correlation = R;
scenarios(2).correlationLabel = 'non-equicorrelated';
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

% Eight nonzero component modes support both the mixed-load optimization
% and the basis-dimension benchmark. The first four define the complete
% mixed-direction case; modes 5--8 are used only in the fixed-design test.
midCol = round(nelx/2);
quarterCol = round(nelx/4);
rightLower = nelx*(nely+1)+1;
rightUpper = (nelx+1)*(nely+1);
midLower = midCol*(nely+1)+1;
midUpper = (midCol+1)*(nely+1);
quarterLower = quarterCol*(nely+1)+1;
quarterUpper = (quarterCol+1)*(nely+1);
mesh.basisNodes = [rightUpper, rightLower, midUpper, midLower, ...
    rightUpper, rightLower, quarterUpper, quarterLower];
mesh.basisDirections = [0 1; 0 -1; 1 0; -1 0; ...
    1 0; -1 0; 0 1; 0 -1];
mesh.basisPlotXY = [nelx 0; nelx nely; midCol 0; midCol nely; ...
    nelx 0; nelx nely; quarterCol 0; quarterCol nely];
end


function Fbasis = make_load_basis(mesh, activeLoads)
d = numel(activeLoads);
Fbasis = sparse(mesh.ndof, d);
for q = 1:d
    loadId = activeLoads(q);
    node = mesh.basisNodes(loadId);
    direction = mesh.basisDirections(loadId,:);
    Fbasis(2*node-1,q) = direction(1);
    Fbasis(2*node,q) = direction(2);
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
ids = 1:numel(scenarios);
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
dims = cfg.timingDimensions(:)';
nDim = numel(dims);
nRows = nDim * cfg.timingRepeats;
rawRows = repmat(struct(), nRows, 1);
summaryRows = repmat(struct(), nDim, 1);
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

for ii = 1:nDim
    d = dims(ii);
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
        timing = timing_kernel(K, Fbasis, mesh, Xi2, Xi4, cfg, material, ...
            xPhys, xRhoi, xTheta, xTilde, H, Hs, beta);
        solveTimes(r) = timing.solve;
        statsTimes(r) = timing.statistics;
        sensitivityTimes(r) = timing.sensitivity;
        totalTimes(r) = timing.total;
        row = row + 1;
        rawRows(row).Nf = d;
        rawRows(row).Repeat = r;
        rawRows(row).SolveSeconds = timing.solve;
        rawRows(row).StatisticsSeconds = timing.statistics;
        rawRows(row).SensitivitySeconds = timing.sensitivity;
        rawRows(row).TotalSeconds = timing.total;
    end

    offlineTimes = zeros(cfg.offlineTimingRepeats,1);
    for r = 1:cfg.offlineTimingRepeats
        [~,~,info] = estimate_load_moments(d, eye(d), cfg.Nmc, ...
            cfg.chunkSize, cfg.loadMean, cfg.loadStd, ...
            cfg.baseSeed + 50000 + 100*d + r);
        offlineTimes(r) = info.elapsedSeconds;
    end

    summaryRows(ii).Nf = d;
    summaryRows(ii).RHSPerIteration = d;
    summaryRows(ii).Xi2Entries = d^2;
    summaryRows(ii).Xi4Entries = d^4;
    summaryRows(ii).SolveMedianSeconds = median(solveTimes);
    summaryRows(ii).StatisticsMedianSeconds = median(statsTimes);
    summaryRows(ii).SensitivityMedianSeconds = median(sensitivityTimes);
    summaryRows(ii).TotalMedianSeconds = median(totalTimes);
    summaryRows(ii).TotalQ1Seconds = local_quantile(sort(totalTimes),0.25);
    summaryRows(ii).TotalQ3Seconds = local_quantile(sort(totalTimes),0.75);
    summaryRows(ii).OfflineMedianSeconds = median(offlineTimes);
    summaryRows(ii).OfflineQ1Seconds = local_quantile(sort(offlineTimes),0.25);
    summaryRows(ii).OfflineQ3Seconds = local_quantile(sort(offlineTimes),0.75);
end

efficiency.raw = struct2table(rawRows);
efficiency.summary = struct2table(summaryRows);
efficiency.summary.RelativeOnlineTime = efficiency.summary.TotalMedianSeconds / ...
    efficiency.summary.TotalMedianSeconds(1);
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


function crossEvaluation = cross_evaluate_models(cfg, results, scenarios)
rows = repmat(struct(), 4, 1);
Jmatrix = zeros(2,2);
row = 0;
for i = 1:2
    for j = 1:2
        scenario = scenarios(j);
        d = scenario.Nf;
        [Xi2, Xi4] = gaussian_raw_moments(...
            cfg.loadMean*ones(d,1), cfg.loadStd^2*scenario.correlation);
        [muC, sigmaC] = robust_statistics(...
            Xi2, Xi4, results(i).Cbasis, cfg.alpha);
        J = muC + cfg.alpha*sigmaC;
        Jmatrix(i,j) = J;
        row = row + 1;
        rows(row).Design = string(scenarios(i).correlationLabel);
        rows(row).EvaluatedDistribution = string(scenario.correlationLabel);
        rows(row).MuC = muC;
        rows(row).SigmaC = sigmaC;
        rows(row).J = J;
    end
end
crossEvaluation = struct2table(rows);

xA = results(1).xPhys;
xB = results(2).xPhys;
binaryA = xA >= 0.5;
binaryB = xB >= 0.5;
thetaA = dominant_orientation(results(1).xRhoi, results(1).xTheta, cfg.m);
thetaB = dominant_orientation(results(2).xRhoi, results(2).xTheta, cfg.m);
directorDelta = acos(min(1,abs(cos(thetaA-thetaB))));
commonWeight = min(xA,xB).*double(binaryA & binaryB);
meanDirectorDifferenceDeg = 180/pi * ...
    sum(commonWeight.*directorDelta,'all') / max(sum(commonWeight,'all'),eps);
intersection = nnz(binaryA & binaryB);
unionCount = nnz(binaryA | binaryB);
metrics = table(...
    mean(abs(xA-xB),'all'), sqrt(mean((xA-xB).^2,'all')), ...
    mean(xor(binaryA,binaryB),'all'), intersection/max(unionCount,1), ...
    corr(xA(:),xB(:)), meanDirectorDifferenceDeg, ...
    (Jmatrix(2,1)-Jmatrix(1,1))/Jmatrix(1,1), ...
    (Jmatrix(1,2)-Jmatrix(2,2))/Jmatrix(2,2), ...
    'VariableNames', {'MeanAbsoluteDensityDifference', ...
    'RMSDensityDifference','BinaryTopologyDisagreementFraction', ...
    'BinaryTopologyIntersectionOverUnion','DensityFieldCorrelation', ...
    'MeanDirectorDifferenceDegrees', ...
    'CorrelatedDesignPenaltyUnderIndependentModel', ...
    'IndependentDesignPenaltyUnderCorrelatedModel'});
writetable(metrics,fullfile(cfg.outputDir,'mixed_load_field_metrics.csv'));
writematrix(scenarios(2).correlation, ...
    fullfile(cfg.outputDir,'non_equicorrelation_matrix.csv'));
make_cross_evaluation_figure(cfg,Jmatrix);
end


function make_cross_evaluation_figure(cfg,Jmatrix)
fig = figure('Color','w','Visible','off','Position',[100 100 650 430]);
ax = axes(fig);
b = bar(ax,1:2,Jmatrix','grouped','LineWidth',0.8);
b(1).FaceColor = [0.20 0.45 0.70];
b(2).FaceColor = [0.85 0.45 0.12];
for i = 1:numel(b)
    text(ax,b(i).XEndPoints,b(i).YEndPoints,compose('%.3f',b(i).YData), ...
        'HorizontalAlignment','center','VerticalAlignment','bottom', ...
        'FontName','Times New Roman','FontSize',9);
end
set(ax,'XTick',1:2,'XTickLabel',{'Independent model', ...
    'Non-equicorrelated model'},'FontName','Times New Roman', ...
    'FontSize',10,'LineWidth',0.9);
ylabel(ax,'Robust objective, $J$','Interpreter','latex');
legend(ax,{'Independent-load design','Non-equicorrelated-load design'}, ...
    'Location','northoutside','FontSize',9);
grid(ax,'on'); box(ax,'on');
exportgraphics(fig,fullfile(cfg.outputDir,'mixed_load_cross_evaluation.pdf'), ...
    'ContentType','vector');
exportgraphics(fig,fullfile(cfg.outputDir,'mixed_load_cross_evaluation.png'), ...
    'Resolution',400);
close(fig);
end


function make_load_configuration_figure(cfg, mesh, scenario)
fig = figure('Color','w','Visible','off','Position',[100 100 900 430]);
ax = axes(fig); hold(ax,'on'); axis(ax,'equal'); axis(ax,'off');
rectangle(ax,'Position',[0 0 cfg.nelx cfg.nely], ...
    'FaceColor',[0.96 0.96 0.96],'EdgeColor','k','LineWidth',1.2);
for y = -4:4:cfg.nely+4
    plot(ax,[-3 0],[y y+3],'k-','LineWidth',0.8);
end
plot(ax,[0 0],[0 cfg.nely],'k-','LineWidth',1.2);
arrowLength = 8;
for loadId = scenario.activeLoads
    xy = mesh.basisPlotXY(loadId,:);
    direction = mesh.basisDirections(loadId,:);
    delta = arrowLength*direction;
    quiver(ax,xy(1),xy(2),delta(1),delta(2),0, ...
        'Color',[0 0.25 0.8],'LineWidth',1.8,'MaxHeadSize',0.8);
    if abs(direction(2)) > 0
        labelXY = [xy(1)-4, xy(2)+0.72*delta(2)];
    else
        verticalOffset = -3;
        if xy(2) > cfg.nely/2, verticalOffset = 3; end
        labelXY = [xy(1)+0.72*delta(1), xy(2)+verticalOffset];
    end
    text(ax,labelXY(1),labelXY(2),sprintf('$F_%d$',loadId), ...
        'Interpreter','latex','FontName','Times New Roman','FontSize',18, ...
        'HorizontalAlignment','center','VerticalAlignment','middle');
end
xlim(ax,[-14 cfg.nelx+14]); ylim(ax,[-14 cfg.nely+14]);
set(ax,'YDir','reverse');
exportgraphics(fig,fullfile(cfg.outputDir,'mixed_load_configuration.pdf'), ...
    'ContentType','vector');
exportgraphics(fig,fullfile(cfg.outputDir,'mixed_load_configuration.png'), ...
    'Resolution',400);
close(fig);
end

function make_design_figures(cfg, mesh, results, scenarios)
fig = figure('Color','w','Visible','off','Position',[100 100 1200 380]);
t = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
for i = 1:2
    ax = nexttile(t);
    [~, ls] = post_process_smooth(results(i).xPhys, results(i).xRhoi, results(i).xTheta, cfg.m);
    close(gcf);
    post_process_streamline(results(i).xPhys, results(i).xRhoi, results(i).xTheta, cfg.m, ls, 0, ax);
    title(ax, {sprintf('%s, $N_f=%d$', strrep(scenarios(i).name, 'Mixed directions: ', ''), scenarios(i).Nf), ...
        sprintf('$\\mu_C=%.3f$, $\\sigma_C=%.3f$, $J=%.3f$', ...
        results(i).muC, results(i).sigmaC, results(i).J)}, ...
        'Interpreter', 'latex', 'FontSize', 24, 'FontName', 'Times New Roman', ...
        'FontWeight', 'normal');
end
exportgraphics(fig,fullfile(cfg.outputDir,'mixed_load_design_comparison.pdf'), ...
    'ContentType','vector');
exportgraphics(fig,fullfile(cfg.outputDir,'mixed_load_design_comparison.png'), ...
    'Resolution',400);
close(fig);
end

function plot_design_panel(ax, cfg, mesh, result, scenario, showLoads)
hold(ax,'on');
imagesc(ax,result.xPhys);
grayMap = repmat(linspace(1,0.82,256)',1,3);
colormap(ax,grayMap);
clim(ax,[0 1]);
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
    for loadId = scenario.activeLoads
        xy = mesh.basisPlotXY(loadId,:);
        xy(1) = max(1,min(cfg.nelx,xy(1)));
        xy(2) = max(1,min(cfg.nely,xy(2)));
        direction = mesh.basisDirections(loadId,:);
        quiver(ax,xy(1),xy(2),3.5*direction(1),3.5*direction(2),0, ...
            'Color',[0.75 0.05 0.05],'LineWidth',1.1,'MaxHeadSize',1.2);
    end
end
axis(ax,'equal'); axis(ax,'off');
xlim(ax,[-4 cfg.nelx+4]); ylim(ax,[-4 cfg.nely+4]);
set(ax,'YDir','reverse','FontName','Times New Roman');
title(ax,{sprintf('%s, $N_f=%d$',scenario.name,scenario.Nf), ...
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
ax = nexttile(t); hold(ax,'on');
Y = [T.SolveMedianSeconds,T.StatisticsMedianSeconds,T.SensitivityMedianSeconds];
bar(ax,T.Nf,Y,'stacked','LineWidth',0.8);
errorbar(ax,T.Nf,T.TotalMedianSeconds, ...
    T.TotalMedianSeconds-T.TotalQ1Seconds, ...
    T.TotalQ3Seconds-T.TotalMedianSeconds,'k.','LineWidth',0.9,'CapSize',5);
xlabel(ax,'Load-basis dimension, $N_f$','Interpreter','latex');
ylabel(ax,'Median online kernel time [s]');
legend(ax,{'factorization and solves','statistics and eigendecomposition', ...
    'sensitivities','interquartile range'},'Location','northwest','FontSize',8);
grid(ax,'on'); box(ax,'on');
title(ax,'(a) Online analysis and sensitivity','FontWeight','normal');
ax = nexttile(t); hold(ax,'on');
errorbar(ax,T.Nf,T.OfflineMedianSeconds, ...
    T.OfflineMedianSeconds-T.OfflineQ1Seconds, ...
    T.OfflineQ3Seconds-T.OfflineMedianSeconds,'o-','LineWidth',1.3, ...
    'MarkerFaceColor',[0.20 0.55 0.30],'Color',[0.20 0.55 0.30], ...
    'CapSize',5);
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
    'XTick',cfg.timingDimensions,'XLim',[0.5 max(cfg.timingDimensions)+0.5]);
exportgraphics(fig,fullfile(cfg.outputDir,'basis_dimension_scaling_1_to_8.pdf'), ...
    'ContentType','vector');
exportgraphics(fig,fullfile(cfg.outputDir,'basis_dimension_scaling_1_to_8.png'), ...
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
fprintf(fid,'Date: %s\n',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')));
fprintf(fid,'Mesh: %d x %d\n',cfg.nelx,cfg.nely);
fprintf(fid,'N_MC: %.0f\n',cfg.Nmc);
fprintf(fid,'Validation samples: %.0f\n',cfg.validationSamples);
fprintf(fid,'Base random seed: %d\n',cfg.baseSeed);
fprintf(fid,'Filter radius (elements): %.1f -> %.1f\n',cfg.rminStart,cfg.rminEnd);
fprintf(fid,'Timing dimensions: %s\n',mat2str(cfg.timingDimensions));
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

