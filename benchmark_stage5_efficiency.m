function output = benchmark_stage5_efficiency(mode)
%BENCHMARK_STAGE5_EFFICIENCY Quantitative evidence for efficiency comments.
%   This script performs two complementary studies without changing the
%   manuscript or response-letter files:
%     1. complete Moment-EVD optimizations for one representative case of
%        each numerical example, with measured component and total times;
%     2. a matched complete-optimization comparison between Moment-EVD and
%        direct finite-element Monte Carlo on the cantilever problem.
%
%   The complete-case study follows the production continuation schedules,
%   convergence test, material model, sensitivities, and MMA update. Plotting,
%   streamline reconstruction, and file I/O are excluded from timed regions.
%
%   Usage:
%       benchmark_stage5_efficiency('smoke')  % small verification run
%       benchmark_stage5_efficiency('full')   % manuscript-scale evidence

if nargin == 0
    mode = 'full';
end
if ~ismember(mode, {'smoke', 'full', 'matched_only'})
    error('Mode must be ''smoke'', ''full'', or ''matched_only''.');
end

root = fileparts(mfilename('fullpath'));
addpath(root);
dataMode = mode;
if strcmp(mode, 'matched_only')
    dataMode = 'full';
end
outdir = fullfile(root, ['Stage5_efficiency_' dataMode]);
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

cfg = study_configuration(dataMode);
meta = collect_environment_metadata();
save(fullfile(outdir, 'configuration.mat'), 'cfg', 'meta');

fprintf('==============================================================\n');
fprintf(' Stage-5 computational-efficiency study: %s mode\n', upper(mode));
fprintf(' MATLAB: %s\n', meta.matlab);
fprintf(' CPU: %s\n', strtrim(meta.cpu));
fprintf('==============================================================\n');

cases = representative_cases(cfg);
if strcmp(mode, 'matched_only')
    fullFile = fullfile(outdir, 'full_optimization_timing.csv');
    if ~exist(fullFile, 'file')
        error('The completed full-case timing table was not found: %s', fullFile);
    end
    fullTable = readtable(fullFile, 'TextType', 'string');
    fprintf('\nResuming with the matched complete-optimization comparison only.\n');
    matched = run_matched_cantilever_comparison(cases(1), cfg);
    matchedTable = matched_summary_table(matched, cfg);
    agreementTable = struct2table(matched.agreement);
    writetable(matchedTable, fullfile(outdir, 'matched_cantilever_optimization.csv'));
    writetable(agreementTable, fullfile(outdir, 'matched_cantilever_agreement.csv'));
    plot_full_case_timing(fullTable, outdir);
    plot_matched_comparison(matched, cfg, outdir);
    write_latex_tables(fullTable, matchedTable, agreementTable, outdir);
    output = struct('configuration', cfg, 'metadata', meta, ...
        'fullCases', fullTable, 'matched', matched, ...
        'matchedSummary', matchedTable, 'matchedAgreement', agreementTable);
    save(fullfile(outdir, 'stage5_efficiency_results.mat'), 'output', '-v7.3');
    fprintf('\nCompleted resumed study. Results were written to:\n  %s\n', outdir);
    return;
end

caseResults = repmat(empty_case_result(), numel(cases), 1);
allIterationRows = table();
allOfflineRows = table();

for icase = 1:numel(cases)
    c = cases(icase);
    fprintf('\n[%d/%d] %s\n', icase, numel(cases), c.name);
    [moments, offlineTimes] = measure_offline_moments(c, cfg);
    allOfflineRows = [allOfflineRows; offline_rows(c, cfg, offlineTimes)]; %#ok<AGROW>

    run = run_production_moment_optimization(c, moments, cfg);
    caseResults(icase) = summarize_case_run(c, run, offlineTimes, cfg);
    allIterationRows = [allIterationRows; iteration_rows(c, run)]; %#ok<AGROW>

    fprintf('  iterations: %d (%s)\n', run.iterations, run.termination);
    fprintf('  online optimization: %.3f s\n', run.onlineSeconds);
    fprintf('  mean sensitivity time: %.4f s/iteration\n', mean(run.timing.sensitivity));
end

fullTable = struct2table(caseResults);
writetable(fullTable, fullfile(outdir, 'full_optimization_timing.csv'));
writetable(allIterationRows, fullfile(outdir, 'iteration_timing_raw.csv'));
writetable(allOfflineRows, fullfile(outdir, 'offline_timing_raw.csv'));

fprintf('\nMatched complete-optimization comparison on the cantilever...\n');
matched = run_matched_cantilever_comparison(cases(1), cfg);
matchedTable = matched_summary_table(matched, cfg);
agreementTable = struct2table(matched.agreement);
writetable(matchedTable, fullfile(outdir, 'matched_cantilever_optimization.csv'));
writetable(agreementTable, fullfile(outdir, 'matched_cantilever_agreement.csv'));

plot_full_case_timing(fullTable, outdir);
plot_matched_comparison(matched, cfg, outdir);
write_latex_tables(fullTable, matchedTable, agreementTable, outdir);

output = struct('configuration', cfg, 'metadata', meta, ...
    'fullCases', fullTable, 'iterationTiming', allIterationRows, ...
    'offlineTiming', allOfflineRows, 'matched', matched, ...
    'matchedSummary', matchedTable, 'matchedAgreement', agreementTable);
save(fullfile(outdir, 'stage5_efficiency_results.mat'), 'output', '-v7.3');

fprintf('\nCompleted. Results were written to:\n  %s\n', outdir);
end

function cfg = study_configuration(mode)
cfg.mode = mode;
cfg.seed = 260914;
cfg.alphaDirect = 1.0;
cfg.m = 2;
cfg.nSub = 4;
cfg.penal = 3.0;
cfg.penalRho = 1.0;
cfg.eta = 0.5;
cfg.maxIterations = 600;
cfg.offlineSamples = 1e7;
cfg.offlineRepeats = 5;
cfg.offlineChunk = 20000;
cfg.directSamples = 1000;
cfg.directBatch = 100;
cfg.eigenTolerance = 1e-6;
if strcmp(mode, 'smoke')
    cfg.maxIterations = 12;
    cfg.offlineSamples = 10000;
    cfg.offlineRepeats = 2;
    cfg.offlineChunk = 2000;
    cfg.directSamples = 40;
    cfg.directBatch = 20;
end
end

function meta = collect_environment_metadata()
meta.matlab = version;
meta.computer = computer;
meta.created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
meta.threads = maxNumCompThreads;
[~, cpu] = system('powershell -NoProfile -Command "(Get-CimInstance Win32_Processor).Name"');
meta.cpu = strtrim(cpu);
end

function cases = representative_cases(cfg)
if strcmp(cfg.mode, 'full')
    meshes = [100 50; 120 180; 160 160];
else
    meshes = [20 10; 16 24; 20 20];
end

base = struct('name', '', 'shortName', '', 'type', '', 'nelx', 0, 'nely', 0, ...
    'volfrac', 0, 'alpha', 0, 'rminStart', 6, 'rminMin', 4, ...
    'fixedFilter', false, 'muH', NaN, 'sigmaH', NaN, ...
    'rhoH', NaN, 'sigmaTheta', NaN, 'sigmaF', NaN, 'passive', []);
cases = repmat(base, 3, 1);

cases(1) = base;
cases(1).name = 'Cantilever beam';
cases(1).shortName = 'Cantilever';
cases(1).type = 'cantilever';
cases(1).nelx = meshes(1, 1); cases(1).nely = meshes(1, 2);
cases(1).volfrac = 0.40; cases(1).alpha = 1.0;
cases(1).muH = 2.0; cases(1).sigmaH = 0.30; cases(1).rhoH = 0.0;

cases(2) = base;
cases(2).name = 'Column-type structure';
cases(2).shortName = 'Column';
cases(2).type = 'column';
cases(2).nelx = meshes(2, 1); cases(2).nely = meshes(2, 2);
cases(2).volfrac = 0.30; cases(2).alpha = 3.0;
cases(2).sigmaTheta = pi / 6;

cases(3) = base;
cases(3).name = 'L-shaped beam';
cases(3).shortName = 'L-shaped';
cases(3).type = 'lshape';
cases(3).nelx = meshes(3, 1); cases(3).nely = meshes(3, 2);
cases(3).volfrac = 0.30; cases(3).alpha = 1.0;
cases(3).fixedFilter = true; cases(3).rminStart = 6.0;
cases(3).sigmaTheta = pi / 6; cases(3).sigmaF = 0.20;
passive = false(cases(3).nely, cases(3).nelx);
passive(1:(cases(3).nely / 2), (cases(3).nelx / 2 + 1):cases(3).nelx) = true;
cases(3).passive = passive;
end

function [moments, times] = measure_offline_moments(c, cfg)
% Include random-number generation and reduction to second/fourth moments.
offline_moments(c, min(1000, cfg.offlineSamples), cfg.seed, cfg.offlineChunk);
times = zeros(cfg.offlineRepeats, 1);
moments = struct();
for i = 1:cfg.offlineRepeats
    t = tic;
    current = offline_moments(c, cfg.offlineSamples, cfg.seed + i, cfg.offlineChunk);
    times(i) = toc(t);
    if i == 1
        moments = current;
    end
    fprintf('  offline repeat %d/%d: %.4f s\n', i, cfg.offlineRepeats, times(i));
end
end

function moments = offline_moments(c, sampleCount, seed, chunkSize)
rng(seed, 'twister');
nf = load_basis_count(c.type);
sum2 = zeros(nf * nf, 1);
sum4 = zeros(nf * nf, nf * nf);
for first = 1:chunkSize:sampleCount
    count = min(chunkSize, sampleCount - first + 1);
    X = generate_load_coefficients(c, count);
    pairProducts = reshape(reshape(X, nf, 1, count) .* ...
        reshape(X, 1, nf, count), nf * nf, count);
    sum2 = sum2 + sum(pairProducts, 2);
    sum4 = sum4 + pairProducts * pairProducts';
end
moments.second = reshape(sum2 / sampleCount, nf, nf);
moments.fourth = reshape(sum4 / sampleCount, nf, nf, nf, nf);
moments.sampleCount = sampleCount;
end

function X = generate_load_coefficients(c, count)
switch c.type
    case 'cantilever'
        if abs(c.rhoH) < eps
            z1 = randn(1, count);
            z2 = randn(1, count);
        else
            z1 = randn(1, count);
            z2 = c.rhoH * z1 + sqrt(max(1 - c.rhoH^2, 0)) * randn(1, count);
        end
        h1 = max(c.muH + c.sigmaH * z1, 0);
        h2 = max(c.muH + c.sigmaH * z2, 0);
        X = [zeros(1, count); h1; zeros(1, count); -h2];
    case 'column'
        theta = -pi / 2 + c.sigmaTheta * randn(1, count);
        X = [cos(theta); sin(theta)];
    case 'lshape'
        h = 1 + c.sigmaF * randn(1, count);
        theta = -pi / 2 + c.sigmaTheta * randn(1, count);
        X = [h .* cos(theta); h .* sin(theta)];
    otherwise
        error('Unknown case type: %s', c.type);
end
end

function n = load_basis_count(type)
if strcmp(type, 'cantilever')
    n = 4;
else
    n = 2;
end
end

function run = run_production_moment_optimization(c, moments, cfg)
p = make_problem(c);
[D0, Dvoid] = init_material();
Kb = compute_K_basis();
candidates = generate_candidates(D0, cfg.nSub);

xTopo = 0.5 * ones(c.nely, c.nelx);
xRhoi = 0.5 * ones(c.nely, c.nelx, cfg.m);
xTheta = zeros(c.nely, c.nelx);
if strcmp(c.type, 'lshape')
    xTopo(c.passive) = 0.001;
end

history.J = zeros(cfg.maxIterations, 1);
history.mu = zeros(cfg.maxIterations, 1);
history.sigma = zeros(cfg.maxIterations, 1);
history.volume = zeros(cfg.maxIterations, 1);
timing.assembly = zeros(cfg.maxIterations, 1);
timing.fea = zeros(cfg.maxIterations, 1);
timing.statistics = zeros(cfg.maxIterations, 1);
timing.sensitivity = zeros(cfg.maxIterations, 1);
timing.mma = zeros(cfg.maxIterations, 1);
timing.iteration = zeros(cfg.maxIterations, 1);

mmaState = struct();
rminCurrent = c.rminStart;
fixedFilterSeconds = 0;
H = []; Hs = [];
onlineTimer = tic;
if c.fixedFilter
    t = tic;
    [H, Hs] = prepare_filter(c.nelx, c.nely, c.rminStart);
    fixedFilterSeconds = toc(t);
end

termination = 'maximum iterations';
for iter = 1:cfg.maxIterations
    iterTimer = tic;
    beta = min(8.0, 1.0 + 7.0 * ((iter - 1) / 100));

    t = tic;
    if ~c.fixedFilter
        rminCurrent = max(c.rminMin, rminCurrent * 0.99);
        [H, Hs] = prepare_filter(c.nelx, c.nely, rminCurrent);
    end
    [xTilde, xPhys] = filter_variables(xTopo, H, Hs, beta, cfg.eta);
    if strcmp(c.type, 'lshape')
        xTilde(c.passive) = 0.001;
        xPhys(c.passive) = 0.001;
    end
    sK = compute_element_stiffness(xPhys, xRhoi, xTheta, candidates, ...
        Dvoid, cfg.penal, cfg.penalRho, Kb);
    K = sparse(p.Iar(:, 1), p.Iar(:, 2), sK, p.ndof, p.ndof);
    K = (K + K') / 2;
    Kfree = K(p.free, p.free);
    timing.assembly(iter) = toc(t);

    t = tic;
    factor = decomposition(Kfree, 'chol');
    Ub = zeros(p.ndof, p.nf);
    Ub(p.free, :) = factor \ full(p.Fbasis(p.free, :));
    timing.fea(iter) = toc(t);

    t = tic;
    Cb = Ub' * p.Fbasis;
    Cb = (Cb + Cb') / 2;
    [muC, sigmaC, W] = robust_moment_weights(moments, Cb, c.alpha);
    [Q, Lambda] = eig((W + W') / 2);
    lambda = diag(Lambda);
    Ueq = Ub * Q;
    timing.statistics(iter) = toc(t);

    t = tic;
    dcTopoPhys = zeros(c.nely, c.nelx);
    dcRhoi = zeros(c.nely, c.nelx, cfg.m);
    dcTheta = zeros(c.nely, c.nelx);
    for imode = 1:numel(lambda)
        if abs(lambda(imode)) > cfg.eigenTolerance
            [gTopo, gRhoi, gTheta] = compute_sensitivities(xPhys, xRhoi, ...
                xTheta, Ueq(:, imode), p.edofMat, candidates, Dvoid, ...
                cfg.penal, cfg.penalRho, Kb);
            dcTopoPhys = dcTopoPhys + lambda(imode) * gTopo;
            dcRhoi = dcRhoi + lambda(imode) * gRhoi;
            dcTheta = dcTheta + lambda(imode) * gTheta;
        end
    end
    if strcmp(c.type, 'lshape')
        dcTopoPhys(c.passive) = 0;
    end
    dcTopo = filter_sensitivities(dcTopoPhys, xTilde, H, Hs, beta, cfg.eta);
    [volume, dvTopo, dvRhoi, dvTheta] = compute_volume_constraints( ...
        xPhys, xTilde, H, Hs, beta, cfg.eta, cfg.m);
    timing.sensitivity(iter) = toc(t) + timing.statistics(iter);

    J = muC + c.alpha * sigmaC;
    history.J(iter) = J;
    history.mu(iter) = muC;
    history.sigma(iter) = sigmaC;
    history.volume(iter) = volume;

    t = tic;
    [xTopo, xRhoi, xTheta, mmaState] = update_variables_mma( ...
        xTopo, xRhoi, xTheta, dcTopo, dcRhoi, dcTheta, ...
        volume, dvTopo, dvRhoi, dvTheta, c.volfrac, cfg.nSub, ...
        iter, mmaState, J);
    if strcmp(c.type, 'lshape')
        xTopo(c.passive) = 0.001;
    end
    timing.mma(iter) = toc(t);

    [isConverged, errorValue] = check_convergence(history.J);
    timing.iteration(iter) = toc(iterTimer);
    if mod(iter, 20) == 0 || iter == 1 || isConverged
        fprintf('  it=%3d J=%11.5f mu=%11.5f sigma=%10.5f V=%.5f err=%.3e\n', ...
            iter, J, muC, sigmaC, volume, errorValue);
    end
    if isConverged
        termination = 'converged';
        break;
    end
end
onlineSeconds = toc(onlineTimer);

fields = fieldnames(history);
for i = 1:numel(fields)
    history.(fields{i}) = history.(fields{i})(1:iter);
end
fields = fieldnames(timing);
for i = 1:numel(fields)
    timing.(fields{i}) = timing.(fields{i})(1:iter);
end

run = struct('iterations', iter, 'termination', termination, ...
    'onlineSeconds', onlineSeconds, 'fixedFilterSeconds', fixedFilterSeconds, ...
    'history', history, 'timing', timing, 'finalJ', history.J(end), ...
    'finalMu', history.mu(end), 'finalSigma', history.sigma(end), ...
    'finalVolume', history.volume(end), 'xTopo', xTopo, ...
    'xRhoi', xRhoi, 'xTheta', xTheta);
end

function p = make_problem(c)
nx = c.nelx; ny = c.nely;
p.ndof = 2 * (nx + 1) * (ny + 1);
nodes = reshape(1:(nx + 1) * (ny + 1), ny + 1, nx + 1);

switch c.type
    case 'cantilever'
        fixedNodes = nodes(:, 1);
        topRight = nodes(1, end);
        bottomRight = nodes(end, end);
        p.Fbasis = sparse([2 * topRight - 1, 2 * topRight, ...
            2 * bottomRight - 1, 2 * bottomRight], 1:4, ones(1, 4), p.ndof, 4);
    case 'column'
        fixedNodes = nodes(end, :);
        loadNode = nodes(1, round(nx / 2) + 1);
        p.Fbasis = sparse([2 * loadNode - 1, 2 * loadNode], 1:2, ...
            ones(1, 2), p.ndof, 2);
    case 'lshape'
        fixedNodes = nodes(1, 1:(nx / 2 + 1));
        loadNode = nodes(round(ny * 0.75) + 1, end);
        p.Fbasis = sparse([2 * loadNode - 1, 2 * loadNode], 1:2, ...
            ones(1, 2), p.ndof, 2);
    otherwise
        error('Unknown case type: %s', c.type);
end

fixedDofs = [2 * fixedNodes(:) - 1; 2 * fixedNodes(:)];
p.free = setdiff((1:p.ndof)', fixedDofs);
p.nf = size(p.Fbasis, 2);
edofVec = reshape(2 * nodes(1:end-1, 1:end-1) + 1, nx * ny, 1);
p.edofMat = repmat(edofVec, 1, 8) + ...
    repmat([0 1 2 * ny + [2 3 0 1] -2 -1], nx * ny, 1);
iK = reshape(kron(p.edofMat, ones(8, 1))', 64 * nx * ny, 1);
jK = reshape(kron(p.edofMat, ones(1, 8))', 64 * nx * ny, 1);
p.Iar = [iK, jK];
end

function [muC, sigmaC, W] = robust_moment_weights(moments, Cb, alpha)
nf = size(Cb, 1);
muC = sum(moments.second .* Cb, 'all');
variance = 0;
Wvariance = zeros(nf, nf);
for i = 1:nf
    for j = 1:nf
        for k = 1:nf
            for l = 1:nf
                covarianceMoment = moments.fourth(i, j, k, l) - ...
                    moments.second(i, j) * moments.second(k, l);
                variance = variance + covarianceMoment * Cb(i, j) * Cb(k, l);
                Wvariance(i, j) = Wvariance(i, j) + covarianceMoment * Cb(k, l);
            end
        end
    end
end
sigmaC = sqrt(max(variance, 0));
if sigmaC > 1e-14
    W = moments.second + (alpha / sigmaC) * Wvariance;
else
    W = moments.second;
end
W = (W + W') / 2;
end

function result = summarize_case_run(c, run, offlineTimes, cfg)
ne = c.nelx * c.nely;
activeElements = ne;
if strcmp(c.type, 'lshape')
    activeElements = nnz(~c.passive);
end
numberVariables = ne * (cfg.m + 2); % Actual vector passed to MMA.
meanIteration = mean(run.timing.iteration);
meanSensitivity = mean(run.timing.sensitivity);
meanFEA = mean(run.timing.fea);
result = empty_case_result();
result.Example = string(c.name);
result.Mesh = string(sprintf('%d x %d', c.nelx, c.nely));
result.Elements = ne;
result.ActiveElements = activeElements;
result.DesignVariables = numberVariables;
result.LoadBases = load_basis_count(c.type);
result.FactorizationsPerIteration = 1;
result.RightHandSidesPerIteration = load_basis_count(c.type);
result.Iterations = run.iterations;
result.Termination = string(run.termination);
result.OfflineMomentMedian_s = median(offlineTimes);
result.OfflineMomentMin_s = min(offlineTimes);
result.OfflineMomentMax_s = max(offlineTimes);
result.MeanSensitivity_s_per_iter = meanSensitivity;
result.MeanFEA_s_per_iter = meanFEA;
result.MeanIteration_s = meanIteration;
result.OnlineOptimization_s = run.onlineSeconds;
result.TotalIncludingOffline_s = run.onlineSeconds + median(offlineTimes);
result.FinalObjective = run.finalJ;
result.FinalMeanCompliance = run.finalMu;
result.FinalStdCompliance = run.finalSigma;
result.FinalVolumeFraction = run.finalVolume;
end

function result = empty_case_result()
result = struct('Example', "", 'Mesh', "", 'Elements', 0, 'ActiveElements', 0, ...
    'DesignVariables', 0, 'LoadBases', 0, 'FactorizationsPerIteration', 0, ...
    'RightHandSidesPerIteration', 0, 'Iterations', 0, 'Termination', "", ...
    'OfflineMomentMedian_s', 0, 'OfflineMomentMin_s', 0, ...
    'OfflineMomentMax_s', 0, 'MeanSensitivity_s_per_iter', 0, ...
    'MeanFEA_s_per_iter', 0, 'MeanIteration_s', 0, ...
    'OnlineOptimization_s', 0, 'TotalIncludingOffline_s', 0, ...
    'FinalObjective', 0, 'FinalMeanCompliance', 0, ...
    'FinalStdCompliance', 0, 'FinalVolumeFraction', 0);
end

function T = offline_rows(c, cfg, times)
n = numel(times);
T = table(repmat(string(c.name), n, 1), repmat(cfg.offlineSamples, n, 1), ...
    (1:n)', times(:), 'VariableNames', ...
    {'Example', 'Samples', 'Repeat', 'Seconds'});
end

function T = iteration_rows(c, run)
n = run.iterations;
other = run.timing.iteration - run.timing.assembly - run.timing.fea ...
    - run.timing.sensitivity - run.timing.mma;
T = table(repmat(string(c.name), n, 1), (1:n)', ...
    run.timing.assembly, run.timing.fea, run.timing.statistics, ...
    run.timing.sensitivity, run.timing.mma, other, run.timing.iteration, ...
    run.history.J, run.history.mu, run.history.sigma, run.history.volume, ...
    'VariableNames', {'Example', 'Iteration', 'Assembly_s', 'FEA_s', ...
    'StatisticsEVD_s', 'SensitivityTotal_s', 'MMA_s', 'Other_s', ...
    'IterationTotal_s', 'Objective', 'MeanCompliance', ...
    'StdCompliance', 'VolumeFraction'});
end

function matched = run_matched_cantilever_comparison(c, cfg)
rng(cfg.seed + 700, 'twister');
X = generate_load_coefficients(c, cfg.directSamples);
moments = moments_from_samples(X);

initialMoment = evaluate_matched_initial_state(c, X, moments, cfg, 'moment');
initialDirect = evaluate_matched_initial_state(c, X, moments, cfg, 'direct');
agreement.InitialObjectiveRelativeError = abs(initialMoment.J - initialDirect.J) / ...
    max(abs(initialMoment.J), eps);
agreement.InitialGradientRelativeError = norm(initialMoment.gradient - initialDirect.gradient) / ...
    max(norm(initialMoment.gradient), eps);
assert(agreement.InitialObjectiveRelativeError < 1e-10, ...
    'Matched initial objective comparison failed.');
assert(agreement.InitialGradientRelativeError < 1e-8, ...
    'Matched initial gradient comparison failed.');

momentRun = run_matched_optimizer(c, X, moments, cfg, 'moment');
directRun = run_matched_optimizer(c, X, moments, cfg, 'direct');
agreement.FinalObjectiveRelativeDifference = abs(momentRun.finalJ - directRun.finalJ) / ...
    max(abs(momentRun.finalJ), eps);
agreement.FinalMeanRelativeDifference = abs(momentRun.finalMu - directRun.finalMu) / ...
    max(abs(momentRun.finalMu), eps);
agreement.FinalStdRelativeDifference = abs(momentRun.finalSigma - directRun.finalSigma) / ...
    max(abs(momentRun.finalSigma), eps);
agreement.FinalTopologyRelativeDifference = norm(momentRun.xTopo(:) - directRun.xTopo(:)) / ...
    max(norm(momentRun.xTopo(:)), eps);
agreement.FinalSubintervalRelativeDifference = norm(momentRun.xRhoi(:) - directRun.xRhoi(:)) / ...
    max(norm(momentRun.xRhoi(:)), eps);
agreement.FinalAngleRelativeDifference = norm(momentRun.xTheta(:) - directRun.xTheta(:)) / ...
    max(norm(momentRun.xTheta(:)), eps);
agreement.IterationDifference = directRun.iterations - momentRun.iterations;

matched = struct('moment', momentRun, 'direct', directRun, ...
    'agreement', agreement, 'sampleCount', cfg.directSamples);
end

function out = evaluate_matched_initial_state(c, X, moments, cfg, method)
p = make_problem(c);
[D0, Dvoid] = init_material();
Kb = compute_K_basis();
candidates = generate_candidates(D0, cfg.nSub);
xTopo = 0.5 * ones(c.nely, c.nelx);
xRhoi = 0.5 * ones(c.nely, c.nelx, cfg.m);
xTheta = zeros(c.nely, c.nelx);
rmin = max(c.rminMin, c.rminStart * 0.99);
[H, Hs] = prepare_filter(c.nelx, c.nely, rmin);
state = build_matched_state(p, xTopo, xRhoi, xTheta, H, Hs, 1.0, ...
    candidates, Dvoid, Kb, cfg);
out = matched_objective_gradient(method, state, c, p, X, moments, H, Hs, ...
    1.0, cfg);
end

function run = run_matched_optimizer(c, X, moments, cfg, method)
p = make_problem(c);
[D0, Dvoid] = init_material();
Kb = compute_K_basis();
candidates = generate_candidates(D0, cfg.nSub);
xTopo = 0.5 * ones(c.nely, c.nelx);
xRhoi = 0.5 * ones(c.nely, c.nelx, cfg.m);
xTheta = zeros(c.nely, c.nelx);
mmaState = struct();
rmin = c.rminStart;
Jhistory = zeros(cfg.maxIterations, 1);
muhistory = zeros(cfg.maxIterations, 1);
sigmahistory = zeros(cfg.maxIterations, 1);
volumehistory = zeros(cfg.maxIterations, 1);
iterationTimes = zeros(cfg.maxIterations, 1);
termination = 'maximum iterations';

timer = tic;
for iter = 1:cfg.maxIterations
    iterTimer = tic;
    beta = min(8.0, 1.0 + 7.0 * ((iter - 1) / 100));
    rmin = max(c.rminMin, rmin * 0.99);
    [H, Hs] = prepare_filter(c.nelx, c.nely, rmin);
    state = build_matched_state(p, xTopo, xRhoi, xTheta, H, Hs, beta, ...
        candidates, Dvoid, Kb, cfg);
    eval = matched_objective_gradient(method, state, c, p, X, moments, ...
        H, Hs, beta, cfg);
    [volume, dvTopo, dvRhoi, dvTheta] = compute_volume_constraints( ...
        state.xPhys, state.xTilde, H, Hs, beta, cfg.eta, cfg.m);
    [xTopo, xRhoi, xTheta, mmaState] = update_variables_mma( ...
        xTopo, xRhoi, xTheta, eval.gTopo, eval.gRhoi, eval.gTheta, ...
        volume, dvTopo, dvRhoi, dvTheta, c.volfrac, cfg.nSub, ...
        iter, mmaState, eval.J);
    Jhistory(iter) = eval.J;
    muhistory(iter) = eval.mu;
    sigmahistory(iter) = eval.sigma;
    volumehistory(iter) = volume;
    [isConverged, errorValue] = check_convergence(Jhistory);
    iterationTimes(iter) = toc(iterTimer);
    if mod(iter, 20) == 0 || iter == 1 || isConverged
        fprintf('  %s it=%3d J=%11.5f err=%.3e\n', method, iter, eval.J, errorValue);
    end
    if isConverged
        termination = 'converged';
        break;
    end
end

run = struct('method', method, 'iterations', iter, 'termination', termination, ...
    'onlineSeconds', toc(timer), 'meanIterationSeconds', mean(iterationTimes(1:iter)), ...
    'Jhistory', Jhistory(1:iter), 'muhistory', muhistory(1:iter), ...
    'sigmahistory', sigmahistory(1:iter), 'volumehistory', volumehistory(1:iter), ...
    'finalJ', Jhistory(iter), 'finalMu', muhistory(iter), ...
    'finalSigma', sigmahistory(iter), 'xTopo', xTopo, ...
    'xRhoi', xRhoi, 'xTheta', xTheta);
end

function state = build_matched_state(p, xTopo, xRhoi, xTheta, H, Hs, ...
    beta, candidates, Dvoid, Kb, cfg)
[xTilde, xPhys] = filter_variables(xTopo, H, Hs, beta, cfg.eta);
sK = compute_element_stiffness(xPhys, xRhoi, xTheta, candidates, ...
    Dvoid, cfg.penal, cfg.penalRho, Kb);
K = sparse(p.Iar(:, 1), p.Iar(:, 2), sK, p.ndof, p.ndof);
K = (K + K') / 2;
state.factor = decomposition(K(p.free, p.free), 'chol');
state.derivatives = derivative_cache(xPhys, xRhoi, xTheta, candidates, Dvoid, Kb, cfg);
state.xTilde = xTilde;
state.xPhys = xPhys;
end

function out = matched_objective_gradient(method, state, c, p, X, moments, ...
    H, Hs, beta, cfg)
ne = c.nelx * c.nely;
switch method
    case 'moment'
        Ub = zeros(p.ndof, p.nf);
        Ub(p.free, :) = state.factor \ full(p.Fbasis(p.free, :));
        Cb = Ub' * p.Fbasis;
        Cb = (Cb + Cb') / 2;
        [muC, sigmaC, W] = robust_moment_weights(moments, Cb, c.alpha);
        [Q, Lambda] = eig((W + W') / 2);
        Ueq = Ub * Q;
        gradient = element_energies(Ueq, p, state.derivatives) * diag(Lambda);
    case 'direct'
        N = size(X, 2);
        sumC = 0; sumC2 = 0;
        sumG = zeros(4 * ne, 1);
        sumCG = zeros(4 * ne, 1);
        for first = 1:cfg.directBatch:N
            idx = first:min(N, first + cfg.directBatch - 1);
            F = p.Fbasis * X(:, idx);
            U = zeros(p.ndof, numel(idx));
            U(p.free, :) = state.factor \ full(F(p.free, :));
            compliance = sum(F .* U, 1);
            G = element_energies(U, p, state.derivatives);
            sumC = sumC + sum(compliance);
            sumC2 = sumC2 + sum(compliance .^ 2);
            sumG = sumG + sum(G, 2);
            sumCG = sumCG + G * compliance';
        end
        muC = sumC / N;
        sigmaC = sqrt(max(sumC2 / N - muC^2, 0));
        meanG = sumG / N;
        gradient = meanG + c.alpha / sigmaC * (sumCG / N - muC * meanG);
    otherwise
        error('Unknown matched method: %s', method);
end

gTopoPhys = reshape(gradient(1:ne), c.nely, c.nelx);
gTopo = filter_sensitivities(gTopoPhys, state.xTilde, H, Hs, beta, cfg.eta);
gRhoi = reshape(gradient(ne + (1:2 * ne)), c.nely, c.nelx, cfg.m);
gTheta = reshape(gradient(3 * ne + (1:ne)), c.nely, c.nelx);
out = struct('J', muC + c.alpha * sigmaC, 'mu', muC, 'sigma', sigmaC, ...
    'gradient', [gTopo(:); gRhoi(:); gTheta(:)], ...
    'gTopo', gTopo, 'gRhoi', gRhoi, 'gTheta', gTheta);
end

function moments = moments_from_samples(X)
nf = size(X, 1); N = size(X, 2);
pairProducts = reshape(reshape(X, nf, 1, N) .* reshape(X, 1, nf, N), nf * nf, N);
moments.second = reshape(mean(pairProducts, 2), nf, nf);
moments.fourth = reshape(pairProducts * pairProducts' / N, nf, nf, nf, nf);
moments.sampleCount = N;
end

function derivatives = derivative_cache(xPhys, xRhoi, xTheta, candidates, Dvoid, Kb, cfg)
[nely, nelx, m] = size(xRhoi);
ne = nely * nelx;
derivatives = zeros(8, 8, ne, m + 2);
makeK = @(D) D(1, 1) * Kb(:, :, 1) + D(2, 2) * Kb(:, :, 2) + ...
    D(3, 3) * Kb(:, :, 3) + D(1, 2) * Kb(:, :, 4) + ...
    D(1, 3) * Kb(:, :, 5) + D(2, 3) * Kb(:, :, 6);
Kvoid = makeK(Dvoid);
r = reshape(xRhoi, ne, m);
theta = xTheta(:);
rho = xPhys(:);
for e = 1:ne
    Dn = zeros(3); dDn = zeros(3, 3, m);
    for k = 1:numel(candidates)
        bits = dec2bin(k - 1, m);
        factors = zeros(1, m); derivativesOfFactors = zeros(1, m);
        for v = 1:m
            rv = r(e, v);
            rp = rv^cfg.penalRho;
            drp = cfg.penalRho * rv^(max(cfg.penalRho - 1, 0));
            if bits(v) == '0'
                factors(v) = 1 - rp; derivativesOfFactors(v) = -drp;
            else
                factors(v) = rp; derivativesOfFactors(v) = drp;
            end
        end
        Dn = Dn + prod(factors) * candidates{k};
        for v = 1:m
            other = factors; other(v) = 1;
            dDn(:, :, v) = dDn(:, :, v) + ...
                derivativesOfFactors(v) * prod(other) * candidates{k};
        end
    end
    th = theta(e); ct = cos(th); st = sin(th);
    T = [ct^2 st^2 0.5 * sin(2 * th); st^2 ct^2 -0.5 * sin(2 * th); ...
        -sin(2 * th) sin(2 * th) cos(2 * th)];
    dT = [-sin(2 * th) sin(2 * th) cos(2 * th); ...
        sin(2 * th) -sin(2 * th) -cos(2 * th); ...
        -2 * cos(2 * th) 2 * cos(2 * th) -2 * sin(2 * th)];
    DDcp = T' * Dn * T;
    derivatives(:, :, e, 1) = cfg.penal * rho(e)^(cfg.penal - 1) * ...
        (makeK(DDcp) - Kvoid);
    for v = 1:m
        derivatives(:, :, e, 1 + v) = rho(e)^cfg.penal * makeK(T' * dDn(:, :, v) * T);
    end
    dDtheta = dT' * Dn * T + T' * Dn * dT;
    derivatives(:, :, e, m + 2) = rho(e)^cfg.penal * makeK(dDtheta);
end
end

function G = element_energies(U, p, derivatives)
numberResponses = size(U, 2);
ne = size(p.edofMat, 1);
numberBlocks = size(derivatives, 4);
elementU = reshape(U(p.edofMat', :), 8, ne, numberResponses);
elementU = permute(elementU, [1 3 2]);
G = zeros(ne * numberBlocks, numberResponses);
for block = 1:numberBlocks
    values = -sum(elementU .* pagemtimes(derivatives(:, :, :, block), elementU), 1);
    G((block - 1) * ne + (1:ne), :) = ...
        reshape(permute(values, [3 2 1]), ne, numberResponses);
end
end

function T = matched_summary_table(matched, cfg)
methods = ["Moment-EVD"; "Direct FE Monte Carlo"];
runs = {matched.moment; matched.direct};
iterations = zeros(2, 1); meanIteration = zeros(2, 1); total = zeros(2, 1);
finalJ = zeros(2, 1); finalMu = zeros(2, 1); finalSigma = zeros(2, 1);
termination = strings(2, 1);
for i = 1:2
    r = runs{i};
    iterations(i) = r.iterations;
    meanIteration(i) = r.meanIterationSeconds;
    total(i) = r.onlineSeconds;
    finalJ(i) = r.finalJ; finalMu(i) = r.finalMu; finalSigma(i) = r.finalSigma;
    termination(i) = string(r.termination);
end
T = table(methods, repmat(cfg.directSamples, 2, 1), iterations, termination, ...
    meanIteration, total, finalJ, finalMu, finalSigma, ...
    'VariableNames', {'Method', 'ResponseSamples', 'Iterations', 'Termination', ...
    'MeanIteration_s', 'OnlineOptimization_s', 'FinalObjective', ...
    'FinalMeanCompliance', 'FinalStdCompliance'});
end

function plot_full_case_timing(T, outdir)
colors = [0.00 0.45 0.70; 0.90 0.62 0.00; 0.00 0.62 0.45; 0.80 0.47 0.65];
components = [T.MeanIteration_s - T.MeanFEA_s_per_iter - ...
    T.MeanSensitivity_s_per_iter, T.MeanFEA_s_per_iter, ...
    T.MeanSensitivity_s_per_iter];
components(:, 1) = max(components(:, 1), 0);
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
    'Position', [2 2 18 7.4]);
ax1 = subplot(1, 2, 1);
b = bar(ax1, components, 'stacked', 'BarWidth', 0.64);
for i = 1:numel(b), b(i).FaceColor = colors(i, :); end
set(ax1, 'XTickLabel', {'Cantilever', 'Column', 'L-shaped'});
ylabel(ax1, 'Mean time per iteration (s)');
legend(ax1, {'Assembly, filtering, and MMA', 'Basis-load FEA', ...
    'Statistics and sensitivities'}, 'Location', 'northwest', 'Box', 'off');
title(ax1, '(a) Online iteration cost', 'FontWeight', 'normal');

ax2 = subplot(1, 2, 2);
bar(ax2, T.OnlineOptimization_s, 0.62, 'FaceColor', colors(1, :));
set(ax2, 'XTickLabel', {'Cantilever', 'Column', 'L-shaped'});
ylabel(ax2, 'Complete online optimization time (s)');
title(ax2, '(b) Complete Moment-EVD runs', 'FontWeight', 'normal');
for ax = [ax1 ax2]
    set(ax, 'FontName', 'Times New Roman', 'FontSize', 8.5, ...
        'LineWidth', 0.75, 'Box', 'on');
    grid(ax, 'on'); ax.GridAlpha = 0.15;
end
exportgraphics(fig, fullfile(outdir, 'full_optimization_timing.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(outdir, 'full_optimization_timing.png'), 'Resolution', 500);
close(fig);
end

function plot_matched_comparison(matched, cfg, outdir)
colors = [0.00 0.45 0.70; 0.84 0.37 0.00];
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
    'Position', [2 2 18 7.4]);
ax1 = subplot(1, 2, 1); hold(ax1, 'on');
plot(ax1, 1:matched.moment.iterations, matched.moment.Jhistory, '-', ...
    'Color', colors(1, :), 'LineWidth', 1.15, 'DisplayName', 'Moment-EVD');
plot(ax1, 1:matched.direct.iterations, matched.direct.Jhistory, '--', ...
    'Color', colors(2, :), 'LineWidth', 1.05, 'DisplayName', 'Direct FE Monte Carlo');
xlabel(ax1, 'Iteration'); ylabel(ax1, 'Robust objective');
title(ax1, sprintf('(a) Matched optimization, N_{MC} = %d', cfg.directSamples), ...
    'FontWeight', 'normal', 'Interpreter', 'tex');
legend(ax1, 'Location', 'best', 'Box', 'off');

ax2 = subplot(1, 2, 2);
times = [matched.moment.onlineSeconds, matched.direct.onlineSeconds];
bar(ax2, times, 0.58, 'FaceColor', 'flat');
ax2.Children.CData = colors;
set(ax2, 'XTickLabel', {'Moment-EVD', 'Direct FE MC'});
ylabel(ax2, 'Complete online optimization time (s)');
title(ax2, '(b) Measured wall-clock time', 'FontWeight', 'normal');
for i = 1:2
    text(ax2, i, times(i), sprintf(' %.2f s', times(i)), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontName', 'Times New Roman', 'FontSize', 8);
end
ylim(ax2, [0, max(times) * 1.16]);

for ax = [ax1 ax2]
    set(ax, 'FontName', 'Times New Roman', 'FontSize', 8.5, ...
        'LineWidth', 0.75, 'Box', 'on');
    grid(ax, 'on'); ax.GridAlpha = 0.15;
end
exportgraphics(fig, fullfile(outdir, 'matched_cantilever_optimization.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(outdir, 'matched_cantilever_optimization.png'), 'Resolution', 500);
close(fig);
end

function write_latex_tables(fullTable, matchedTable, agreementTable, outdir)
fid = fopen(fullfile(outdir, 'latex_table_rows.txt'), 'w');
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, '%% Full representative optimization rows\n');
for i = 1:height(fullTable)
    fprintf(fid, '%s & %s & %d & %d & 1 + %d RHS & %d & %.3f & %.4f & %.4f & %.2f & %.2f \\\\\n', ...
        fullTable.Example(i), fullTable.Mesh(i), fullTable.DesignVariables(i), ...
        fullTable.LoadBases(i), fullTable.RightHandSidesPerIteration(i), ...
        fullTable.Iterations(i), fullTable.OfflineMomentMedian_s(i), ...
        fullTable.MeanSensitivity_s_per_iter(i), fullTable.MeanIteration_s(i), ...
        fullTable.OnlineOptimization_s(i), fullTable.TotalIncludingOffline_s(i));
end
fprintf(fid, '\n%% Matched cantilever complete-optimization rows\n');
for i = 1:height(matchedTable)
    fprintf(fid, '%s & %d & %d & %.4f & %.2f & %.8g \\\\\n', ...
        matchedTable.Method(i), matchedTable.ResponseSamples(i), ...
        matchedTable.Iterations(i), matchedTable.MeanIteration_s(i), ...
        matchedTable.OnlineOptimization_s(i), matchedTable.FinalObjective(i));
end
fprintf(fid, '\n%% Agreement metrics\n');
names = agreementTable.Properties.VariableNames;
for i = 1:numel(names)
    fprintf(fid, '%s = %.12g\n', names{i}, agreementTable.(names{i})(1));
end
end
