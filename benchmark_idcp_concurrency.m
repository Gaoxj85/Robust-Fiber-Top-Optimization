function output = benchmark_idcp_concurrency(mode)
%BENCHMARK_IDCP_CONCURRENCY Controlled evidence for reviewer comments.
%
%   benchmark_idcp_concurrency('smoke') performs a short implementation test.
%   benchmark_idcp_concurrency('screen') performs medium-size screening runs.
%   benchmark_idcp_concurrency('paper') performs the manuscript-scale study.
%   benchmark_idcp_concurrency('movecheck') checks the direct-angle move limit.
%   benchmark_idcp_concurrency('replot') regenerates figures from saved data.
%
% The study uses one column-type problem with directional load uncertainty
% throughout. All comparisons share the material model, load moments, filter
% continuation, projection continuation, MMA constants, and convergence test.
% Three questions are addressed:
%   1. sensitivity of the IDCP subdivision parameter m;
%   2. initialization sensitivity of IDCP and direct-angle parameterizations;
%   3. concurrent versus sequential and nominal-principal-stress designs.

if nargin < 1 || isempty(mode)
    mode = 'screen';
end
if mode == "asymmetrycheck"
    root = fileparts(mfilename('fullpath'));
    addpath(root);
    loaded = load(fullfile(root, 'IDCP_concurrency_paper', ...
        'idcp_concurrency_results.mat'), 'output');
    output = check_asymmetry_diagnostic(loaded.output, root);
    return;
end
validModes = ["smoke", "screen", "paper", "movecheck", "replot", "asymmetrycheck", "study_a", "plot_m"];
if ~any(mode == validModes)
    error(['Unknown mode "%s". Use smoke, screen, paper, movecheck, ' ...
        'replot, study_a, or plot_m.'], mode);
end

if mode == "plot_m"
    root = fileparts(mfilename('fullpath'));
    addpath(root);
    outdir = fullfile(root, 'IDCP_concurrency_paper');
    dataFile = fullfile(outdir, 'idcp_concurrency_results.mat');
    if ~exist(dataFile, 'file')
        error('Saved result file not found: %s', dataFile);
    end
    loaded = load(dataFile, 'output');
    plot_m_sensitivity(loaded.output, outdir);
    fprintf('plot_m completed successfully.\n');
    return;
end

if mode == "study_a"
    root = fileparts(mfilename('fullpath'));
    addpath(root);
    cfg = study_configuration('paper');
    outdir = fullfile(root, cfg.outputFolder);
    dataFile = fullfile(outdir, 'idcp_concurrency_results.mat');
    if ~exist(dataFile, 'file')
        error('Saved result file not found: %s', dataFile);
    end
    loaded = load(dataFile, 'output');
    output = loaded.output;
    moments = output.moments;
    
    mProblem = column_problem(cfg.mMesh(1), cfg.mMesh(2), cfg);
    mValues = cfg.mValues;
    mRows = repmat(empty_summary_row(), numel(mValues), 1);
    mRuns = cell(numel(mValues), 1);
    
    for i = 1:numel(mValues)
        m = mValues(i);
        fprintf('\n============================================================\n');
        fprintf('[Study A] Concurrent IDCP, m=%d (%d sub-intervals)\n', m, 2^m);
        fprintf('============================================================\n');
        options = solver_options(cfg, 'idcp', m, true, true);
        initial = mirrored_vertical_initial(mProblem, m);
        run = solve_column(mProblem, moments, options, initial, cfg);
        mRuns{i} = run;
        mRows(i) = summarize_run(sprintf('IDCP, m=%d', m), 'm sensitivity', ...
            mProblem, run, m, 2^m, mProblem.ne * (m + 2));
        
        % Save intermediate checkpoint after each m completes
        tempTable = struct2table(mRows(1:i));
        save(fullfile(outdir, 'm_study_progress.mat'), 'mRuns', 'mRows', 'tempTable', '-v7.3');
    end
    
    mTable = struct2table(mRows);
    mTable.RelativeObjectiveToM2_percent = relative_to_reference( ...
        mTable.FinalObjective, mTable.m == 2);
    writetable(mTable, fullfile(outdir, 'm_sensitivity.csv'));
    
    output.mRuns = mRuns;
    output.mTable = mTable;
    save(dataFile, 'output', '-v7.3');
    
    plot_m_sensitivity(output, outdir);
    write_latex_rows(output, outdir);
    
    submittedDir = fullfile(root, '..', 'Robust_Fiber_Top_submitted');
    if exist(submittedDir, 'dir')
        copyfile(fullfile(outdir, 'idcp_m_sensitivity_designs.pdf'), ...
            fullfile(submittedDir, 'idcp_m_sensitivity_designs.pdf'));
        if exist(fullfile(outdir, 'idcp_m_sensitivity_designs.png'), 'file')
            copyfile(fullfile(outdir, 'idcp_m_sensitivity_designs.png'), ...
                fullfile(submittedDir, 'idcp_m_sensitivity_designs.png'));
        end
    end
    
    fprintf('\n[Study A Completed] Updated mTable:\n');
    disp(mTable);
    return;
end

root = fileparts(mfilename('fullpath'));
addpath(root);
cfg = study_configuration(mode);
outdir = fullfile(root, cfg.outputFolder);
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

if mode == "replot"
    dataFile = fullfile(outdir, 'idcp_concurrency_results.mat');
    if ~exist(dataFile, 'file')
        error('Saved result file not found: %s', dataFile);
    end
    loaded = load(dataFile, 'output');
    output = loaded.output;
    output = add_principal_stress_diagnostic(output, outdir);
    if height(output.strategyTable) >= 4
        output.strategyTable.m(4) = NaN;
        output.strategyTable.Subintervals(4) = NaN;
        output.strategyTable.DesignVariables(4) = 0;
        writetable(output.strategyTable, fullfile(outdir, 'strategy_comparison.csv'));
    end
    save(dataFile, 'output', '-v7.3');
    make_all_figures(output, outdir);
    write_latex_rows(output, outdir);
    return;
end

diaryFile = fullfile(outdir, 'run_log.txt');
if exist(diaryFile, 'file')
    delete(diaryFile);
end
diary(diaryFile);
cleanupDiary = onCleanup(@() diary('off')); %#ok<NASGU>

fprintf('============================================================\n');
fprintf(' IDCP parameterization and optimization-strategy benchmark\n');
fprintf(' Mode: %s\n', mode);
fprintf('============================================================\n');

moments = exact_direction_moments(cfg.meanAngle, cfg.sigmaAngle);
fprintf('Load moments are evaluated analytically for theta ~ N(%.6f, %.6f^2).\n', ...
    cfg.meanAngle, cfg.sigmaAngle);
gradientCheck = verify_direct_angle_gradient(moments, cfg);
writetable(gradientCheck, fullfile(outdir, 'direct_angle_gradient_check.csv'));

if mode == "movecheck"
    problem = column_problem(cfg.initializationMesh(1), ...
        cfg.initializationMesh(2), cfg);
    phi0 = -pi / 3 * ones(problem.nely, problem.nelx);
    moveLimits = [pi / 80, pi / 40, pi / 20];
    rows = repmat(empty_summary_row(), numel(moveLimits), 1);
    runs = cell(numel(moveLimits), 1);
    for i = 1:numel(moveLimits)
        cfgRun = cfg;
        cfgRun.directAngleMove = moveLimits(i);
        fprintf('\n[Move-limit check] Direct angle, move = pi/%d\n', ...
            round(pi / moveLimits(i)));
        options = solver_options(cfgRun, 'direct', 0, true, true);
        runs{i} = solve_column(problem, moments, options, ...
            direct_initial(problem, phi0), cfgRun);
        rows(i) = summarize_run(sprintf('Direct angle, pi/%d', ...
            round(pi / moveLimits(i))), 'move-limit check', problem, ...
            runs{i}, 0, 0, 2 * problem.ne);
    end
    moveTable = struct2table(rows);
    moveTable.MoveLimit_deg = moveLimits(:) * 180 / pi;
    writetable(moveTable, fullfile(outdir, ...
        'direct_angle_move_limit_sensitivity.csv'));
    output = struct('cfg', cfg, 'moments', moments, ...
        'directAngleGradientCheck', gradientCheck, 'problem', problem, ...
        'moveLimits', moveLimits, 'runs', {runs}, 'moveTable', moveTable, ...
        'generatedAt', char(datetime('now', ...
        'Format', 'yyyy-MM-dd HH:mm:ss')));
    save(fullfile(outdir, 'direct_angle_move_limit_results.mat'), ...
        'output', '-v7.3');
    disp(moveTable);
    return;
end

%% Study A: sensitivity to m on the manuscript-scale column problem.
mProblem = column_problem(cfg.mMesh(1), cfg.mMesh(2), cfg);
mRows = repmat(empty_summary_row(), numel(cfg.mValues), 1);
mRuns = cell(numel(cfg.mValues), 1);
for i = 1:numel(cfg.mValues)
    m = cfg.mValues(i);
    fprintf('\n[Study A] Concurrent IDCP, m=%d (%d sub-intervals)\n', m, 2^m);
    options = solver_options(cfg, 'idcp', m, true, true);
    % Use mirror-consistent vertical initialization exactly as in Figure 14
    % so that the initial field is physically vertical and candidate branches
    % are mirror-symmetric.
    initial = mirrored_vertical_initial(mProblem, m);
    run = solve_column(mProblem, moments, options, initial, cfg);
    mRuns{i} = run;
    mRows(i) = summarize_run(sprintf('IDCP, m=%d', m), 'm sensitivity', ...
        mProblem, run, m, 2^m, mProblem.ne * (m + 2));
end
mTable = struct2table(mRows);
mTable.RelativeObjectiveToM2_percent = relative_to_reference( ...
    mTable.FinalObjective, mTable.m == 2);
writetable(mTable, fullfile(outdir, 'm_sensitivity.csv'));

%% Study B: matched physical initial fields for IDCP and direct angles.
initProblem = column_problem(cfg.initializationMesh(1), ...
    cfg.initializationMesh(2), cfg);
initialFields = make_initial_orientation_fields(initProblem, cfg);
nInit = numel(initialFields);
initRows = repmat(empty_initialization_row(), 2 * nInit, 1);
idcpInitRuns = cell(nInit, 1);
directInitRuns = cell(nInit, 1);
row = 0;
for i = 1:nInit
    fprintf('\n[Study B] Initial field %d/%d: %s\n', ...
        i, nInit, initialFields(i).name);
    phi0 = initialFields(i).phi;

    options = solver_options(cfg, 'idcp', 2, true, true);
    initial = physical_idcp_initial(initProblem, 2, phi0);
    idcpRun = solve_column(initProblem, moments, options, initial, cfg);
    idcpInitRuns{i} = idcpRun;
    row = row + 1;
    initRows(row) = summarize_initialization('IDCP (m=2)', ...
        initialFields(i).name, initProblem, idcpRun);

    options = solver_options(cfg, 'direct', 0, true, true);
    initial = direct_initial(initProblem, phi0);
    directRun = solve_column(initProblem, moments, options, initial, cfg);
    directInitRuns{i} = directRun;
    row = row + 1;
    initRows(row) = summarize_initialization('Direct angle', ...
        initialFields(i).name, initProblem, directRun);
end
initializationTable = struct2table(initRows);
writetable(initializationTable, fullfile(outdir, ...
    'parameterization_initialization_sensitivity.csv'));
initializationStats = summarize_initialization_statistics(initializationTable);
writetable(initializationStats, fullfile(outdir, ...
    'parameterization_initialization_statistics.csv'));

%% Study C: matched concurrent, sequential, and principal-stress routes.
strategyProblem = column_problem(cfg.strategyMesh(1), cfg.strategyMesh(2), cfg);

% Use physically identical but mirror-consistent parameter branches for the
% vertical reference field. The direct angle is stored relative to the
% vertical reference, while IDCP uses equivalent endpoint branches.
[commonIdcpInitial, commonDirectInitial] = ...
    mirrored_vertical_initial(strategyProblem, 2);

fprintf('\n[Study C] Concurrent IDCP from a uniform vertical orientation\n');
options = solver_options(cfg, 'idcp', 2, true, true);
concurrentIdcp = solve_column(strategyProblem, moments, options, ...
    commonIdcpInitial, cfg);

fprintf('\n[Study C] Concurrent direct-angle optimization from the same field\n');
options = solver_options(cfg, 'direct', 0, true, true);
concurrentDirect = solve_column(strategyProblem, moments, options, ...
    commonDirectInitial, cfg);

fprintf('\n[Study C] Sequential stage 1: topology with fixed vertical orientation\n');
options = solver_options(cfg, 'idcp', 2, true, false);
topologyStage = solve_column(strategyProblem, moments, options, ...
    commonIdcpInitial, cfg);

fprintf('\n[Study C] Sequential stage 2: orientation with fixed topology\n');
options = solver_options(cfg, 'idcp', 2, false, true);
options.fixedContinuation = true;
sequentialOrientation = solve_column(strategyProblem, moments, options, ...
    raw_initial_from_run(topologyStage), cfg);
sequentialIdcp = combine_sequential_runs(topologyStage, ...
    sequentialOrientation, 'Sequential IDCP');

fprintf('\n[Study C] Nominal-principal-stress post-processing\n');
principalStress = principal_stress_postprocess(strategyProblem, moments, ...
    topologyStage, cfg);

strategyRuns = {concurrentIdcp; concurrentDirect; sequentialIdcp; principalStress};
strategyNames = {'Concurrent IDCP'; 'Concurrent direct angle'; ...
    'Sequential IDCP'; 'Principal-stress post-processing'};
strategyRows = repmat(empty_summary_row(), numel(strategyRuns), 1);
for i = 1:numel(strategyRuns)
    run = strategyRuns{i};
    if i == 2
        m = 0; nSub = 0; nVariables = 2 * strategyProblem.ne;
    elseif i == 4
        m = NaN; nSub = NaN; nVariables = 0;
    else
        m = 2; nSub = 4; nVariables = 4 * strategyProblem.ne;
    end
    strategyRows(i) = summarize_run(strategyNames{i}, ...
        'optimization strategy', strategyProblem, run, m, nSub, nVariables);
end
strategyTable = struct2table(strategyRows);
strategyTable.RelativeObjectiveToConcurrentIDCP_percent = ...
    100 * (strategyTable.FinalObjective / strategyTable.FinalObjective(1) - 1);
writetable(strategyTable, fullfile(outdir, 'strategy_comparison.csv'));

output = struct();
output.cfg = cfg;
output.moments = moments;
output.directAngleGradientCheck = gradientCheck;
output.mProblem = mProblem;
output.mRuns = mRuns;
output.mTable = mTable;
output.initializationProblem = initProblem;
output.initialFields = initialFields;
output.idcpInitializationRuns = idcpInitRuns;
output.directInitializationRuns = directInitRuns;
output.initializationTable = initializationTable;
output.initializationStats = initializationStats;
output.strategyProblem = strategyProblem;
output.strategyRuns = strategyRuns;
output.strategyNames = strategyNames;
output.strategyTable = strategyTable;
output.generatedAt = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
output = add_principal_stress_diagnostic(output, outdir);

save(fullfile(outdir, 'idcp_concurrency_results.mat'), 'output', '-v7.3');
make_all_figures(output, outdir);
write_latex_rows(output, outdir);

fprintf('\nCompleted. Results written to:\n%s\n', outdir);
disp(mTable);
disp(initializationStats);
disp(strategyTable);
end

function output = check_asymmetry_diagnostic(saved, root)
p = saved.strategyProblem;
cfg = saved.cfg;
moments = saved.moments;

phiVertical = -pi / 2 * ones(p.nely, p.nelx);
[D0, Dvoid] = init_material();
Kb = compute_K_basis();
candidates = generate_candidates(D0, 4);

[correctedInitial, ~] = mirrored_vertical_initial(p, 2);
rhoi = correctedInitial.xRhoi;
thetaLocal = correctedInitial.xTheta;
fprintf('============================================================\n');
fprintf('  Asymmetry Analysis for Figure 14 (corrected branches)\n');
fprintf('============================================================\n');
fprintf('1. Mirror-consistent IDCP encoding of phiVertical = -pi/2:\n');
fprintf('   rhoi(1,1,:) = [%.2f, %.2f]\n', rhoi(1,1,1), rhoi(1,1,2));
fprintf('   thetaLocal(1,1) = %.4f rad (%.2f deg)\n', thetaLocal(1,1), thetaLocal(1,1)*180/pi);

[H, Hs] = prepare_filter(p.nelx, p.nely, p.rminStart);
xTopo = 0.5 * ones(p.nely, p.nelx);

optionsIDCP = solver_options(cfg, 'idcp', 2, true, true);
stateIDCP = evaluate_design(p, moments, optionsIDCP, xTopo, rhoi, thetaLocal, [], H, Hs, 1.0, cfg, D0, Dvoid, Kb, candidates, true);

dcTopo = stateIDCP.dcTopo;
topo_asymm = norm(dcTopo - fliplr(dcTopo), 'fro') / norm(dcTopo, 'fro');
fprintf('   Iter 1 dcTopo left-right asymmetry: %.4e\n', topo_asymm);

dcTheta = stateIDCP.dcTheta;
theta_anti = norm(dcTheta + fliplr(dcTheta), 'fro') / (norm(dcTheta, 'fro') + 1e-12);
fprintf('   Iter 1 dcTheta anti-symmetry error: %.4e\n', theta_anti);

dcRhoi1 = stateIDCP.dcRhoi(:,:,1);
dcRhoi2 = stateIDCP.dcRhoi(:,:,2);
fprintf('   Iter 1 dcRhoi(:,:,1) anti-symmetry error: %.4e\n', norm(dcRhoi1 + fliplr(dcRhoi1), 'fro') / (norm(dcRhoi1, 'fro') + 1e-12));
fprintf('   Iter 1 dcRhoi(:,:,2) anti-symmetry error: %.4e\n', norm(dcRhoi2 + fliplr(dcRhoi2), 'fro') / (norm(dcRhoi2, 'fro') + 1e-12));

% Step 1 MMA
mmaState = struct();
[xTopo1, xRhoi1, xTheta1, ~, ~] = update_active_variables(xTopo, rhoi, thetaLocal, [], stateIDCP, p, optionsIDCP, cfg, 1, mmaState);
fprintf('   After MMA update 1: xTopo asymmetry = %.4e\n', norm(xTopo1 - fliplr(xTopo1), 'fro') / norm(xTopo1, 'fro'));
fprintf('   After MMA update 1: xTheta anti-symmetry error = %.4e\n', norm(xTheta1 + fliplr(xTheta1), 'fro') / (norm(xTheta1, 'fro') + 1e-12));
fprintf('   After MMA update 1: xRhoi(:,:,1) complement error = %.4e\n', norm(xRhoi1(:,:,1) + fliplr(xRhoi1(:,:,1)) - 1, 'fro') / (norm(xRhoi1(:,:,1), 'fro') + 1e-12));
fprintf('   After MMA update 1: xRhoi(:,:,2) complement error = %.4e\n', norm(xRhoi1(:,:,2) + fliplr(xRhoi1(:,:,2)) - 1, 'fro') / (norm(xRhoi1(:,:,2), 'fro') + 1e-12));

% Direct angle
fprintf('\n2. Direct Angle Encoding of phiVertical = -pi/2:\n');
optionsDirect = solver_options(cfg, 'direct', 0, true, true);
directDiagInitial = direct_initial(p, phiVertical);
xAngle = directDiagInitial.xAngle;
stateDirect = evaluate_design(p, moments, optionsDirect, xTopo, [], [], xAngle, H, Hs, 1.0, cfg, D0, Dvoid, Kb, {}, true);
dcTopoDir = stateDirect.dcTopo;
dcAngle = stateDirect.dcAngle;
fprintf('   Direct angle iter 1 dcTopo asymmetry: %.4e\n', norm(dcTopoDir - fliplr(dcTopoDir), 'fro') / norm(dcTopoDir, 'fro'));
fprintf('   Direct angle iter 1 dcAngle anti-symmetry error: %.4e\n', norm(dcAngle + fliplr(dcAngle), 'fro') / (norm(dcAngle, 'fro') + 1e-12));
[xTopoD1, ~, ~, xAngle1, ~] = update_active_variables(xTopo, [], [], xAngle, stateDirect, p, optionsDirect, cfg, 1, mmaState);
fprintf('   Direct angle after MMA 1: xTopo asymmetry = %.4e\n', norm(xTopoD1 - fliplr(xTopoD1), 'fro') / norm(xTopoD1, 'fro'));
fprintf('   Direct angle after MMA 1: xAngle anti-symmetry error = %.4e\n', norm(xAngle1 + fliplr(xAngle1), 'fro') / (norm(xAngle1, 'fro') + 1e-12));
fprintf('   Direct shifted-angle range after MMA 1: [%.4f, %.4f] (bounds are +/-pi/2)\n', ...
    min(xAngle1(:)), max(xAngle1(:)));

% Standard symmetric initialization
fprintf('\n3. Standard Symmetric Initialization (rhoi = 0.5, theta = 0):\n');
xRhoi_sym = 0.5 * ones(p.nely, p.nelx, 2);
xTheta_sym = zeros(p.nely, p.nelx);
state_sym = evaluate_design(p, moments, optionsIDCP, xTopo, xRhoi_sym, xTheta_sym, [], H, Hs, 1.0, cfg, D0, Dvoid, Kb, candidates, true);
fprintf('   Iter 1 dcTopo asymmetry: %.4e\n', norm(state_sym.dcTopo - fliplr(state_sym.dcTopo), 'fro') / norm(state_sym.dcTopo, 'fro'));
fprintf('   Iter 1 dcTheta anti-symmetry error: %.4e\n', norm(state_sym.dcTheta + fliplr(state_sym.dcTheta), 'fro') / (norm(state_sym.dcTheta, 'fro') + 1e-12));
[xTopo_s1, xRhoi_s1, xTheta_s1, ~, ~] = update_active_variables(xTopo, xRhoi_sym, xTheta_sym, [], state_sym, p, optionsIDCP, cfg, 1, mmaState);
fprintf('   After MMA update 1: xTopo asymmetry = %.4e\n', norm(xTopo_s1 - fliplr(xTopo_s1), 'fro') / norm(xTopo_s1, 'fro'));
fprintf('   After MMA update 1: xTheta anti-symmetry error = %.4e\n', norm(xTheta_s1 + fliplr(xTheta_s1), 'fro') / (norm(xTheta_s1, 'fro') + 1e-12));
output = struct();
end

function T = check_single_orientation_mapping(saved, root)
% Fixed-density reanalysis; neither reoptimization nor a manufacturing model.
p = saved.strategyProblem;
cfg = saved.cfg;
[D0, Dvoid] = init_material();
Kb = compute_K_basis();
rows = struct([]);
for i = [1, 3]
    r = saved.strategyRuns{i};
    options = solver_options(cfg, 'direct', 0, false, false);
    % The mappings below are already physical angles, so evaluate them in
    % the unshifted coordinate for this fixed-density diagnostic only.
    options.angleReference = 0;
    optionsIDCP = solver_options(cfg, 'idcp', r.m, false, false);
    candidates = generate_candidates(D0, 2^r.m);
    baseline = evaluate_design(p, saved.moments, optionsIDCP, ...
        r.xTopo, r.xRhoi, r.xTheta, [], r.finalState.H, r.finalState.Hs, ...
        r.finalState.beta, cfg, D0, Dvoid, Kb, candidates, false);
    assert(abs(baseline.J-r.finalJ)/abs(r.finalJ) < 1e-10);
    hard = double(r.xRhoi >= 0.5);
    angles = {extract_idcp_orientation(hard, r.xTheta, r.m), r.orientation};
    methods = {'Largest-weight candidate', 'Weighted director'};
    solid = r.xPhys >= 0.5;
    wmax = prod(max(r.xRhoi, 1-r.xRhoi), 3);
    for j = 1:2
        s = evaluate_design(p, saved.moments, options, r.xTopo, [], [], ...
            angles{j}, r.finalState.H, r.finalState.Hs, r.finalState.beta, ...
            cfg, D0, Dvoid, Kb, {}, false);
        assert(max(abs(s.xPhys(:)-r.xPhys(:))) < 1e-12);
        row = struct('Strategy', string(saved.strategyNames{i}), ...
            'Mapping', string(methods{j}), 'OriginalJ', r.finalJ, ...
            'MappedMu', s.mu, 'MappedSigma', s.sigma, 'MappedJ', s.J, ...
            'ChangePercent', 100*(s.J/r.finalJ-1), ...
            'MeanMaxWeightSolid', mean(wmax(solid)), ...
            'FractionMaxWeightBelow099', mean(wmax(solid)<0.99));
        if isempty(rows)
            rows = row;
        else
            rows(end+1) = row; %#ok<AGROW>
        end
    end
end
T = struct2table(rows);
writetable(T, fullfile(root, 'IDCP_concurrency_paper', ...
    'single_orientation_mapping_check.csv'));
disp(T);
end

function cfg = study_configuration(mode)
cfg.mode = char(mode);
cfg.seed = 260915;
cfg.alpha = 3.0;
cfg.meanAngle = -pi / 2;
cfg.sigmaAngle = pi / 6;
cfg.volfrac = 0.30;
cfg.penal = 3.0;
cfg.penalRho = 1.0;
cfg.eta = 0.5;
cfg.maxIterations = 600;
cfg.mValues = [1 2 3];
cfg.eigenTolerance = 1e-6;
cfg.directAngleMove = pi / 40;
cfg.printEvery = 20;
cfg.initialFieldNames = {'Uniform -60 deg', 'Uniform -20 deg', ...
    'Uniform +20 deg', 'Uniform +60 deg', 'Smooth random'};

switch mode
    case "smoke"
        cfg.mMesh = [12 18];
        cfg.initializationMesh = [12 18];
        cfg.strategyMesh = [12 18];
        cfg.maxIterations = 14;
        cfg.initialFieldNames = cfg.initialFieldNames(1:2);
        cfg.outputFolder = 'IDCP_concurrency_smoke';
    case "screen"
        cfg.mMesh = [60 90];
        cfg.initializationMesh = [60 90];
        cfg.strategyMesh = [60 90];
        cfg.maxIterations = 300;
        cfg.outputFolder = 'IDCP_concurrency_screen';
    case "paper"
        cfg.mMesh = [120 180];
        cfg.initializationMesh = [60 90];
        cfg.strategyMesh = [120 180];
        cfg.outputFolder = 'IDCP_concurrency_paper';
    case "movecheck"
        cfg.mMesh = [60 90];
        cfg.initializationMesh = [60 90];
        cfg.strategyMesh = [60 90];
        cfg.maxIterations = 300;
        cfg.outputFolder = 'IDCP_concurrency_movecheck';
    case "replot"
        cfg.outputFolder = 'IDCP_concurrency_paper';
end
end

function p = column_problem(nelx, nely, cfg)
p.nelx = nelx;
p.nely = nely;
p.ne = nelx * nely;
p.volfrac = cfg.volfrac;
scale = nelx / 120;
p.rminStart = max(2.0, 6.0 * scale);
p.rminMin = max(1.5, 4.0 * scale);
p.ndof = 2 * (nelx + 1) * (nely + 1);
nodes = reshape(1:(nelx + 1) * (nely + 1), nely + 1, nelx + 1);
fixedNodes = nodes(end, :);
fixedDofs = [2 * fixedNodes(:) - 1; 2 * fixedNodes(:)];
p.free = setdiff((1:p.ndof)', fixedDofs);
loadNode = nodes(1, round(nelx / 2) + 1);
p.Fbasis = sparse([2 * loadNode - 1, 2 * loadNode], 1:2, ...
    ones(1, 2), p.ndof, 2);
p.nf = 2;
edofVec = reshape(2 * nodes(1:end-1, 1:end-1) + 1, p.ne, 1);
p.edofMat = repmat(edofVec, 1, 8) + ...
    repmat([0 1 2 * nely + [2 3 0 1] -2 -1], p.ne, 1);
iK = reshape(kron(p.edofMat, ones(8, 1))', 64 * p.ne, 1);
jK = reshape(kron(p.edofMat, ones(1, 8))', 64 * p.ne, 1);
p.Iar = [iK, jK];
end

function options = solver_options(cfg, representation, m, activeTopo, activeOrientation)
options.representation = representation;
options.m = m;
options.nSub = max(1, 2^m);
options.activeTopo = activeTopo;
options.activeOrientation = activeOrientation;
options.fixedContinuation = false;
options.maxIterations = cfg.maxIterations;
if strcmp(representation, 'direct')
    options.angleReference = -pi / 2;
else
    options.angleReference = 0;
end
end

function initial = physical_idcp_initial(p, m, phi)
initial.xTopo = 0.5 * ones(p.nely, p.nelx);
[initial.xRhoi, initial.xTheta] = encode_idcp_orientation(phi, m);
initial.xAngle = [];
end

function initial = direct_initial(p, phi)
initial.xTopo = 0.5 * ones(p.nely, p.nelx);
initial.xRhoi = [];
initial.xTheta = [];

% Store the angle relative to the vertical reference. For phi=-pi/2,
% the optimization variable is exactly zero and lies in the interior.
initial.xAngle = wrap_director_angle(phi + pi / 2);
end

function [idcpInitial, directInitial] = mirrored_vertical_initial(p, m)
%MIRRORED_VERTICAL_INITIAL Physically pure vertical field with mirror branches.
% For m=2, the right half uses k=1, theta=-pi/8 and the left half uses
% k=4, theta=+pi/8. These are the same physical director tensor.
if mod(p.nelx, 2) ~= 0
    error('The mirror-branch initialization requires an even nelx.');
end

phi = -pi / 2 * ones(p.nely, p.nelx);
idcpInitial = physical_idcp_initial(p, m, phi);
directInitial = direct_initial(p, phi);

isLeft = false(p.nely, p.nelx);
isLeft(:, 1:p.nelx/2) = true;
thetaBound = pi / (2 * 2^m);

for v = 1:m
    rv = idcpInitial.xRhoi(:, :, v);
    rv(isLeft) = 1;
    idcpInitial.xRhoi(:, :, v) = rv;
end
idcpInitial.xTheta(:) = -thetaBound;
idcpInitial.xTheta(isLeft) = thetaBound;
end

function initial = raw_initial_from_run(run)
initial.xTopo = run.xTopo;
initial.xRhoi = run.xRhoi;
initial.xTheta = run.xTheta;
initial.xAngle = run.xAngle;
end

function fields = make_initial_orientation_fields(p, cfg)
names = cfg.initialFieldNames;
fields = repmat(struct('name', '', 'phi', []), numel(names), 1);
for i = 1:numel(names)
    fields(i).name = names{i};
    switch names{i}
        case 'Uniform -60 deg'
            fields(i).phi = -pi / 3 * ones(p.nely, p.nelx);
        case 'Uniform -20 deg'
            fields(i).phi = -pi / 9 * ones(p.nely, p.nelx);
        case 'Uniform +20 deg'
            fields(i).phi = pi / 9 * ones(p.nely, p.nelx);
        case 'Uniform +60 deg'
            fields(i).phi = pi / 3 * ones(p.nely, p.nelx);
        case 'Smooth random'
            rng(cfg.seed, 'twister');
            z = randn(p.nely, p.nelx);
            kernel = ones(9, 9) / 81;
            for pass = 1:3
                z = conv2(z, kernel, 'same');
            end
            z = z / max(abs(z(:)));
            fields(i).phi = 0.44 * pi * z;
        otherwise
            error('Unknown initial field: %s', names{i});
    end
end
end

function run = solve_column(p, moments, options, initial, cfg)
[D0, Dvoid] = init_material();
Kb = compute_K_basis();
if strcmp(options.representation, 'idcp')
    candidates = generate_candidates(D0, options.nSub);
else
    candidates = {};
end

xTopo = initial.xTopo;
xRhoi = initial.xRhoi;
xTheta = initial.xTheta;
xAngle = initial.xAngle;
history.J = zeros(options.maxIterations, 1);
history.mu = zeros(options.maxIterations, 1);
history.sigma = zeros(options.maxIterations, 1);
history.volume = zeros(options.maxIterations, 1);
history.error = inf(options.maxIterations, 1);
iterationTimes = zeros(options.maxIterations, 1);
mmaState = struct();
rminCurrent = p.rminStart;
termination = 'maximum iterations';
totalTimer = tic;

for iter = 1:options.maxIterations
    iterTimer = tic;
    if options.fixedContinuation
        beta = 8.0;
        rminCurrent = p.rminMin;
    else
        beta = min(8.0, 1.0 + 7.0 * ((iter - 1) / 100));
        rminCurrent = max(p.rminMin, rminCurrent * 0.99);
    end
    [H, Hs] = prepare_filter(p.nelx, p.nely, rminCurrent);
    state = evaluate_design(p, moments, options, xTopo, xRhoi, ...
        xTheta, xAngle, H, Hs, beta, cfg, D0, Dvoid, Kb, candidates, true);

    history.J(iter) = state.J;
    history.mu(iter) = state.mu;
    history.sigma(iter) = state.sigma;
    history.volume(iter) = state.volume;

    [xTopo, xRhoi, xTheta, xAngle, mmaState] = update_active_variables( ...
        xTopo, xRhoi, xTheta, xAngle, state, p, options, cfg, iter, mmaState);

    [isConverged, errorValue] = check_convergence(history.J);
    history.error(iter) = errorValue;
    iterationTimes(iter) = toc(iterTimer);
    if mod(iter, cfg.printEvery) == 0 || iter == 1 || isConverged
        fprintf('  it=%3d J=%11.6f mu=%11.6f sigma=%10.6f V=%.5f err=%.3e\n', ...
            iter, state.J, state.mu, state.sigma, state.volume, errorValue);
    end
    if isConverged
        termination = 'converged';
        break;
    end
end
onlineSeconds = toc(totalTimer);

if options.fixedContinuation
    beta = 8.0;
    rminCurrent = p.rminMin;
end
[H, Hs] = prepare_filter(p.nelx, p.nely, rminCurrent);
finalState = evaluate_design(p, moments, options, xTopo, xRhoi, xTheta, ...
    xAngle, H, Hs, beta, cfg, D0, Dvoid, Kb, candidates, false);

names = fieldnames(history);
for i = 1:numel(names)
    history.(names{i}) = history.(names{i})(1:iter);
end
iterationTimes = iterationTimes(1:iter);

run = struct('representation', options.representation, 'm', options.m, ...
    'iterations', iter, 'termination', termination, ...
    'onlineSeconds', onlineSeconds, 'meanIterationSeconds', mean(iterationTimes), ...
    'history', history, 'finalJ', finalState.J, 'finalMu', finalState.mu, ...
    'finalSigma', finalState.sigma, 'finalVolume', finalState.volume, ...
    'xTopo', xTopo, 'xRhoi', xRhoi, 'xTheta', xTheta, ...
    'xAngle', xAngle, 'xPhys', finalState.xPhys, ...
    'orientation', finalState.orientation, 'finalState', finalState);
end

function state = evaluate_design(p, moments, options, xTopo, xRhoi, ...
    xTheta, xAngle, H, Hs, beta, cfg, D0, Dvoid, Kb, candidates, needGradient)
[xTilde, xPhys] = filter_variables(xTopo, H, Hs, beta, cfg.eta);

if strcmp(options.representation, 'idcp')
    sK = compute_element_stiffness(xPhys, xRhoi, xTheta, candidates, ...
        Dvoid, cfg.penal, cfg.penalRho, Kb);
    orientation = extract_idcp_orientation(xRhoi, xTheta, options.m);
else
    % xAngle is the shifted optimization coordinate. Convert it back to
    % the physical director before stiffness and sensitivity evaluation.
    physicalAngle = wrap_director_angle(options.angleReference + xAngle);
    sK = direct_element_stiffness(xPhys, physicalAngle, D0, Dvoid, cfg.penal, Kb);
    orientation = physicalAngle;
end
K = sparse(p.Iar(:, 1), p.Iar(:, 2), sK, p.ndof, p.ndof);
K = (K + K') / 2;
factor = decomposition(K(p.free, p.free), 'chol');
Ub = zeros(p.ndof, p.nf);
Ub(p.free, :) = factor \ full(p.Fbasis(p.free, :));
Cb = Ub' * p.Fbasis;
Cb = (Cb + Cb') / 2;
[muC, sigmaC, W] = robust_moment_weights(moments, Cb, cfg.alpha);
J = muC + cfg.alpha * sigmaC;

[volume, dvTopo, dvRhoiTemplate, dvTheta] = compute_volume_constraints( ...
    xPhys, xTilde, H, Hs, beta, cfg.eta, max(options.m, 1));
state = struct('J', J, 'mu', muC, 'sigma', sigmaC, 'volume', volume, ...
    'xTilde', xTilde, 'xPhys', xPhys, 'orientation', orientation, ...
    'K', K, 'Ub', Ub, 'Cb', Cb, 'W', W, 'H', H, 'Hs', Hs, ...
    'beta', beta, 'dvTopo', dvTopo, 'dvTheta', dvTheta);

if ~needGradient
    return;
end

[Q, Lambda] = eig((W + W') / 2);
lambda = diag(Lambda);
Ueq = Ub * Q;
dcTopoPhys = zeros(p.nely, p.nelx);
dcTheta = zeros(p.nely, p.nelx);

if strcmp(options.representation, 'idcp')
    dcRhoi = zeros(p.nely, p.nelx, options.m);
    for r = 1:numel(lambda)
        if abs(lambda(r)) > cfg.eigenTolerance
            [gTopo, gRhoi, gTheta] = compute_sensitivities(xPhys, xRhoi, ...
                xTheta, Ueq(:, r), p.edofMat, candidates, Dvoid, ...
                cfg.penal, cfg.penalRho, Kb);
            dcTopoPhys = dcTopoPhys + lambda(r) * gTopo;
            dcRhoi = dcRhoi + lambda(r) * gRhoi;
            dcTheta = dcTheta + lambda(r) * gTheta;
        end
    end
    state.dcRhoi = dcRhoi;
    state.dvRhoi = dvRhoiTemplate(:, :, 1:options.m);
    state.dcAngle = [];
else
    physicalAngle = wrap_director_angle(options.angleReference + xAngle);
    for r = 1:numel(lambda)
        if abs(lambda(r)) > cfg.eigenTolerance
            [gTopo, gAngle] = direct_sensitivities(xPhys, physicalAngle, ...
                Ueq(:, r), p.edofMat, D0, Dvoid, cfg.penal, Kb);
            dcTopoPhys = dcTopoPhys + lambda(r) * gTopo;
            dcTheta = dcTheta + lambda(r) * gAngle;
        end
    end
    state.dcRhoi = [];
    state.dvRhoi = [];
    state.dcAngle = dcTheta;
end
state.dcTopo = filter_sensitivities(dcTopoPhys, xTilde, H, Hs, beta, cfg.eta);
state.dcTheta = dcTheta;
end

function [xTopo, xRhoi, xTheta, xAngle, mmaState] = update_active_variables( ...
    xTopo, xRhoi, xTheta, xAngle, state, p, options, cfg, iter, mmaState)
values = {};
gradients = {};
constraintGradients = {};
lowerBounds = {};
upperBounds = {};
moves = {};
tags = {};

if options.activeTopo
    values{end + 1} = xTopo(:); %#ok<AGROW>
    gradients{end + 1} = state.dcTopo(:); %#ok<AGROW>
    constraintGradients{end + 1} = state.dvTopo(:) / p.volfrac; %#ok<AGROW>
    lowerBounds{end + 1} = zeros(p.ne, 1); %#ok<AGROW>
    upperBounds{end + 1} = ones(p.ne, 1); %#ok<AGROW>
    moves{end + 1} = 0.1 * ones(p.ne, 1); %#ok<AGROW>
    tags{end + 1} = 'topology'; %#ok<AGROW>
end

if options.activeOrientation && strcmp(options.representation, 'idcp')
    nrho = p.ne * options.m;
    values{end + 1} = xRhoi(:); %#ok<AGROW>
    gradients{end + 1} = state.dcRhoi(:); %#ok<AGROW>
    constraintGradients{end + 1} = zeros(nrho, 1); %#ok<AGROW>
    lowerBounds{end + 1} = zeros(nrho, 1); %#ok<AGROW>
    upperBounds{end + 1} = ones(nrho, 1); %#ok<AGROW>
    moves{end + 1} = 0.1 * ones(nrho, 1); %#ok<AGROW>
    tags{end + 1} = 'rhoi'; %#ok<AGROW>

    thetaBound = pi / (2 * options.nSub);
    values{end + 1} = xTheta(:); %#ok<AGROW>
    gradients{end + 1} = state.dcTheta(:); %#ok<AGROW>
    constraintGradients{end + 1} = zeros(p.ne, 1); %#ok<AGROW>
    lowerBounds{end + 1} = -thetaBound * ones(p.ne, 1); %#ok<AGROW>
    upperBounds{end + 1} = thetaBound * ones(p.ne, 1); %#ok<AGROW>
    moves{end + 1} = 0.2 * thetaBound * ones(p.ne, 1); %#ok<AGROW>
    tags{end + 1} = 'theta'; %#ok<AGROW>
elseif options.activeOrientation
    values{end + 1} = xAngle(:); %#ok<AGROW>
    gradients{end + 1} = state.dcAngle(:); %#ok<AGROW>
    constraintGradients{end + 1} = zeros(p.ne, 1); %#ok<AGROW>
    lowerBounds{end + 1} = -pi / 2 * ones(p.ne, 1); %#ok<AGROW>
    upperBounds{end + 1} = pi / 2 * ones(p.ne, 1); %#ok<AGROW>
    moves{end + 1} = cfg.directAngleMove * ones(p.ne, 1); %#ok<AGROW>
    tags{end + 1} = 'angle'; %#ok<AGROW>
end

if isempty(values)
    return;
end

xval = vertcat(values{:});
df0dx = vertcat(gradients{:});
xminAbs = vertcat(lowerBounds{:});
xmaxAbs = vertcat(upperBounds{:});
move = vertcat(moves{:});
dfdx = vertcat(constraintGradients{:})';

if options.activeTopo
    fval = state.volume / p.volfrac - 1;
    hasDummy = false;
else
    % A decoupled dummy variable supplies an inactive constraint to MMA.
    % This avoids modifying the production mmasub implementation while the
    % physical orientation subproblem remains unconstrained.
    xval = [xval; 0];
    df0dx = [df0dx; 0];
    xminAbs = [xminAbs; -1];
    xmaxAbs = [xmaxAbs; 1];
    move = [move; 0.1];
    dfdx = [dfdx, 1];
    fval = -2;
    hasDummy = true;
end

xmin = max(xminAbs, xval - move);
xmax = min(xmaxAbs, xval + move);
n = numel(xval);
if iter == 1 || ~isfield(mmaState, 'xold1') || numel(mmaState.xold1) ~= n
    mmaState.xold1 = xval;
    mmaState.xold2 = xval;
    mmaState.low = zeros(n, 1);
    mmaState.upp = zeros(n, 1);
end

[xmma, ~, ~, ~, ~, ~, ~, ~, ~, mmaState.low, mmaState.upp] = ...
    mmasub(1, n, iter, xval, xmin, xmax, mmaState.xold1, ...
    mmaState.xold2, state.J, df0dx, fval, dfdx, ...
    mmaState.low, mmaState.upp, 1, 0, 1000, 0);
mmaState.xold2 = mmaState.xold1;
mmaState.xold1 = xval;
if hasDummy
    xmma = xmma(1:end-1);
end

offset = 0;
for i = 1:numel(tags)
    count = numel(values{i});
    value = xmma(offset + (1:count));
    switch tags{i}
        case 'topology'
            xTopo = reshape(value, p.nely, p.nelx);
        case 'rhoi'
            xRhoi = reshape(value, p.nely, p.nelx, options.m);
        case 'theta'
            xTheta = reshape(value, p.nely, p.nelx);
        case 'angle'
            % Keep the shifted coordinate in its MMA box. Wrapping here
            % would collapse equivalent physical endpoint branches.
            xAngle = reshape(value, p.nely, p.nelx);
    end
    offset = offset + count;
end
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
                Wvariance(i, j) = Wvariance(i, j) + ...
                    covarianceMoment * Cb(k, l);
            end
        end
    end
end
sigmaC = sqrt(max(variance, 0));
if sigmaC > 1e-14
    W = moments.second + alpha / sigmaC * Wvariance;
else
    W = moments.second;
end
W = (W + W') / 2;
end

function moments = exact_direction_moments(mu, sigma)
moments.first = zeros(2, 1);
moments.first(1) = trig_power_moment(1, 0, mu, sigma);
moments.first(2) = trig_power_moment(0, 1, mu, sigma);
moments.second = zeros(2, 2);
moments.fourth = zeros(2, 2, 2, 2);
for i = 1:2
    for j = 1:2
        nx = (i == 1) + (j == 1);
        ny = 2 - nx;
        moments.second(i, j) = trig_power_moment(nx, ny, mu, sigma);
        for k = 1:2
            for l = 1:2
                nx4 = (i == 1) + (j == 1) + (k == 1) + (l == 1);
                ny4 = 4 - nx4;
                moments.fourth(i, j, k, l) = ...
                    trig_power_moment(nx4, ny4, mu, sigma);
            end
        end
    end
end
moments.second = real((moments.second + moments.second') / 2);
moments.fourth = real(moments.fourth);
end

function value = trig_power_moment(a, b, mu, sigma)
accumulator = 0;
for r = 0:a
    for s = 0:b
        harmonic = a + b - 2 * (r + s);
        coefficient = nchoosek(a, r) * nchoosek(b, s) * (-1)^s;
        characteristic = exp(1i * harmonic * mu - ...
            0.5 * harmonic^2 * sigma^2);
        accumulator = accumulator + coefficient * characteristic;
    end
end
value = real(accumulator / (2^(a + b) * 1i^b));
end

function sK = direct_element_stiffness(xPhys, phi, D0, Dvoid, penal, Kb)
[nely, nelx] = size(xPhys);
ne = nely * nelx;
sK = zeros(64 * ne, 1);
makeK = @(D) D(1, 1) * Kb(:, :, 1) + D(2, 2) * Kb(:, :, 2) + ...
    D(3, 3) * Kb(:, :, 3) + D(1, 2) * Kb(:, :, 4) + ...
    D(1, 3) * Kb(:, :, 5) + D(2, 3) * Kb(:, :, 6);
for e = 1:ne
    T = strain_transform(phi(e));
    Dsolid = T' * D0 * T;
    De = Dvoid + xPhys(e)^penal * (Dsolid - Dvoid);
    Ke = makeK(De);
    sK(64 * (e - 1) + (1:64)) = Ke(:);
end
end

function [gTopo, gAngle] = direct_sensitivities(xPhys, phi, U, ...
    edofMat, D0, Dvoid, penal, Kb)
[nely, nelx] = size(xPhys);
ne = nely * nelx;
gTopo = zeros(nely, nelx);
gAngle = zeros(nely, nelx);
UeAll = U(edofMat);
makeK = @(D) D(1, 1) * Kb(:, :, 1) + D(2, 2) * Kb(:, :, 2) + ...
    D(3, 3) * Kb(:, :, 3) + D(1, 2) * Kb(:, :, 4) + ...
    D(1, 3) * Kb(:, :, 5) + D(2, 3) * Kb(:, :, 6);
Kvoid = makeK(Dvoid);
for e = 1:ne
    Ue = UeAll(e, :)';
    T = strain_transform(phi(e));
    dT = strain_transform_derivative(phi(e));
    Dsolid = T' * D0 * T;
    dD = dT' * D0 * T + T' * D0 * dT;
    gTopo(e) = -penal * xPhys(e)^(penal - 1) * ...
        (Ue' * (makeK(Dsolid) - Kvoid) * Ue);
    gAngle(e) = -xPhys(e)^penal * Ue' * makeK(dD) * Ue;
end
end

function T = strain_transform(theta)
T = [cos(theta)^2, sin(theta)^2, 0.5 * sin(2 * theta); ...
    sin(theta)^2, cos(theta)^2, -0.5 * sin(2 * theta); ...
    -sin(2 * theta), sin(2 * theta), cos(2 * theta)];
end

function dT = strain_transform_derivative(theta)
dT = [-sin(2 * theta), sin(2 * theta), cos(2 * theta); ...
    sin(2 * theta), -sin(2 * theta), -cos(2 * theta); ...
    -2 * cos(2 * theta), 2 * cos(2 * theta), -2 * sin(2 * theta)];
end

function [rhoi, thetaLocal] = encode_idcp_orientation(phi, m)
phi = wrap_director_angle(phi);
nSub = 2^m;
width = pi / nSub;
k = floor((phi + pi / 2) / width) + 1;
k = max(1, min(nSub, k));
midpoint = (2 * k - 1 - nSub) / (2 * nSub) * pi;
thetaLocal = phi - midpoint;
thetaLocal = max(-width / 2, min(width / 2, thetaLocal));
rhoi = zeros([size(phi), m]);
for v = 1:m
    divisor = 2^(m - v);
    bit = mod(floor((k - 1) / divisor), 2);
    rhoi(:, :, v) = bit;
end
end

function phi = extract_idcp_orientation(rhoi, thetaLocal, m)
[nely, nelx, ~] = size(rhoi);
nSub = 2^m;
cosine = zeros(nely, nelx);
sine = zeros(nely, nelx);
for k = 1:nSub
    bits = dec2bin(k - 1, m);
    weight = ones(nely, nelx);
    for v = 1:m
        if bits(v) == '0'
            weight = weight .* (1 - rhoi(:, :, v));
        else
            weight = weight .* rhoi(:, :, v);
        end
    end
    midpoint = (2 * k - 1 - nSub) / (2 * nSub) * pi;
    angle = midpoint + thetaLocal;
    cosine = cosine + weight .* cos(2 * angle);
    sine = sine + weight .* sin(2 * angle);
end
phi = 0.5 * atan2(sine, cosine);
weak = hypot(cosine, sine) < 1e-10;
phi(weak) = thetaLocal(weak);
phi = wrap_director_angle(phi);
end

function phi = wrap_director_angle(phi)
phi = mod(phi + pi / 2, pi) - pi / 2;
end

function run = principal_stress_postprocess(p, moments, topologyRun, cfg)
postTimer = tic;
[D0, Dvoid] = init_material();
Kb = compute_K_basis();
m = 2;
nSub = 4;
candidates = generate_candidates(D0, nSub);
xTopo = topologyRun.xTopo;
xRhoi = topologyRun.xRhoi;
xTheta = topologyRun.xTheta;
[H, Hs] = prepare_filter(p.nelx, p.nely, p.rminMin);
options = solver_options(cfg, 'idcp', m, false, false);
base = evaluate_design(p, moments, options, xTopo, xRhoi, xTheta, [], ...
    H, Hs, 8.0, cfg, D0, Dvoid, Kb, candidates, false);

meanLoad = p.Fbasis * moments.first;
U = zeros(p.ndof, 1);
factor = decomposition(base.K(p.free, p.free), 'chol');
U(p.free) = factor \ full(meanLoad(p.free));
phiPrincipal = principal_stress_field(p, base.xPhys, xRhoi, xTheta, ...
    U, D0, Dvoid, cfg, candidates);
phiPrincipal = filter_director_field(phiPrincipal, base.xPhys, H, Hs);
[rhoPrincipal, thetaPrincipal] = encode_idcp_orientation(phiPrincipal, m);
principal = evaluate_design(p, moments, options, xTopo, rhoPrincipal, ...
    thetaPrincipal, [], H, Hs, 8.0, cfg, D0, Dvoid, Kb, candidates, false);

postSeconds = toc(postTimer);
run = struct('representation', 'idcp', 'm', m, 'iterations', 0, ...
    'termination', 'one-pass post-processing', 'onlineSeconds', postSeconds, ...
    'meanIterationSeconds', NaN, 'history', struct(), ...
    'finalJ', principal.J, 'finalMu', principal.mu, ...
    'finalSigma', principal.sigma, 'finalVolume', principal.volume, ...
    'xTopo', xTopo, 'xRhoi', rhoPrincipal, ...
    'xTheta', thetaPrincipal, 'xAngle', [], 'xPhys', principal.xPhys, ...
    'orientation', phiPrincipal, 'finalState', principal);
end

function phi = principal_stress_field(p, xPhys, xRhoi, xTheta, U, ...
    D0, Dvoid, cfg, candidates)
phi = zeros(p.nely, p.nelx);
B = center_strain_matrix();
UeAll = U(p.edofMat);
m = size(xRhoi, 3);
nSub = numel(candidates);
for e = 1:p.ne
    Dn = zeros(3);
    for k = 1:nSub
        bits = dec2bin(k - 1, m);
        weight = 1;
        for v = 1:m
            if bits(v) == '0'
                weight = weight * (1 - xRhoi(e + (v - 1) * p.ne));
            else
                weight = weight * xRhoi(e + (v - 1) * p.ne);
            end
        end
        Dn = Dn + weight * candidates{k};
    end
    T = strain_transform(xTheta(e));
    Dsolid = T' * Dn * T;
    De = Dvoid + xPhys(e)^cfg.penal * (Dsolid - Dvoid);
    strain = B * UeAll(e, :)';
    stress = De * strain;
    tensor = [stress(1), stress(3); stress(3), stress(2)];
    [vectors, values] = eig((tensor + tensor') / 2);
    [~, index] = max(abs(diag(values)));
    vector = vectors(:, index);
    phi(e) = atan2(vector(2), vector(1));
end
phi = wrap_director_angle(phi);
end

function B = center_strain_matrix()
xi = 0; eta = 0;
dN = 0.25 * [-(1 - eta), (1 - eta), (1 + eta), -(1 + eta); ...
    -(1 - xi), -(1 + xi), (1 + xi), (1 - xi)];
coordinates = [-0.5, 0.5, 0.5, -0.5; -0.5, -0.5, 0.5, 0.5];
J = dN * coordinates';
dNxy = J \ dN;
B = zeros(3, 8);
B(1, 1:2:8) = dNxy(1, :);
B(2, 2:2:8) = dNxy(2, :);
B(3, 1:2:8) = dNxy(2, :);
B(3, 2:2:8) = dNxy(1, :);
end

function filtered = filter_director_field(phi, density, H, Hs)
weights = max(density(:), 0.05).^2;
cosine = H * (weights .* cos(2 * phi(:))) ./ max(H * weights, eps);
sine = H * (weights .* sin(2 * phi(:))) ./ max(H * weights, eps);
filtered = 0.5 * atan2(reshape(sine, size(phi)), reshape(cosine, size(phi)));
filtered = wrap_director_angle(filtered);
end

function combined = combine_sequential_runs(first, second, label)
combined = second;
combined.iterations = first.iterations + second.iterations;
combined.termination = sprintf('%s + %s', first.termination, second.termination);
combined.onlineSeconds = first.onlineSeconds + second.onlineSeconds;
combined.meanIterationSeconds = combined.onlineSeconds / combined.iterations;
combined.history.J = [first.history.J; second.history.J];
combined.history.mu = [first.history.mu; second.history.mu];
combined.history.sigma = [first.history.sigma; second.history.sigma];
combined.history.volume = [first.history.volume; second.history.volume];
combined.label = label;
combined.stageIterations = [first.iterations, second.iterations];
end

function output = add_principal_stress_diagnostic(output, outdir)
% Compare the concurrent orientation field with a one-pass nominal-stress
% replacement while holding the optimized topology fixed.
if isfield(output, 'principalStressDiagnostic')
    writetable(output.principalStressDiagnostic, ...
        fullfile(outdir, 'principal_stress_alignment_diagnostic.csv'));
    return;
end

p = output.strategyProblem;
moments = output.moments;
cfg = output.cfg;
concurrent = output.strategyRuns{1};
principalOnConcurrent = principal_stress_postprocess(p, moments, ...
    concurrent, cfg);

delta = 0.5 * acos(max(-1, min(1, ...
    cos(2 * (concurrent.orientation - principalOnConcurrent.orientation)))));
solid = concurrent.xPhys >= 0.5;
weights = concurrent.xPhys(solid);
deltaSolid = delta(solid);
weightedMean = sum(weights .* deltaSolid) / sum(weights);
weightedWithinTen = 100 * sum(weights(deltaSolid <= pi / 18)) / sum(weights);

diagnostic = table(nnz(solid), weightedMean * 180 / pi, ...
    median(deltaSolid) * 180 / pi, weightedWithinTen, ...
    concurrent.finalMu, concurrent.finalSigma, concurrent.finalJ, ...
    principalOnConcurrent.finalMu, principalOnConcurrent.finalSigma, ...
    principalOnConcurrent.finalJ, ...
    100 * (principalOnConcurrent.finalJ / concurrent.finalJ - 1), ...
    'VariableNames', {'SolidElements', 'DensityWeightedMeanDeviation_deg', ...
    'MedianDeviation_deg', 'DensityWeightedWithin10deg_percent', ...
    'ConcurrentMeanCompliance', 'ConcurrentStdCompliance', ...
    'ConcurrentObjective', 'PrincipalReplacementMeanCompliance', ...
    'PrincipalReplacementStdCompliance', 'PrincipalReplacementObjective', ...
    'RelativeObjectiveChange_percent'});

output.principalStressOnConcurrentTopology = principalOnConcurrent;
output.principalStressDiagnostic = diagnostic;
writetable(diagnostic, ...
    fullfile(outdir, 'principal_stress_alignment_diagnostic.csv'));
end

function row = summarize_run(method, study, p, run, m, nSub, nVariables)
row = empty_summary_row();
row.Study = string(study);
row.Method = string(method);
row.Mesh = string(sprintf('%d x %d', p.nelx, p.nely));
row.m = m;
row.Subintervals = nSub;
row.DesignVariables = nVariables;
row.Iterations = run.iterations;
row.Termination = string(run.termination);
row.OnlineTime_s = run.onlineSeconds;
row.FinalObjective = run.finalJ;
row.FinalMeanCompliance = run.finalMu;
row.FinalStdCompliance = run.finalSigma;
row.FinalVolumeFraction = run.finalVolume;
end

function row = empty_summary_row()
row = struct('Study', "", 'Method', "", 'Mesh', "", 'm', 0, ...
    'Subintervals', 0, 'DesignVariables', 0, 'Iterations', 0, ...
    'Termination', "", 'OnlineTime_s', 0, 'FinalObjective', 0, ...
    'FinalMeanCompliance', 0, 'FinalStdCompliance', 0, ...
    'FinalVolumeFraction', 0);
end

function row = summarize_initialization(method, initialName, p, run)
row = empty_initialization_row();
row.Method = string(method);
row.InitialOrientation = string(initialName);
row.Mesh = string(sprintf('%d x %d', p.nelx, p.nely));
row.Iterations = run.iterations;
row.Termination = string(run.termination);
row.OnlineTime_s = run.onlineSeconds;
row.FinalObjective = run.finalJ;
row.FinalMeanCompliance = run.finalMu;
row.FinalStdCompliance = run.finalSigma;
row.FinalVolumeFraction = run.finalVolume;
end

function row = empty_initialization_row()
row = struct('Method', "", 'InitialOrientation', "", 'Mesh', "", ...
    'Iterations', 0, 'Termination', "", 'OnlineTime_s', 0, ...
    'FinalObjective', 0, 'FinalMeanCompliance', 0, ...
    'FinalStdCompliance', 0, 'FinalVolumeFraction', 0);
end

function stats = summarize_initialization_statistics(T)
methods = unique(T.Method, 'stable');
rows = repmat(struct('Method', "", 'Runs', 0, 'BestObjective', 0, ...
    'MeanObjective', 0, 'StdObjective', 0, 'WorstObjective', 0, ...
    'RangePercentOfBest', 0, 'MeanIterations', 0, 'MeanOnlineTime_s', 0), ...
    numel(methods), 1);
for i = 1:numel(methods)
    mask = T.Method == methods(i);
    values = T.FinalObjective(mask);
    rows(i).Method = methods(i);
    rows(i).Runs = nnz(mask);
    rows(i).BestObjective = min(values);
    rows(i).MeanObjective = mean(values);
    rows(i).StdObjective = std(values);
    rows(i).WorstObjective = max(values);
    rows(i).RangePercentOfBest = 100 * (max(values) / min(values) - 1);
    rows(i).MeanIterations = mean(T.Iterations(mask));
    rows(i).MeanOnlineTime_s = mean(T.OnlineTime_s(mask));
end
stats = struct2table(rows);
end

function values = relative_to_reference(data, mask)
if nnz(mask) ~= 1
    error('Exactly one reference row is required.');
end
reference = data(mask);
values = 100 * (data / reference - 1);
end

function T = verify_direct_angle_gradient(moments, cfg)
p = column_problem(12, 18, cfg);
[D0, Dvoid] = init_material();
Kb = compute_K_basis();
options = solver_options(cfg, 'direct', 0, true, true);
[ix, iy] = meshgrid(1:p.nelx, 1:p.nely);
xTopo = 0.48 + 0.08 * sin(2 * pi * ix / p.nelx) .* ...
    cos(2 * pi * iy / p.nely);
xAngle = 0.35 * sin(pi * ix / p.nelx) .* cos(pi * iy / p.nely);
[H, Hs] = prepare_filter(p.nelx, p.nely, p.rminMin);
state = evaluate_design(p, moments, options, xTopo, [], [], xAngle, ...
    H, Hs, 3.0, cfg, D0, Dvoid, Kb, {}, true);

[~, topoIndex] = max(abs(state.dcTopo(:)));
[~, angleIndex] = max(abs(state.dcAngle(:)));
step = 1e-6;
analytical = [state.dcTopo(topoIndex); state.dcAngle(angleIndex)];
finiteDifference = zeros(2, 1);

plus = xTopo; minus = xTopo;
plus(topoIndex) = plus(topoIndex) + step;
minus(topoIndex) = minus(topoIndex) - step;
statePlus = evaluate_design(p, moments, options, plus, [], [], xAngle, ...
    H, Hs, 3.0, cfg, D0, Dvoid, Kb, {}, false);
stateMinus = evaluate_design(p, moments, options, minus, [], [], xAngle, ...
    H, Hs, 3.0, cfg, D0, Dvoid, Kb, {}, false);
finiteDifference(1) = (statePlus.J - stateMinus.J) / (2 * step);

plus = xAngle; minus = xAngle;
plus(angleIndex) = plus(angleIndex) + step;
minus(angleIndex) = minus(angleIndex) - step;
statePlus = evaluate_design(p, moments, options, xTopo, [], [], plus, ...
    H, Hs, 3.0, cfg, D0, Dvoid, Kb, {}, false);
stateMinus = evaluate_design(p, moments, options, xTopo, [], [], minus, ...
    H, Hs, 3.0, cfg, D0, Dvoid, Kb, {}, false);
finiteDifference(2) = (statePlus.J - stateMinus.J) / (2 * step);

relativeError = abs(analytical - finiteDifference) ./ ...
    max(abs([analytical, finiteDifference]), [], 2);
T = table(["Topology density"; "Direct angle"], ...
    [topoIndex; angleIndex], analytical, finiteDifference, relativeError, ...
    'VariableNames', {'Variable', 'LinearIndex', 'Analytical', ...
    'FiniteDifference', 'RelativeError'});
fprintf('\nDirect-angle gradient check (central difference, delta=1e-6):\n');
disp(T);
if any(relativeError > 1e-5)
    error('Direct-angle gradient check failed. Maximum relative error: %.3e', ...
        max(relativeError));
end
end

function make_all_figures(output, outdir)
plot_m_sensitivity(output, outdir);
plot_initialization_sensitivity(output, outdir);
plot_strategy_comparison(output, outdir);
export_strategy_streamline_figures(output, outdir);
end

function plot_m_sensitivity(output, outdir, style)
if nargin < 3 || isempty(style)
    style = 'streamline';
end
runs = output.mRuns;
tableData = output.mTable;
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
    'Position', [2 2 18 9.2]);
tiledlayout(fig, 1, numel(runs), 'TileSpacing', 'compact', 'Padding', 'compact');

for i = 1:numel(runs)
    ax = nexttile;
    r = runs{i};
    [xSmooth, ls] = post_process_smooth(r.xPhys, r.xRhoi, r.xTheta, r.m);
    close(gcf); % close standalone window from post_process_smooth
    
    if strcmp(style, 'streamline')
        % Streamline representation matching Figure 11 & Figure 14
        render_m_streamline_panel(ax, r.xPhys, r.xRhoi, r.xTheta, r.m, ls, xSmooth);
    else
        % Tuned strided discrete segment representation
        render_m_strided_segment_panel(ax, r.xPhys, r.xRhoi, r.xTheta, r.m, ls, xSmooth, 3, 2.2, 1.0);
    end
    
    panel = char('a' + i - 1);
    title(ax, sprintf('(%s) $m=%d$, $J=%.3f$', panel, ...
        tableData.m(i), tableData.FinalObjective(i)), ...
        'Interpreter', 'latex', 'FontWeight', 'normal', 'FontSize', 11);
end
exportgraphics(fig, fullfile(outdir, 'idcp_m_sensitivity_designs.pdf'), ...
    'ContentType', 'vector');
exportgraphics(fig, fullfile(outdir, 'idcp_m_sensitivity_designs.png'), ...
    'Resolution', 500);
close(fig);

root = fileparts(mfilename('fullpath'));
submittedDir = fullfile(root, '..', 'Robust_Fiber_Top_submitted');
if exist(submittedDir, 'dir')
    copyfile(fullfile(outdir, 'idcp_m_sensitivity_designs.pdf'), ...
        fullfile(submittedDir, 'idcp_m_sensitivity_designs.pdf'));
    if exist(fullfile(outdir, 'idcp_m_sensitivity_designs.png'), 'file')
        copyfile(fullfile(outdir, 'idcp_m_sensitivity_designs.png'), ...
            fullfile(submittedDir, 'idcp_m_sensitivity_designs.png'));
    end
end
end

function render_m_streamline_panel(ax, x_phys, x_rhoi, x_theta, m, ls, x_plot)
    [nely_orig, nelx_orig] = size(x_phys);
    n_sub = 2^m;
    U_orig = zeros(nely_orig, nelx_orig);
    V_orig = zeros(nely_orig, nelx_orig);
    is_solid = x_phys > ls * 0.5;
    for i = 1:nelx_orig
        for j = 1:nely_orig
            if is_solid(j, i)
                U_sum = 0; V_sum = 0;
                for k = 1:n_sub
                    bin_path = dec2bin(k-1, m);
                    W_k = 1.0;
                    for v = 1:m
                        rho_v = x_rhoi(j, i, v);
                        if bin_path(v) == '0'; W_k = W_k * (1 - rho_v);
                        else; W_k = W_k * rho_v; end
                    end
                    theta_mid = (2*k - 1 - n_sub) / (2 * n_sub) * pi;
                    theta_total = theta_mid + x_theta(j, i);
                    U_sum = U_sum + W_k * cos(theta_total);
                    V_sum = V_sum + W_k * (-sin(theta_total));
                end
                mag = sqrt(U_sum^2 + V_sum^2) + 1e-6;
                U_orig(j, i) = U_sum / mag;
                V_orig(j, i) = V_sum / mag;
            end
        end
    end
    K_smooth = ones(3,3); W_mask = double(is_solid);
    for pass = 1:2
        U_sum = conv2(U_orig .* W_mask, K_smooth, 'same');
        V_sum = conv2(V_orig .* W_mask, K_smooth, 'same');
        W_sum = conv2(W_mask, K_smooth, 'same');
        U_orig(is_solid) = U_sum(is_solid) ./ W_sum(is_solid);
        V_orig(is_solid) = V_sum(is_solid) ./ W_sum(is_solid);
        mag = sqrt(U_orig.^2 + V_orig.^2) + 1e-6;
        U_orig(is_solid) = U_orig(is_solid) ./ mag(is_solid);
        V_orig(is_solid) = V_orig(is_solid) ./ mag(is_solid);
    end
    pad = 8;
    nely = nely_orig + 2*pad; nelx = nelx_orig + 2*pad;
    U = zeros(nely, nelx); V = zeros(nely, nelx);
    U(pad+1:pad+nely_orig, pad+1:pad+nelx_orig) = U_orig .* x_phys;
    V(pad+1:pad+nely_orig, pad+1:pad+nelx_orig) = V_orig .* x_phys;
    N_all = nely * nelx; idx_map = reshape(1:N_all, nely, nelx);
    idx1_x = reshape(idx_map(:, 1:end-1), [], 1); idx2_x = reshape(idx_map(:, 2:end), [], 1);
    idx1_y = reshape(idx_map(1:end-1, :), [], 1); idx2_y = reshape(idx_map(2:end, :), [], 1);
    I = [idx1_x; idx2_x; idx1_y; idx2_y]; J = [idx2_x; idx1_x; idx2_y; idx1_y];
    S = ones(length(I), 1); A = sparse(I, J, S, N_all, N_all);
    D = sparse(1:N_all, 1:N_all, sum(A, 2), N_all, N_all); L = A - D;
    target_x = 0.5 * (-V(idx2_x) - V(idx1_x)); target_y = 0.5 * ( U(idx2_y) + U(idx1_y));
    b_vec = accumarray(idx1_x, target_x, [N_all, 1]) + ...
            accumarray(idx2_x, -target_x, [N_all, 1]) + ...
            accumarray(idx1_y, target_y, [N_all, 1]) + ...
            accumarray(idx2_y, -target_y, [N_all, 1]);
    L(1,:) = 0; L(1,1) = 1; b_vec(1) = 0;
    psi_vec = L \ b_vec; psi_padded = reshape(psi_vec, nely, nelx);
    psi_orig = psi_padded(pad+1:pad+nely_orig, pad+1:pad+nelx_orig);
    
    x_phys_pad = padarray(x_plot, [1 1], 0);
    [X_pad, Y_pad] = meshgrid(0:nelx_orig+1, 0:nely_orig+1);
    contourf(ax, X_pad, Y_pad, x_phys_pad, [ls, max(x_plot(:))+1], 'LineColor', 'none', 'FaceColor', [0.88 0.88 0.88]);
    hold(ax, 'on');
    
    [X_grid, Y_grid] = meshgrid(1:nelx_orig, 1:nely_orig);
    scale = 4;
    [X_fine, Y_fine] = meshgrid(linspace(1, nelx_orig, nelx_orig*scale), linspace(1, nely_orig, nely_orig*scale));
    psi_fine = interp2(X_grid, Y_grid, psi_orig, X_fine, Y_fine, 'cubic');
    phys_fine = interp2(X_grid, Y_grid, x_plot, X_fine, Y_fine, 'linear');
    solid_fine = interp2(X_grid, Y_grid, double(x_plot >= ls), X_fine, Y_fine, 'nearest', 0) > 0.5;
    psi_fine((phys_fine < (ls + 0.05)) | ~solid_fine) = NaN;
    spacing = 2; psi_active = psi_fine(~isnan(psi_fine));
    if ~isempty(psi_active)
        psi_min = min(psi_active); psi_max = max(psi_active);
        margin = 0.5 * spacing;
        levels = (psi_min + margin) : spacing : (psi_max - margin);
        if isempty(levels); levels = (psi_min + psi_max)/2; end
        if length(levels) == 1; levels = [levels, levels]; end
        contour(ax, X_fine, Y_fine, psi_fine, levels, 'Color', [0.00 0.20 0.85], 'LineWidth', 1.1);
    end
    outside_pad = double(x_phys_pad < ls);
    contourf(ax, X_pad, Y_pad, outside_pad, [0.5 1.5], 'LineColor', 'none', 'FaceColor', 'w');
    contour(ax, X_pad, Y_pad, x_phys_pad, [ls, ls], 'LineColor', 'k', 'LineWidth', 1.5);
    set(ax, 'YDir', 'reverse'); axis(ax, 'equal'); axis(ax, 'tight'); axis(ax, 'off');
end

function render_m_strided_segment_panel(ax, x_phys, x_rhoi, x_theta, m, ls, x_plot, stride, len_mult, lw)
    [nely, nelx] = size(x_phys);
    x_phys_pad = padarray(x_plot, [1 1], 0);
    [X_pad, Y_pad] = meshgrid(0:nelx+1, 0:nely+1);
    contourf(ax, X_pad, Y_pad, x_phys_pad, [ls, max(x_plot(:))+1], 'LineColor', 'none', 'FaceColor', [0.88 0.88 0.88]);
    hold(ax, 'on');
    n_sub = 2^m; color_map = lines(n_sub); half_len = 0.5 * stride * len_mult;
    for k_plot = 1:n_sub
        plot_x = []; plot_y = [];
        for i = round(stride/2):stride:nelx
            for j = round(stride/2):stride:nely
                if x_plot(j, i) >= ls
                    max_W = -1; k_max = 1;
                    for k = 1:n_sub
                        bin_path = dec2bin(k-1, m); W_k = 1.0;
                        for v = 1:m
                            rho_v = x_rhoi(j, i, v);
                            if bin_path(v) == '0'; W_k = W_k * (1 - rho_v);
                            else; W_k = W_k * rho_v; end
                        end
                        if W_k > max_W; max_W = W_k; k_max = k; end
                    end
                    if k_max == k_plot
                        theta_mid = (2*k_max - 1 - n_sub) / (2 * n_sub) * pi;
                        theta_total = theta_mid + x_theta(j, i);
                        dx = half_len * cos(theta_total); dy = -half_len * sin(theta_total);
                        plot_x = [plot_x, i - dx, i + dx, NaN];
                        plot_y = [plot_y, j - dy, j + dy, NaN];
                    end
                end
            end
        end
        if ~isempty(plot_x)
            plot(ax, plot_x, plot_y, 'Color', color_map(k_plot, :), 'LineWidth', lw);
        end
    end
    outside_pad = double(x_phys_pad < ls);
    contourf(ax, X_pad, Y_pad, outside_pad, [0.5 1.5], 'LineColor', 'none', 'FaceColor', 'w');
    contour(ax, X_pad, Y_pad, x_phys_pad, [ls, ls], 'LineColor', 'k', 'LineWidth', 1.5);
    set(ax, 'YDir', 'reverse'); axis(ax, 'equal'); axis(ax, 'tight'); axis(ax, 'off');
end

function plot_initialization_sensitivity(output, outdir)
T = output.initializationTable;
methods = unique(T.Method, 'stable');
colors = [0.00 0.45 0.70; 0.84 0.37 0.00];
markers = {'o', 's'};
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
    'Position', [2 2 12.5 7.2]);
ax = axes(fig); hold(ax, 'on');
for i = 1:numel(methods)
    mask = T.Method == methods(i);
    values = T.FinalObjective(mask);
    x = (1:nnz(mask)) + (i - 1.5) * 0.12;
    plot(ax, x, values, markers{i}, 'Color', colors(i, :), ...
        'MarkerFaceColor', colors(i, :), 'MarkerSize', 5, ...
        'LineStyle', 'none', 'DisplayName', char(methods(i)));
    plot(ax, [0.65, nnz(mask) + 0.35], mean(values) * [1 1], '--', ...
        'Color', colors(i, :), 'LineWidth', 0.9, 'HandleVisibility', 'off');
end
set(ax, 'XTick', 1:numel(output.initialFields), ...
    'XTickLabel', {'-60', '-20', '+20', '+60', 'smooth'});
xlabel(ax, 'Matched initial orientation field');
ylabel(ax, 'Final robust objective, J');
legend(ax, 'Location', 'best', 'Box', 'off');
format_axes(ax);
exportgraphics(fig, fullfile(outdir, 'parameterization_initialization.pdf'), ...
    'ContentType', 'vector');
exportgraphics(fig, fullfile(outdir, 'parameterization_initialization.png'), ...
    'Resolution', 500);
close(fig);
end

function plot_strategy_comparison(output, outdir)
runs = output.strategyRuns;
names = output.strategyNames;
T = output.strategyTable;
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
    'Position', [2 2 18 10.2]);
layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:numel(runs)
    ax = nexttile(layout);
    plot_design_field(ax, runs{i}.xPhys, runs{i}.orientation);
    panel = char('a' + i - 1);
    title(ax, sprintf('(%s) %s\\ $J=%.3f$', panel, names{i}, ...
        T.FinalObjective(i)), 'Interpreter', 'latex', 'FontWeight', 'normal');
end
exportgraphics(fig, fullfile(outdir, 'optimization_strategy_designs.pdf'), ...
    'ContentType', 'vector');
exportgraphics(fig, fullfile(outdir, 'optimization_strategy_designs.png'), ...
    'Resolution', 500);
close(fig);
end

function export_strategy_streamline_figures(output, outdir)
% Export one paper-ready PDF per strategy: smoothed boundary plus streamlines.
runs = output.strategyRuns;
names = output.strategyNames;
slugs = {'concurrent_idcp', 'concurrent_direct_angle', ...
    'sequential_idcp', 'principal_stress'};

for i = 1:numel(runs)
    run = runs{i};
    if i == 2
        % Visualization only: encode the physical direct-angle field into
        % the four IDCP subintervals so the existing streamline renderer
        % reproduces the same physical direction.
        mPlot = 2;
        [rhoPlot, thetaPlot] = encode_idcp_orientation(run.orientation, mPlot);
    else
        mPlot = 2;
        rhoPlot = run.xRhoi;
        thetaPlot = run.xTheta;
    end

    % Equal-volume smoothed density and its level set.
    [xSmooth, ls] = post_process_smooth(run.xPhys, ...
        rhoPlot, thetaPlot, mPlot);
    close(gcf);

    % Streamline rendering uses xSmooth for the boundary/air mask while
    if i == 4
        post_process_streamline_director(run.xPhys, run.orientation, xSmooth, ls, '', 'keep');
    else
        post_process_streamline_MBB(run.xPhys, rhoPlot, thetaPlot, ...
            mPlot, ls, xSmooth);
    end
    fig = gcf;
    set(fig, 'Color', 'w', 'Units', 'centimeters', ...
        'Position', [2 2 8.4 9.0], 'PaperPositionMode', 'auto');

    label = sprintf('$\\mu(C_{\\omega}) = %.2f,\\quad \\sigma(C_{\\omega}) = %.2f,\\quad J = %.2f$', ...
        run.finalMu, run.finalSigma, run.finalJ);
    annotation(fig, 'textbox', [0.02 0.002 0.96 0.045], ...
        'String', label, 'Interpreter', 'latex', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontName', 'Times New Roman', 'FontSize', 8.5, ...
        'EdgeColor', 'none');

    pdfName = sprintf('strategy_%s_streamline.pdf', slugs{i});
    try
        exportgraphics(fig, fullfile(outdir, pdfName), ...
            'ContentType', 'vector');
    catch
        exportgraphics(fig, fullfile(outdir, sprintf('strategy_%s_streamline_new.pdf', slugs{i})), ...
            'ContentType', 'vector');
    end
    pngName = sprintf('strategy_%s_streamline.png', slugs{i});
    exportgraphics(fig, fullfile(outdir, pngName), ...
        'Resolution', 300);
    close(fig);
end
end
function plot_design_field(ax, density, phi)
imagesc(ax, 1 - density);
colormap(ax, gray(256));
caxis(ax, [0 1]);
axis(ax, 'image'); axis(ax, 'ij'); axis(ax, 'off'); hold(ax, 'on');
[nely, nelx] = size(density);
stride = max(2, round(min(nelx, nely) / 24));
lengthScale = 0.72 * stride;
for ix = 1:stride:nelx
    for iy = 1:stride:nely
        if density(iy, ix) >= 0.45
            dx = 0.5 * lengthScale * cos(phi(iy, ix));
            dy = -0.5 * lengthScale * sin(phi(iy, ix));
            plot(ax, [ix - dx, ix + dx], [iy - dy, iy + dy], ...
                '-', 'Color', [0.00 0.45 0.70], 'LineWidth', 0.55);
        end
    end
end
xlim(ax, [0.5 nelx + 0.5]); ylim(ax, [0.5 nely + 0.5]);
set(ax, 'FontName', 'Times New Roman', 'FontSize', 8.5);
end

function format_axes(ax)
set(ax, 'FontName', 'Times New Roman', 'FontSize', 8.5, ...
    'LineWidth', 0.75, 'Box', 'on');
grid(ax, 'on'); ax.GridAlpha = 0.15;
end

function write_latex_rows(output, outdir)
fid = fopen(fullfile(outdir, 'latex_table_rows.txt'), 'w');
if fid < 0
    error('Could not create LaTeX row file.');
end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>

fprintf(fid, '%% IDCP subdivision sensitivity\n');
T = output.mTable;
for i = 1:height(T)
    fprintf(fid, '$%d$ & $%d$ & %d & %d & %.4f & %.4f & %.4f & %.4f & %.2f \\\\\n', ...
        T.m(i), T.Subintervals(i), T.DesignVariables(i), T.Iterations(i), ...
        T.FinalMeanCompliance(i), T.FinalStdCompliance(i), ...
        T.FinalObjective(i), T.FinalVolumeFraction(i), T.OnlineTime_s(i));
end

fprintf(fid, '\n%% Initialization sensitivity summary\n');
T = output.initializationStats;
for i = 1:height(T)
    fprintf(fid, '%s & %d & %.4f & %.4f $\\pm$ %.4f & %.4f & %.3f \\\\\n', ...
        T.Method(i), T.Runs(i), T.BestObjective(i), T.MeanObjective(i), ...
        T.StdObjective(i), T.WorstObjective(i), T.RangePercentOfBest(i));
end

fprintf(fid, '\n%% Optimization-strategy comparison\n');
T = output.strategyTable;
for i = 1:height(T)
    fprintf(fid, '%s & %d & %.4f & %.4f & %.4f & %.4f & %+.3f \\\\\n', ...
        T.Method(i), T.Iterations(i), T.FinalMeanCompliance(i), ...
        T.FinalStdCompliance(i), T.FinalObjective(i), ...
        T.FinalVolumeFraction(i), ...
        T.RelativeObjectiveToConcurrentIDCP_percent(i));
end
end
