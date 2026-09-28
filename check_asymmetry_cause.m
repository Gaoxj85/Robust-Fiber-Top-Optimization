function check_asymmetry_cause()
scriptDir = fileparts(mfilename('fullpath'));
addpath(scriptDir);

load(fullfile(scriptDir, 'IDCP_concurrency_paper', 'idcp_concurrency_results.mat'));
cfg = output.cfg;
moments = output.moments;
p = output.strategyProblem;

phiVertical = -pi / 2 * ones(p.nely, p.nelx);

% 1. Check IDCP encoding of phiVertical
[D0, Dvoid] = init_material();
Kb = compute_K_basis();
candidates = generate_candidates(D0, 4);

[rhoi, thetaLocal] = encode_idcp_orientation(phiVertical, 2);
fprintf('--- IDCP Encoding of phiVertical = -pi/2 ---\n');
fprintf('rhoi(1,1,:) = [%.2f, %.2f]\n', rhoi(1,1,1), rhoi(1,1,2));
fprintf('thetaLocal(1,1) = %.4f rad (%.2f deg)\n', thetaLocal(1,1), thetaLocal(1,1)*180/pi);

% Evaluate initial state
[H, Hs] = prepare_filter(p.nelx, p.nely, p.rminStart);
xTopo = 0.5 * ones(p.nely, p.nelx);

optionsIDCP = solver_options(cfg, 'idcp', 2, true, true);
stateIDCP = evaluate_design(p, moments, optionsIDCP, xTopo, rhoi, thetaLocal, [], H, Hs, 1.0, cfg, D0, Dvoid, Kb, candidates, true);

% Check symmetry of gradients
% If problem is left-right symmetric, dcTopo should satisfy: dcTopo(y, x) == dcTopo(y, nelx - x + 1)
dcTopo = stateIDCP.dcTopo;
topo_asymm = norm(dcTopo - fliplr(dcTopo), 'fro') / norm(dcTopo, 'fro');
fprintf('IDCP iter 1 dcTopo asymmetry: %.4e\n', topo_asymm);

dcTheta = stateIDCP.dcTheta;
% theta should be anti-symmetric: theta(y, x) == -theta(y, nelx - x + 1)
theta_anti_asymm = norm(dcTheta + fliplr(dcTheta), 'fro') / (norm(dcTheta, 'fro') + 1e-12);
fprintf('IDCP iter 1 dcTheta anti-symmetry error: %.4e\n', theta_anti_asymm);

dcRhoi1 = stateIDCP.dcRhoi(:,:,1);
dcRhoi2 = stateIDCP.dcRhoi(:,:,2);
fprintf('IDCP iter 1 dcRhoi(:,:,1) asymmetry: %.4e\n', norm(dcRhoi1 - fliplr(dcRhoi1), 'fro') / norm(dcRhoi1, 'fro'));
fprintf('IDCP iter 1 dcRhoi(:,:,2) asymmetry: %.4e\n', norm(dcRhoi2 - fliplr(dcRhoi2), 'fro') / norm(dcRhoi2, 'fro'));

% 2. Check Direct Angle initial state
optionsDirect = solver_options(cfg, 'direct', 0, true, true);
xAngle = -pi/2 * ones(p.nely, p.nelx);
stateDirect = evaluate_design(p, moments, optionsDirect, xTopo, [], [], xAngle, H, Hs, 1.0, cfg, D0, Dvoid, Kb, {}, true);
dcTopoDir = stateDirect.dcTopo;
fprintf('\n--- Direct Angle iter 1 ---\n');
fprintf('Direct Angle iter 1 dcTopo asymmetry: %.4e\n', norm(dcTopoDir - fliplr(dcTopoDir), 'fro') / norm(dcTopoDir, 'fro'));
dcAngle = stateDirect.dcAngle;
fprintf('Direct Angle iter 1 dcAngle anti-symmetry error: %.4e\n', norm(dcAngle + fliplr(dcAngle), 'fro') / (norm(dcAngle, 'fro') + 1e-12));
fprintf('Direct Angle min(dcAngle): %.4e, max(dcAngle): %.4e\n', min(dcAngle(:)), max(dcAngle(:)));

% 3. Check what happened after 1 MMA update step!
mmaState = struct();
[xTopo1, xRhoi1, xTheta1, ~, ~] = update_active_variables(xTopo, rhoi, thetaLocal, [], stateIDCP, p, optionsIDCP, cfg, 1, mmaState);
fprintf('\n--- After MMA Step 1 (IDCP) ---\n');
fprintf('xTopo1 asymmetry: %.4e\n', norm(xTopo1 - fliplr(xTopo1), 'fro') / norm(xTopo1, 'fro'));
fprintf('xTheta1 anti-symmetry error: %.4e\n', norm(xTheta1 + fliplr(xTheta1), 'fro') / (norm(xTheta1, 'fro') + 1e-12));
fprintf('xRhoi1(:,:,1) asymmetry: %.4e\n', norm(xRhoi1(:,:,1) - fliplr(xRhoi1(:,:,1)), 'fro') / norm(xRhoi1(:,:,1), 'fro'));

% 4. Now compare with standard Robust_Column_Directional initial state:
% xRhoi = 0.5, xTheta = 0
xRhoi_sym = 0.5 * ones(p.nely, p.nelx, 2);
xTheta_sym = zeros(p.nely, p.nelx);
state_sym = evaluate_design(p, moments, optionsIDCP, xTopo, xRhoi_sym, xTheta_sym, [], H, Hs, 1.0, cfg, D0, Dvoid, Kb, candidates, true);
dcTopo_sym = state_sym.dcTopo;
fprintf('\n--- Standard Symmetric Initial State (rhoi=0.5, theta=0) ---\n');
fprintf('dcTopo asymmetry: %.4e\n', norm(dcTopo_sym - fliplr(dcTopo_sym), 'fro') / norm(dcTopo_sym, 'fro'));
[xTopo_s1, xRhoi_s1, xTheta_s1, ~, ~] = update_active_variables(xTopo, xRhoi_sym, xTheta_sym, [], state_sym, p, optionsIDCP, cfg, 1, mmaState);
fprintf('After MMA step 1, xTopo asymmetry: %.4e\n', norm(xTopo_s1 - fliplr(xTopo_s1), 'fro') / norm(xTopo_s1, 'fro'));
fprintf('After MMA step 1, xTheta anti-symmetry error: %.4e\n', norm(xTheta_s1 + fliplr(xTheta_s1), 'fro') / (norm(xTheta_s1, 'fro') + 1e-12));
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

function phi = wrap_director_angle(phi)
phi = mod(phi + pi / 2, pi) - pi / 2;
end
