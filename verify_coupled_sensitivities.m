% Verification of coupled robust sensitivities
% -------------------------------------------------------------------------
% This script verifies the robust objective gradients with respect to the
% original topology density, both IDCP sub-interval variables, and the local
% continuous angle. It compares:
%   (1) the original coupled weight-matrix contraction;
%   (2) the eigenvalue-decomposition equivalent-displacement formulation;
%   (3) central finite differences over a step-size sweep.

clear; clc; close all;

script_dir = fileparts(mfilename('fullpath'));
addpath(script_dir);
output_dir = fullfile(script_dir, 'Phase4_validation_results');
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

%% Controlled verification problem
cfg.nelx = 24;
cfg.nely = 12;
cfg.m = 2;
cfg.n_sub = 2^cfg.m;
cfg.rmin = 2.2;
cfg.beta = 2.0;
cfg.eta = 0.5;
cfg.penal_topo = 3.0;
cfg.penal_rho = 1.0;
cfg.alpha = 1.3;
cfg.theta_bound = pi/(2*cfg.n_sub);
cfg.steps = [1e-2 3e-3 1e-3 3e-4 1e-4 3e-5 1e-5 3e-6 1e-6];

[D0, D_void] = init_material();
K_basis = compute_K_basis();
D_candidates = generate_candidates(D0, cfg.n_sub);
[F_basis, freedofs, edofMat, Iar, ndof] = ...
    cantilever_mesh(cfg.nelx, cfg.nely);
[H, Hs] = prepare_filter(cfg.nelx, cfg.nely, cfg.rmin);

% Smooth, nonuniform, interior variables avoid bound effects and vanishing
% gradients while exercising the full filtering and IDCP chains.
[xx, yy] = meshgrid(linspace(0,1,cfg.nelx), ...
    linspace(0,1,cfg.nely));
x_topo = 0.48 + 0.16*sin(2*pi*xx).*cos(pi*yy) ...
    + 0.04*cos(3*pi*yy);
x_rhoi = zeros(cfg.nely, cfg.nelx, cfg.m);
x_rhoi(:,:,1) = 0.44 + 0.14*cos(1.5*pi*xx).*sin(pi*yy);
x_rhoi(:,:,2) = 0.56 + 0.13*sin(pi*xx).*cos(1.5*pi*yy);
x_theta = 0.55*cfg.theta_bound*sin(1.5*pi*xx).*sin(pi*yy) ...
    + 0.12*cfg.theta_bound*cos(2*pi*yy);

% Analytically known second- and fourth-order moments of a correlated,
% noncentral four-dimensional Gaussian load-coefficient vector.
mu_xi = [0.12; 1.00; -0.08; -0.88];
L = [ 0.080  0      0      0; ...
      0.025  0.125  0      0; ...
      0.010 -0.018  0.060  0; ...
     -0.015  0.035  0.012  0.105];
Sigma_xi = L*L';
[Xi2, Xi4] = gaussian_raw_moments(mu_xi, Sigma_xi);

problem = struct('cfg', cfg, 'D_void', D_void, ...
    'D_candidates', {D_candidates}, 'K_basis', K_basis, ...
    'F_basis', F_basis, 'freedofs', freedofs, ...
    'edofMat', edofMat, 'Iar', Iar, 'ndof', ndof, ...
    'H', H, 'Hs', Hs, 'Xi2', Xi2, 'Xi4', Xi4);

state = struct('x_topo', x_topo, 'x_rhoi', x_rhoi, ...
    'x_theta', x_theta);

%% Analytical gradients through two equivalent formulations
base = evaluate_robust_state(state, problem, true);
fprintf('Base objective: J = %.12g (mu = %.12g, sigma = %.12g)\n', ...
    base.J, base.mu_C, base.sigma_C);

equivalence = struct();
equivalence.Topology = relative_array_error( ...
    base.grad_evd.topology, base.grad_direct.topology);
equivalence.Subinterval1 = relative_array_error( ...
    base.grad_evd.rhoi(:,:,1), base.grad_direct.rhoi(:,:,1));
equivalence.Subinterval2 = relative_array_error( ...
    base.grad_evd.rhoi(:,:,2), base.grad_direct.rhoi(:,:,2));
equivalence.Angle = relative_array_error( ...
    base.grad_evd.theta, base.grad_direct.theta);

fprintf('EVD/direct-contraction relative array errors:\n');
fprintf('  topology     %.3e\n', equivalence.Topology);
fprintf('  subinterval1 %.3e\n', equivalence.Subinterval1);
fprintf('  subinterval2 %.3e\n', equivalence.Subinterval2);
fprintf('  angle        %.3e\n', equivalence.Angle);

%% Representative variables selected objectively by gradient magnitude
interior_topo = x_topo > 0.15 & x_topo < 0.85;
interior_rhoi1 = x_rhoi(:,:,1) > 0.15 & x_rhoi(:,:,1) < 0.85;
interior_rhoi2 = x_rhoi(:,:,2) > 0.15 & x_rhoi(:,:,2) < 0.85;
interior_theta = abs(x_theta) < 0.80*cfg.theta_bound;

idx_topo = largest_masked_index(abs(base.grad_evd.topology), interior_topo);
idx_rho1 = largest_masked_index(abs(base.grad_evd.rhoi(:,:,1)), interior_rhoi1);
idx_rho2 = largest_masked_index(abs(base.grad_evd.rhoi(:,:,2)), interior_rhoi2);
idx_theta = largest_masked_index(abs(base.grad_evd.theta), interior_theta);

tests = struct( ...
    'name', {'Topology density', 'IDCP variable 1', ...
             'IDCP variable 2', 'Local angle'}, ...
    'symbol', {'$\rho_{0,e}$', '$\rho_{1,e}$', ...
               '$\rho_{2,e}$', '$\theta_e$'}, ...
    'group', {'topology', 'rhoi1', 'rhoi2', 'theta'}, ...
    'index', {idx_topo, idx_rho1, idx_rho2, idx_theta});

n_tests = numel(tests);
n_steps = numel(cfg.steps);
fd_values = zeros(n_tests, n_steps);
relative_errors = zeros(n_tests, n_steps);
analytical_values = zeros(n_tests, 1);

for itest = 1:n_tests
    analytical_values(itest) = analytical_component( ...
        base.grad_evd, tests(itest), cfg.theta_bound);
    fprintf('\n%s at linear index %d: analytical = %.12g\n', ...
        tests(itest).name, tests(itest).index, analytical_values(itest));

    for ih = 1:n_steps
        h = cfg.steps(ih);
        [state_plus, state_minus, physical_step] = perturb_state( ...
            state, tests(itest), h, cfg.theta_bound);
        J_plus = evaluate_robust_state(state_plus, problem, false).J;
        J_minus = evaluate_robust_state(state_minus, problem, false).J;
        fd_values(itest, ih) = (J_plus-J_minus) / (2*physical_step);

        % Convert dJ/dtheta to dJ/d(theta/theta_bound) so that all reported
        % derivatives correspond to the perturbed dimensionless variables.
        if strcmp(tests(itest).group, 'theta')
            fd_values(itest, ih) = fd_values(itest, ih) * cfg.theta_bound;
        end
        relative_errors(itest, ih) = symmetric_relative_error( ...
            analytical_values(itest), fd_values(itest, ih));
        fprintf('  h=%8.1e  FD=% .12e  rel.err=% .3e\n', ...
            h, fd_values(itest, ih), relative_errors(itest, ih));
    end
end

%% Machine-readable outputs
detail_rows = n_tests*n_steps;
Variable = strings(detail_rows,1);
Symbol = strings(detail_rows,1);
LinearIndex = zeros(detail_rows,1);
Step = zeros(detail_rows,1);
Analytical = zeros(detail_rows,1);
FiniteDifference = zeros(detail_rows,1);
SymmetricRelativeError = zeros(detail_rows,1);

irow = 0;
for itest = 1:n_tests
    for ih = 1:n_steps
        irow = irow+1;
        Variable(irow) = tests(itest).name;
        Symbol(irow) = tests(itest).symbol;
        LinearIndex(irow) = tests(itest).index;
        Step(irow) = cfg.steps(ih);
        Analytical(irow) = analytical_values(itest);
        FiniteDifference(irow) = fd_values(itest,ih);
        SymmetricRelativeError(irow) = relative_errors(itest,ih);
    end
end

detail_table = table(Variable, Symbol, LinearIndex, Step, Analytical, ...
    FiniteDifference, SymmetricRelativeError);
writetable(detail_table, fullfile(output_dir, ...
    'sensitivity_step_sweep.csv'));

summary_rows = repmat(struct(), n_tests, 1);
for itest = 1:n_tests
    [min_error, idx_min] = min(relative_errors(itest,:));
    [~, idx_report] = min(abs(cfg.steps-1e-4));
    summary_rows(itest).Variable = string(tests(itest).name);
    summary_rows(itest).Symbol = string(tests(itest).symbol);
    summary_rows(itest).LinearIndex = tests(itest).index;
    summary_rows(itest).AnalyticalGradient = analytical_values(itest);
    summary_rows(itest).FDGradientAt1eMinus4 = fd_values(itest,idx_report);
    summary_rows(itest).RelErrorAt1eMinus4 = relative_errors(itest,idx_report);
    summary_rows(itest).MinimumRelError = min_error;
    summary_rows(itest).StepAtMinimum = cfg.steps(idx_min);
end
summary_table = struct2table(summary_rows);
writetable(summary_table, fullfile(output_dir, ...
    'sensitivity_validation_summary.csv'));

equivalence_table = struct2table(equivalence, 'AsArray', true);
writetable(equivalence_table, fullfile(output_dir, ...
    'evd_direct_equivalence.csv'));

save(fullfile(output_dir, 'sensitivity_validation.mat'), ...
    'cfg', 'mu_xi', 'Sigma_xi', 'Xi2', 'Xi4', 'state', ...
    'tests', 'analytical_values', 'fd_values', 'relative_errors', ...
    'summary_table', 'detail_table', 'equivalence_table');

%% Publication-quality step-size figure
colors = [0.00 0.45 0.70; 0.84 0.37 0.00; ...
          0.00 0.62 0.45; 0.80 0.47 0.65];
markers = {'o','s','^','d'};

fig = figure('Color', 'w', 'Units', 'centimeters', ...
    'Position', [2 2 9.0 6.8]);
ax = axes(fig, 'Position', [0.16 0.17 0.80 0.78]);
set(ax, 'XScale', 'log', 'YScale', 'log');
hold(ax, 'on');
for itest = 1:n_tests
    plot(ax, cfg.steps, relative_errors(itest,:), ...
        ['-' markers{itest}], 'Color', colors(itest,:), ...
        'MarkerFaceColor', 'w', 'MarkerSize', 4.2, ...
        'LineWidth', 1.05, 'DisplayName', tests(itest).symbol);
end
set(ax, 'XDir', 'reverse', 'FontName', 'Times New Roman', ...
    'FontSize', 8.5, 'LineWidth', 0.75, 'TickDir', 'in', ...
    'Box', 'on', 'XMinorTick', 'on', 'YMinorTick', 'on');
xlabel(ax, 'Finite-difference step', 'FontName', 'Times New Roman', ...
    'FontSize', 9);
ylabel(ax, 'Symmetric relative error', 'FontName', ...
    'Times New Roman', 'FontSize', 9);
grid(ax, 'on');
ax.GridAlpha = 0.15;
ax.XMinorGrid = 'off';
ax.YMinorGrid = 'off';
legend(ax, 'Location', 'best', 'Interpreter', 'latex', ...
    'FontName', 'Times New Roman', 'FontSize', 8, 'Box', 'off');
exportgraphics(fig, fullfile(output_dir, ...
    'sensitivity_step_sweep.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(output_dir, ...
    'sensitivity_step_sweep.png'), 'Resolution', 600);
close(fig);

fprintf('\nSensitivity validation summary:\n');
disp(summary_table);
fprintf('Saved validation outputs in:\n%s\n', output_dir);

%% Local functions
function out = evaluate_robust_state(state, problem, need_gradients)
    c = problem.cfg;
    [x_tilde, x_phys] = filter_variables(state.x_topo, ...
        problem.H, problem.Hs, c.beta, c.eta);
    sK = compute_element_stiffness(x_phys, state.x_rhoi, state.x_theta, ...
        problem.D_candidates, problem.D_void, c.penal_topo, ...
        c.penal_rho, problem.K_basis);
    K = sparse(problem.Iar(:,1), problem.Iar(:,2), sK, ...
        problem.ndof, problem.ndof);
    K = (K+K')/2;
    U_basis = zeros(problem.ndof, size(problem.F_basis,2));
    U_basis(problem.freedofs,:) = K(problem.freedofs,problem.freedofs) \ ...
        problem.F_basis(problem.freedofs,:);
    C_basis = U_basis' * problem.F_basis;
    [mu_C, sigma_C, W] = robust_statistics_and_weights( ...
        problem.Xi2, problem.Xi4, C_basis, c.alpha);

    out.J = mu_C + c.alpha*sigma_C;
    out.mu_C = mu_C;
    out.sigma_C = sigma_C;
    out.C_basis = C_basis;
    out.W = W;
    if ~need_gradients
        return;
    end

    [Q, Lambda] = eig(W);
    lambda = diag(Lambda);
    U_eq = U_basis*Q;
    g_rho_phys = zeros(c.nely,c.nelx);
    g_rhoi = zeros(c.nely,c.nelx,c.m);
    g_theta = zeros(c.nely,c.nelx);
    for i = 1:numel(lambda)
        [gr, gri, gt] = compute_sensitivities(x_phys, state.x_rhoi, ...
            state.x_theta, U_eq(:,i), problem.edofMat, ...
            problem.D_candidates, problem.D_void, c.penal_topo, ...
            c.penal_rho, problem.K_basis);
        g_rho_phys = g_rho_phys + lambda(i)*gr;
        g_rhoi = g_rhoi + lambda(i)*gri;
        g_theta = g_theta + lambda(i)*gt;
    end
    g_topo = filter_sensitivities(g_rho_phys, x_tilde, ...
        problem.H, problem.Hs, c.beta, c.eta);
    out.grad_evd = struct('topology', g_topo, 'rhoi', g_rhoi, ...
        'theta', g_theta);

    [gd_rho_phys, gd_rhoi, gd_theta] = ...
        direct_weighted_sensitivities(x_phys, state.x_rhoi, ...
        state.x_theta, U_basis, W, problem.edofMat, ...
        problem.D_candidates, problem.D_void, c.penal_topo, ...
        c.penal_rho, problem.K_basis);
    gd_topo = filter_sensitivities(gd_rho_phys, x_tilde, ...
        problem.H, problem.Hs, c.beta, c.eta);
    out.grad_direct = struct('topology', gd_topo, 'rhoi', gd_rhoi, ...
        'theta', gd_theta);
end

function [mu_C, sigma_C, W] = robust_statistics_and_weights( ...
        Xi2, Xi4, C_basis, alpha)
    n = size(C_basis,1);
    mu_C = sum(Xi2.*C_basis, 'all');
    var_C = 0.0;
    W_sigma = zeros(n,n);
    for i = 1:n
        for j = 1:n
            for k = 1:n
                for l = 1:n
                    md = Xi4(i,j,k,l)-Xi2(i,j)*Xi2(k,l);
                    var_C = var_C + md*C_basis(i,j)*C_basis(k,l);
                    W_sigma(i,j) = W_sigma(i,j) + md*C_basis(k,l);
                end
            end
        end
    end
    sigma_C = sqrt(max(var_C,0));
    if sigma_C <= 1e-12
        error('The verification state has a near-zero compliance standard deviation.');
    end
    W = Xi2 + (alpha/sigma_C)*W_sigma;
    W = (W+W')/2;
end

function [g_rho, g_rhoi, g_theta] = direct_weighted_sensitivities( ...
        x_phys, x_rhoi, x_theta, U_basis, W, edofMat, ...
        D_candidates, D_void, penal_topo, penal_rho, K_basis)
    [nely,nelx,m] = size(x_rhoi);
    n_sub = numel(D_candidates);
    Ue_all = U_basis(edofMat',:);
    Ue_all = reshape(Ue_all,8,nelx*nely,[]);
    Z_basis = U_basis*W;
    Ze_all = Z_basis(edofMat',:);
    Ze_all = reshape(Ze_all,8,nelx*nely,[]);

    assemble_K = @(D) D(1,1)*K_basis(:,:,1) + ...
        D(2,2)*K_basis(:,:,2) + D(3,3)*K_basis(:,:,3) + ...
        D(1,2)*K_basis(:,:,4) + D(1,3)*K_basis(:,:,5) + ...
        D(2,3)*K_basis(:,:,6);
    K_void = assemble_K(D_void);

    g_rho = zeros(nely,nelx);
    g_rhoi = zeros(nely,nelx,m);
    g_theta = zeros(nely,nelx);
    idx = 0;
    for ix = 1:nelx
        for iy = 1:nely
            idx = idx+1;
            Ue = squeeze(Ue_all(:,idx,:));
            Ze = squeeze(Ze_all(:,idx,:));

            Dn = zeros(3,3);
            dDn = zeros(3,3,m);
            for k = 1:n_sub
                bits = dec2bin(k-1,m);
                f = zeros(m,1);
                df = zeros(m,1);
                for v = 1:m
                    rv = x_rhoi(iy,ix,v);
                    rp = rv^penal_rho;
                    drp = penal_rho*rv^(penal_rho-1);
                    if bits(v)=='0'
                        f(v)=1-rp; df(v)=-drp;
                    else
                        f(v)=rp; df(v)=drp;
                    end
                end
                Dn = Dn + prod(f)*D_candidates{k};
                for v = 1:m
                    dweight = df(v);
                    for w = 1:m
                        if w~=v
                            dweight = dweight*f(w);
                        end
                    end
                    dDn(:,:,v) = dDn(:,:,v) + dweight*D_candidates{k};
                end
            end

            th = x_theta(iy,ix);
            T = [cos(th)^2 sin(th)^2 0.5*sin(2*th); ...
                 sin(th)^2 cos(th)^2 -0.5*sin(2*th); ...
                 -sin(2*th) sin(2*th) cos(2*th)];
            dT = [-sin(2*th) sin(2*th) cos(2*th); ...
                   sin(2*th) -sin(2*th) -cos(2*th); ...
                  -2*cos(2*th) 2*cos(2*th) -2*sin(2*th)];
            D_dcp = T'*Dn*T;
            dD_theta = dT'*Dn*T + T'*Dn*dT;
            rho = x_phys(iy,ix);

            dK_rho = penal_topo*rho^(penal_topo-1) * ...
                (assemble_K(D_dcp)-K_void);
            g_rho(iy,ix) = -weighted_energy(Ue,Ze,dK_rho);

            dK_theta = rho^penal_topo*assemble_K(dD_theta);
            g_theta(iy,ix) = -weighted_energy(Ue,Ze,dK_theta);
            for v = 1:m
                dD_v = T'*dDn(:,:,v)*T;
                dK_v = rho^penal_topo*assemble_K(dD_v);
                g_rhoi(iy,ix,v) = -weighted_energy(Ue,Ze,dK_v);
            end
        end
    end
end

function value = weighted_energy(Ue, Ze, dK)
    value = sum(sum(Ze .* (dK*Ue)));
end

function [Xi2,Xi4] = gaussian_raw_moments(mu,Sigma)
    n = numel(mu);
    Xi2 = Sigma + mu*mu';
    Xi4 = zeros(n,n,n,n);
    for i=1:n
        for j=1:n
            for k=1:n
                for l=1:n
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

function idx = largest_masked_index(values, mask)
    values(~mask) = -inf;
    [~,idx] = max(values(:));
    if ~isfinite(values(idx))
        error('No admissible variable was available for verification.');
    end
end

function value = analytical_component(grad, test, theta_bound)
    switch test.group
        case 'topology'
            value = grad.topology(test.index);
        case 'rhoi1'
            layer = grad.rhoi(:,:,1); value = layer(test.index);
        case 'rhoi2'
            layer = grad.rhoi(:,:,2); value = layer(test.index);
        case 'theta'
            value = grad.theta(test.index)*theta_bound;
        otherwise
            error('Unknown test group.');
    end
end

function [plus,minus,physical_step] = perturb_state( ...
        state,test,h,theta_bound)
    plus = state; minus = state;
    physical_step = h;
    switch test.group
        case 'topology'
            plus.x_topo(test.index) = plus.x_topo(test.index)+h;
            minus.x_topo(test.index) = minus.x_topo(test.index)-h;
        case 'rhoi1'
            a = plus.x_rhoi(:,:,1); b = minus.x_rhoi(:,:,1);
            a(test.index)=a(test.index)+h; b(test.index)=b(test.index)-h;
            plus.x_rhoi(:,:,1)=a; minus.x_rhoi(:,:,1)=b;
        case 'rhoi2'
            a = plus.x_rhoi(:,:,2); b = minus.x_rhoi(:,:,2);
            a(test.index)=a(test.index)+h; b(test.index)=b(test.index)-h;
            plus.x_rhoi(:,:,2)=a; minus.x_rhoi(:,:,2)=b;
        case 'theta'
            physical_step = h*theta_bound;
            plus.x_theta(test.index)=plus.x_theta(test.index)+physical_step;
            minus.x_theta(test.index)=minus.x_theta(test.index)-physical_step;
        otherwise
            error('Unknown test group.');
    end
end

function value = symmetric_relative_error(a,b)
    value = 2*abs(a-b)/(abs(a)+abs(b)+100*eps);
end

function value = relative_array_error(a,b)
    value = norm(a(:)-b(:))/max(norm(b(:)),eps);
end

function [F_basis,freedofs,edofMat,Iar,ndof] = ...
        cantilever_mesh(nelx,nely)
    ndof = 2*(nelx+1)*(nely+1);
    nodenrs = reshape(1:(nelx+1)*(nely+1),nely+1,nelx+1);
    fixednodes = nodenrs(:,1);
    fixeddofs = [2*fixednodes-1;2*fixednodes];
    freedofs = setdiff(1:ndof,fixeddofs(:));
    top_right = nodenrs(1,end);
    bottom_right = nodenrs(end,end);
    F_basis = sparse([2*top_right-1 2*top_right ...
        2*bottom_right-1 2*bottom_right],1:4,ones(1,4),ndof,4);
    edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1,nelx*nely,1);
    edofMat = repmat(edofVec,1,8)+ ...
        repmat([0 1 2*nely+[2 3 0 1] -2 -1],nelx*nely,1);
    iK = reshape(kron(edofMat,ones(8,1))',64*nelx*nely,1);
    jK = reshape(kron(edofMat,ones(1,8))',64*nelx*nely,1);
    Iar = [iK,jK];
end
