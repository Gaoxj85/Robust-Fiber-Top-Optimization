function debug_streamline_analysis()
scriptDir = fileparts(mfilename('fullpath'));
addpath(scriptDir);
load(fullfile(scriptDir, 'IDCP_concurrency_paper', 'idcp_concurrency_results.mat'));

r1 = output.strategyRuns{1};
r2 = output.strategyRuns{2};
r3 = output.strategyRuns{3};
r4 = output.strategyRuns{4};

mPlot = 2;
[rhoPlot2, thetaPlot2] = encode_idcp_orientation(r2.orientation, mPlot);
[~, ls2] = post_process_smooth(r2.xPhys, rhoPlot2, thetaPlot2, mPlot); close all;
[~, ls3] = post_process_smooth(r3.xPhys, r3.xRhoi, r3.xTheta, mPlot); close all;
[~, ls4] = post_process_smooth(r4.xPhys, r4.xRhoi, r4.xTheta, mPlot); close all;

[U2, V2, psi2] = compute_fields(r2.xPhys, rhoPlot2, thetaPlot2, mPlot, ls2);
[U3, V3, psi3] = compute_fields(r3.xPhys, r3.xRhoi, r3.xTheta, mPlot, ls3);
[U4, V4, psi4] = compute_fields(r4.xPhys, r4.xRhoi, r4.xTheta, mPlot, ls4);

fig = figure('Color','w','Position',[100 100 1200 800],'Visible','off');
t = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact');

nexttile(t); imagesc(U2); title('Run 2 (Direct) U'); axis image ij; colorbar;
nexttile(t); imagesc(V2); title('Run 2 (Direct) V'); axis image ij; colorbar;
nexttile(t); imagesc(psi2); title('Run 2 (Direct) \psi'); axis image ij; colorbar;

nexttile(t); imagesc(U3); title('Run 3 (Seq IDCP) U'); axis image ij; colorbar;
nexttile(t); imagesc(V3); title('Run 3 (Seq IDCP) V'); axis image ij; colorbar;
nexttile(t); imagesc(psi3); title('Run 3 (Seq IDCP) \psi'); axis image ij; colorbar;

nexttile(t); imagesc(U4); title('Run 4 (Principal) U'); axis image ij; colorbar;
nexttile(t); imagesc(V4); title('Run 4 (Principal) V'); axis image ij; colorbar;
nexttile(t); imagesc(psi4); title('Run 4 (Principal) \psi'); axis image ij; colorbar;

exportgraphics(fig, fullfile(scriptDir, '..', 'Figures', 'debug_streamline_fields.png'), 'Resolution', 200);
close(fig);
fprintf('Exported debug_streamline_fields.png successfully.\n');
end

function [U_orig, V_orig, psi_orig] = compute_fields(x_phys, x_rhoi, x_theta, m, ls)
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
    N_all = nely * nelx;
    idx_map = reshape(1:N_all, nely, nelx);
    idx1_x = reshape(idx_map(:, 1:end-1), [], 1);
    idx2_x = reshape(idx_map(:, 2:end), [], 1);
    idx1_y = reshape(idx_map(1:end-1, :), [], 1);
    idx2_y = reshape(idx_map(2:end, :), [], 1);
    I = [idx1_x; idx2_x; idx1_y; idx2_y];
    J = [idx2_x; idx1_x; idx2_y; idx1_y];
    S = ones(length(I), 1);
    A = sparse(I, J, S, N_all, N_all);
    D = sparse(1:N_all, 1:N_all, sum(A, 2), N_all, N_all);
    L = A - D;
    target_x = 0.5 * (-V(idx2_x) - V(idx1_x));
    target_y = 0.5 * ( U(idx2_y) + U(idx1_y));
    b_vec = accumarray(idx1_x, target_x, [N_all, 1]) + ...
            accumarray(idx2_x, -target_x, [N_all, 1]) + ...
            accumarray(idx1_y, target_y, [N_all, 1]) + ...
            accumarray(idx2_y, -target_y, [N_all, 1]);
    L(1,:) = 0; L(1,1) = 1; b_vec(1) = 0;
    psi_vec = L \ b_vec;
    psi_padded = reshape(psi_vec, nely, nelx);
    psi_orig = psi_padded(pad+1:pad+nely_orig, pad+1:pad+nelx_orig);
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
