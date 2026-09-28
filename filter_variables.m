function [x_tilde, x_phys] = filter_variables(x_topo, H, Hs, beta, eta)
    % FILTER_VARIABLES 三场拓扑优化过滤 (包含平滑与Heaviside投影)
    
    % 1. 密度过滤 (求解PDE滤波的离散等效)
    x_val = x_topo(:);
    x_tilde_vec = (H * x_val) ./ Hs;
    x_tilde = reshape(x_tilde_vec, size(x_topo));
    
    % 2. Heaviside 投影 (Eq. 16)
    num = tanh(beta * eta) + tanh(beta * (x_tilde - eta));
    den = tanh(beta * eta) + tanh(beta * (1 - eta));
    x_phys = num ./ den;
end