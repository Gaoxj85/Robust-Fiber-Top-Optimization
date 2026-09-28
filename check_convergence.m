function [is_converged, error_val] = check_convergence(c_history)
    % CHECK_CONVERGENCE 基于论文 Eq(31) 判断优化是否收敛
    is_converged = false;
    error_val = inf;
    N = 5; 
    
    k = nnz(c_history);
    if k >= 2 * N
        % 最新 N 步的目标函数和
        sum_new = sum(c_history(k-N+1 : k));
        % 较老 N 步的目标函数和
        sum_old = sum(c_history(k-2*N+1 : k-N));
        
        % 计算相对误差
        error_val = abs(sum_new - sum_old) / sum_new;
        
        % 容差 epsilon_0 = 0.001
        if error_val <= 0.0005
            is_converged = true;
        end
    end
end