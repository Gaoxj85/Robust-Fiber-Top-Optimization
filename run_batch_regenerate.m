% Batch script to regenerate L-beam plots from temp_mat_files (spacing-corrected)
clear; clc; close all;

source_dir = 'temp_mat_files';
dest_dir = 'temp_mat_files';

% Scan all result .mat files
mat_files = dir(fullfile(source_dir, '*_results.mat'));
if isempty(mat_files)
    error('No .mat files found in %s', source_dir);
end

fprintf('Found %d results files to process.\n', length(mat_files));

for f = 1:length(mat_files)
    filename = fullfile(source_dir, mat_files(f).name);
    fprintf('\n▶ Processing file (%d/%d): %s\n', f, length(mat_files), mat_files(f).name);
    
    % Clear variables from previous iteration except main loop controls
    clearvars -except mat_files f filename source_dir dest_dir;
    
    % Load results
    load(filename);
    
    % Check variables
    if ~exist('x_phys', 'var') || ~exist('x_rhoi', 'var') || ~exist('x_theta', 'var')
        warning('Missing variables in %s, skipping.', mat_files(f).name);
        continue;
    end
    
    is_lshape_passive = contains(filename, 'LShape_PassiveVol');
    is_lshape = contains(filename, 'LShape') && ~is_lshape_passive;
    
    % Save path prefix in destination directory
    save_prefix_dest = fullfile(dest_dir, save_prefix);
    
    % 1. Convergence plot
    fprintf('   - Generating Conv plot...\n');
    fig_conv = figure('Color', 'w', 'Visible', 'off');
    
    yyaxis left
    plot(1:iter, c_history(1:iter), 'k-', 'LineWidth', 2.5, 'DisplayName', 'Robust Obj: J = \mu + \alpha\sigma');
    hold on;
    if exist('mu_history', 'var') && any(mu_history)
        plot(1:iter, mu_history(1:iter), 'b--', 'LineWidth', 2, 'DisplayName', 'Mean: \mu(C)');
    end
    if exist('std_history', 'var') && any(std_history)
        plot(1:iter, std_history(1:iter), 'r-.', 'LineWidth', 2, 'DisplayName', 'Std: \sigma(C)');
    end
    ylabel('Objective Value (Compliance)', 'FontSize', 12);
    ax = gca; ax.YAxis(1).Color = 'k';
    
    yyaxis right
    plot(1:iter, vol_history(1:iter), 'color', [0.4660, 0.6740, 0.1880], 'LineStyle', '-', 'LineWidth', 2, 'DisplayName', 'Volume Fraction');
    if is_lshape_passive && exist('v_fib_history', 'var')
        hold on;
        plot(1:iter, v_fib_history(1:iter), 'color', [0.8500, 0.3250, 0.0980], 'LineStyle', ':', 'LineWidth', 2, 'DisplayName', 'Fiber Vol Fraction');
    end
    ylabel('Volume Fraction', 'FontSize', 12);
    ax.YAxis(2).Color = [0.4660, 0.6740, 0.1880];
    xlabel('Iteration Number', 'FontSize', 12);
    
    if is_lshape_passive
        title('Convergence History (L-Shape, Passive Double Constraints)', 'FontSize', 14);
    else
        title('Convergence History (L-Shape, Fixed rmin)', 'FontSize', 14);
    end
    
    legend('Location', 'northeast', 'FontSize', 11);
    legend('boxoff');
    grid on;
    set(gca, 'FontSize', 11, 'LineWidth', 1.2);
    exportgraphics(fig_conv, [save_prefix_dest, '_Conv.pdf'], 'ContentType', 'vector');
    close(fig_conv);
    
    % 2. Smooth plot
    fprintf('   - Generating Smooth plot...\n');
    [ve_smooth, ls_threshold_new] = post_process_smooth(x_phys, x_rhoi, x_theta, m);
    hx1 = xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 16, 'FontName', 'Times New Roman', 'Color', 'k');
    set(hx1, 'Visible', 'on'); 
    exportgraphics(gcf, [save_prefix_dest, '_Smooth.pdf'], 'ContentType', 'vector');
    close(gcf);
    
    % 3. Streamline plot
    fprintf('   - Generating Streamline plot...\n');
    if ~exist('ls_threshold', 'var')
        ls_threshold = ls_threshold_new;
    end
    
    if is_lshape_passive
        if ~exist('mean_active_vf', 'var')
            if exist('V_f_e', 'var')
                mean_active_vf = mean(V_f_e(x_phys > 0.1));
            else
                mean_active_vf = 0.10;
            end
        end
        post_process_streamline_LL(x_phys, x_rhoi, x_theta, m, ls_threshold, mean_active_vf);
    elseif is_lshape
        if exist('V_f', 'var')
            post_process_streamline_LL(x_phys, x_rhoi, x_theta, m, ls_threshold, V_f);
        else
            post_process_streamline_L(x_phys, x_rhoi, x_theta, m, ls_threshold);
        end
    end
    
    hx2 = xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 16, 'FontName', 'Times New Roman', 'Color', 'k');
    set(hx2, 'Visible', 'on'); 
    exportgraphics(gcf, [save_prefix_dest, '_Streamline.pdf'], 'ContentType', 'vector');
    close(gcf);
    
    fprintf('   ✅ Completed: %s\n', mat_files(f).name);
end

fprintf('\n🎉 All L-beam results processed successfully!\n');
exit;
