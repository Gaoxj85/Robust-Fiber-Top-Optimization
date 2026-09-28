% regenerate_plots.m
% 本脚本用于载入已保存的拓扑优化结果 (*_results.mat)，并在不重新运行优化计算的前提下
% 重新绘制和生成收敛曲线图 (_Conv.pdf)、平滑边界图 (_Smooth.pdf) 和连续流线图 (_Streamline.pdf)。
% 方便您后续统一调整字体、线宽、颜色等绘图格式。

clear; clc; close all;

% 1. 自动扫描当前目录下所有的结果 .mat 文件
mat_files = dir('*_results.mat');
if isempty(mat_files)
    error('未在当前目录下找到任何计算结果文件 (*_results.mat)。请先运行主程序生成结果。');
end

fprintf('======================================================\n');
fprintf('         拓扑与纤维绘图重现控制台 (Plot Regenerator)     \n');
fprintf('======================================================\n');
fprintf('发现以下计算结果文件：\n');
for i = 1:length(mat_files)
    fprintf(' [%2d] %s\n', i, mat_files(i).name);
end
fprintf(' [%2d] 重新生成全部工况的所有结果图\n', length(mat_files) + 1);
fprintf('======================================================\n');

choice = input(sprintf('请选择要载入并重新出图的序号 (1-%d): ', length(mat_files) + 1));

if choice >= 1 && choice <= length(mat_files)
    files_to_process = {mat_files(choice).name};
elseif choice == length(mat_files) + 1
    files_to_process = {mat_files.name};
else
    error('无效的序号选择。');
end

for f = 1:length(files_to_process)
    filename = files_to_process{f};
    fprintf('\n▶ 正在处理结果文件 (%d/%d): %s\n', f, length(files_to_process), filename);
    
    % 清除上一轮的无关变量，只保留控制循环的变量
    clearvars -except mat_files files_to_process f filename choice;
    
    % 载入当前文件中的所有变量
    load(filename);
    
    % 检查是否包含最基本的设计变量
    if ~exist('x_phys', 'var') || ~exist('x_rhoi', 'var') || ~exist('x_theta', 'var')
        warning('文件 %s 缺少关键的设计变量(x_phys, x_rhoi, x_theta)，跳过。', filename);
        continue;
    end
    
    % 依据文件名关键字或变量特征，智能识别结构算例类型
    is_cantilever = contains(filename, 'Cantilever');
    is_column = contains(filename, 'Column') || contains(filename, 'Column_Sig');
    is_lshape_passive = contains(filename, 'LShape_PassiveVol');
    is_lshape = contains(filename, 'LShape') && ~is_lshape_passive;
    
    % -----------------------------------------------------------------
    % 1. 绘制收敛曲线历史图 (Convergence History Plot)
    % -----------------------------------------------------------------
    fprintf('   - 正在重新绘制收敛曲线并保存为 %s_Conv.pdf ...\n', save_prefix);
    fig_conv = figure('Name', ['Convergence - ', save_prefix], 'Color', 'w', 'Visible', 'off');
    
    yyaxis left
    plot(1:iter, c_history(1:iter), 'k-', 'LineWidth', 2.5, 'DisplayName', 'Robust Obj');
    hold on;
    if exist('mu_history', 'var') && any(mu_history)
        plot(1:iter, mu_history(1:iter), 'b--', 'LineWidth', 2, 'DisplayName', 'Mean: \mu(C)');
    end
    if exist('std_history', 'var') && any(std_history)
        plot(1:iter, std_history(1:iter), 'r-.', 'LineWidth', 2, 'DisplayName', 'Std: \sigma(C)');
    end
    ylabel('Objective Value', 'FontSize', 12);
    ax = gca;
    ax.YAxis(1).Color = 'k';
    
    yyaxis right
    plot(1:iter, vol_history(1:iter), 'color', [0.25, 0.45, 0.10], 'LineStyle', '-', 'LineWidth', 2, 'DisplayName', 'Volume Fraction');
    if is_lshape_passive && exist('v_fib_history', 'var')
        hold on;
        plot(1:iter, v_fib_history(1:iter), 'color', [0.8500, 0.3250, 0.0980], 'LineStyle', ':', 'LineWidth', 2, 'DisplayName', 'Fiber Vol Fraction');
    end
    ylabel('Volume Fraction', 'FontSize', 12);
    ax.YAxis(2).Color = [0.25, 0.45, 0.10];
    
    xlabel('Iteration Number', 'FontSize', 12);
    
    % 收敛曲线标题自适应
    if is_cantilever
        title(sprintf('Convergence (\\mu_h=%.1f, \\sigma_h=%.2f)', 1.0, sigma_h), 'FontSize', 14);
    elseif is_column
        title(sprintf('Convergence (\\sigma_\\theta=\\pi/%.0f, \\beta=%d)', pi/sigma_theta, alpha), 'FontSize', 14);
    elseif is_lshape_passive
        title('Convergence History (L-Shape, Passive Double Constraints)', 'FontSize', 14);
    else
        title('Convergence History (L-Shape, Fixed rmin)', 'FontSize', 14);
    end
    
    lgd = legend('Location', 'northeast', 'FontSize', 11);
    legend('boxoff');
    grid on;
    set(gca, 'FontSize', 11, 'LineWidth', 1.2);
    exportgraphics(fig_conv, [save_prefix, '_Conv.pdf'], 'ContentType', 'vector');
    close(fig_conv);
    
    % -----------------------------------------------------------------
    % 2. 运行平滑后处理边界图 (Smooth Contour Plot)
    % -----------------------------------------------------------------
    fprintf('   - 正在重新绘制平滑边界图并保存为 %s_Smooth.pdf ...\n', save_prefix);
    % 为了防止画图互相干扰，创建独立 figure (默认不显示，后台绘制)
    fig_smooth = figure('Color', 'w', 'Visible', 'off');
    [ve_smooth, ls_threshold_new] = post_process_smooth(x_phys, x_rhoi, x_theta, m);
    
    % 强行穿透 axis off 渲染底部 LaTeX 文本标签
    hx1 = xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 16, 'FontName', 'Times New Roman', 'Color', 'k');
    set(hx1, 'Visible', 'on'); 
    exportgraphics(gcf, [save_prefix, '_Smooth.pdf'], 'ContentType', 'vector');
    close(gcf);
    
    % -----------------------------------------------------------------
    % 3. 运行流线积分图 (Continuous Streamline Plot)
    % -----------------------------------------------------------------
    fprintf('   - 正在重新绘制流线积分图并保存为 %s_Streamline.pdf ...\n', save_prefix);
    fig_stream = figure('Color', 'w', 'Visible', 'off');
    
    % 若没有存 ls_threshold，则用平滑程序计算出的 ls_threshold_new
    if ~exist('ls_threshold', 'var')
        ls_threshold = ls_threshold_new;
    end
    
    if is_cantilever
        post_process_streamline(x_phys, x_rhoi, x_theta, m, ls_threshold);
    elseif is_column
        % 柱体统一调用 post_process_streamline_MBB (原 zhupdf.m 内逻辑)
        post_process_streamline_MBB(x_phys, x_rhoi, x_theta, m, ls_threshold);
    elseif is_lshape_passive
        % 对于 L 梁被动，读取 mean_active_vf，默认设为 0.1
        if ~exist('mean_active_vf', 'var')
            if exist('V_f_e', 'var')
                mean_active_vf = mean(V_f_e(x_phys > 0.1));
            else
                mean_active_vf = 0.10;
            end
        end
        post_process_streamline_LL(x_phys, x_rhoi, x_theta, m, ls_threshold, mean_active_vf);
    elseif is_lshape
        % 区分是否具有 V_f 变量
        if exist('V_f', 'var')
            post_process_streamline_LL(x_phys, x_rhoi, x_theta, m, ls_threshold, V_f);
        else
            post_process_streamline_L(x_phys, x_rhoi, x_theta, m, ls_threshold);
        end
    end
    
    % 强行穿透 axis off 渲染底部 LaTeX 文本标签
    hx2 = xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 16, 'FontName', 'Times New Roman', 'Color', 'k');
    set(hx2, 'Visible', 'on'); 
    exportgraphics(gcf, [save_prefix, '_Streamline.pdf'], 'ContentType', 'vector');
    close(gcf);
    
    fprintf('   ✅ 工况 %s 的 3 张结果图已全部导出完成！\n', save_prefix);
end

fprintf('\n🎉 重新制图任务全部顺利完成！您可以查看生成的 PDF 文件。\n');
