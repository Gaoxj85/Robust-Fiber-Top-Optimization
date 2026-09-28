% =========================================================================
% 重新绘制与导出悬臂梁四种工况对比及单独 PDF 结果
% 无需重新进行耗时的拓扑优化，直接读取计算好的 .mat 数据并生成论文级排版图
% =========================================================================
function plot_cantilever_4cases()
    mat_file = fullfile('pdf_results', 'Cantilever_4Cases_Results.mat');
    if ~exist(mat_file, 'file')
        error('未找到数据文件 %s，请先运行 RobustDCP_Cantilever_OptimizeAll() 进行求解！', mat_file);
    end
    
    fprintf('Loading results from %s...\n', mat_file);
    load(mat_file, 'all_results', 'nelx', 'nely', 'volfrac', 'rmin');
    
    m = 2; % 纤维子区间数
    case_titles = {'(a) Case I: F_1 applied', ...
                   '(b) Case II: F_1 and F_2 applied', ...
                   '(c) Case III: F_1, F_2, and F_3 applied', ...
                   '(d) Case IV: All four loads applied'};
                   
    img_smooth = cell(4, 1);
    img_streamline = cell(4, 1);
    
    for i = 1:4
        fprintf('Processing & Exporting Individual PDFs for Case %d...\n', i);
        x_phys = all_results(i).x_phys;
        x_rhoi = all_results(i).x_rhoi;
        x_theta = all_results(i).x_theta;
        ls = all_results(i).ls_threshold;
        mean_C = all_results(i).mean_C;
        std_C = all_results(i).std_C;
        c_val = all_results(i).c_final;
        c_hist = all_results(i).c_history;
        mu_hist = all_results(i).mu_history;
        std_hist = all_results(i).std_history;
        vol_hist = all_results(i).vol_history;
        n_iter = length(c_hist);
        
        label_str = sprintf('Case %d: \\mu(C) = %.2f, \\sigma(C) = %.2f, c = %.2f', i, mean_C, std_C, c_val);
        
        % 1. 单独平滑构型并导出 PDF
        [~, ~] = post_process_smooth(x_phys, x_rhoi, x_theta, m);
        fig_s = gcf;
        hx1 = xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 14, 'FontName', 'Times New Roman', 'Color', 'k');
        set(hx1, 'Visible', 'on');
        drawnow;
        img_smooth{i} = frame2im(getframe(fig_s));
        safe_exportgraphics(fig_s, fullfile('pdf_results', sprintf('Cantilever_Case%d_Smooth.pdf', i)), 'vector');
        saveas(fig_s, fullfile('pdf_results', sprintf('Cantilever_Case%d_Smooth.png', i)));
        close(fig_s);
        
        % 2. 单独流线构型并导出 PDF
        post_process_streamline(x_phys, x_rhoi, x_theta, m, ls, i);
        fig_st = gcf;
        hx2 = xlabel(label_str, 'Interpreter', 'tex', 'FontSize', 14, 'FontName', 'Times New Roman', 'Color', 'k');
        set(hx2, 'Visible', 'on');
        drawnow;
        img_streamline{i} = frame2im(getframe(fig_st));
        safe_exportgraphics(fig_st, fullfile('pdf_results', sprintf('Cantilever_Case%d_Streamline.pdf', i)), 'vector');
        saveas(fig_st, fullfile('pdf_results', sprintf('Cantilever_Case%d_Streamline.png', i)));
        close(fig_st);
        
        % 3. 单独收敛曲线并导出 PDF
        fig_single_conv = figure('Color', 'w', 'Position', [100, 100, 650, 420], 'Visible', 'off');
        yyaxis left
        plot(1:n_iter, c_hist, 'k-', 'LineWidth', 2, 'DisplayName', 'Obj c');
        hold on;
        if ~isempty(mu_hist) && ~isempty(std_hist)
            plot(1:n_iter, mu_hist, 'b--', 'LineWidth', 1.5, 'DisplayName', '\mu(C)');
            plot(1:n_iter, std_hist, 'r-.', 'LineWidth', 1.5, 'DisplayName', '\sigma(C)');
        end
        ylabel('Objective Value', 'FontSize', 11);
        ax_c = gca; ax_c.YAxis(1).Color = 'k';
        yyaxis right
        if ~isempty(vol_hist)
            plot(1:n_iter, vol_hist, 'Color', [0.25, 0.45, 0.10], 'LineWidth', 1.5, 'DisplayName', 'VolFrac');
            ylabel('Volume Fraction', 'FontSize', 11);
            ax_c.YAxis(2).Color = [0.25, 0.45, 0.10];
        end
        xlabel('Iteration Number', 'FontSize', 11);
        title(sprintf('Case %d Convergence History', i), 'FontSize', 12, 'FontWeight', 'bold');
        legend('Location', 'northeast', 'FontSize', 10);
        grid on;
        safe_exportgraphics(fig_single_conv, fullfile('pdf_results', sprintf('Cantilever_Case%d_Conv.pdf', i)), 'vector');
        saveas(fig_single_conv, fullfile('pdf_results', sprintf('Cantilever_Case%d_Conv.png', i)));
        close(fig_single_conv);
        
        % 4. 单独算例完整汇总单页 PDF
        fig_case_result = figure('Color', 'w', 'Position', [100, 100, 900, 700], 'Visible', 'off');
        subplot(2, 1, 1);
        imshow(img_smooth{i});
        title(sprintf('Case %d: Optimized Topology & Fiber Directions', i), 'FontSize', 12, 'FontWeight', 'bold');
        subplot(2, 1, 2);
        imshow(img_streamline{i});
        title(sprintf('Case %d: Reconstructed Fiber Streamlines', i), 'FontSize', 12, 'FontWeight', 'bold');
        sgtitle(label_str, 'FontSize', 14, 'FontWeight', 'bold');
        safe_exportgraphics(fig_case_result, fullfile('pdf_results', sprintf('Cantilever_Case%d.pdf', i)), 'image');
        saveas(fig_case_result, fullfile('pdf_results', sprintf('Cantilever_Case%d.png', i)));
        close(fig_case_result);
        
        fprintf('  -> Exported Cantilever_Case%d.pdf, Smooth.pdf, Streamline.pdf, Conv.pdf\n', i);
    end
    
    % 5. 平滑构型 2x2 拼图 (完全对应文献 Fig. 5 排版)
    fig1 = figure('Color', 'w', 'Position', [100, 100, 1100, 550], 'Name', 'Four Cases Smooth Comparison');
    for i = 1:4
        subplot(2, 2, i);
        imshow(img_smooth{i});
        title(case_titles{i}, 'FontSize', 12, 'FontWeight', 'bold');
    end
    saveas(fig1, fullfile('pdf_results', 'Four_Cases_Smooth_Comparison.png'));
    safe_exportgraphics(fig1, fullfile('pdf_results', 'Four_Cases_Smooth_Comparison.pdf'), 'image');
    fprintf('Saved: %s\n', fullfile('pdf_results', 'Four_Cases_Smooth_Comparison.pdf'));
    
    % 6. 连续纤维流线 2x2 拼图
    fig2 = figure('Color', 'w', 'Position', [100, 100, 1100, 550], 'Name', 'Four Cases Streamline Comparison');
    for i = 1:4
        subplot(2, 2, i);
        imshow(img_streamline{i});
        title(case_titles{i}, 'FontSize', 12, 'FontWeight', 'bold');
    end
    saveas(fig2, fullfile('pdf_results', 'Four_Cases_Streamline_Comparison.png'));
    safe_exportgraphics(fig2, fullfile('pdf_results', 'Four_Cases_Streamline_Comparison.pdf'), 'image');
    fprintf('Saved: %s\n', fullfile('pdf_results', 'Four_Cases_Streamline_Comparison.pdf'));
    
    % 7. 四工况综合收敛曲线对比图
    fig3 = figure('Color', 'w', 'Position', [100, 100, 700, 480], 'Name', 'Four Cases Convergence Comparison');
    hold on; grid on; box on;
    colors = [0.85 0.33 0.10; 0.00 0.45 0.74; 0.93 0.69 0.13; 0.47 0.67 0.19];
    for i = 1:4
        plot(1:length(all_results(i).c_history), all_results(i).c_history, ...
             'LineWidth', 2, 'Color', colors(i,:), 'DisplayName', case_titles{i});
    end
    xlabel('Iteration', 'FontSize', 12);
    ylabel('Objective c = \mu_c + \alpha \sigma_c', 'FontSize', 12);
    title('Convergence Histories for 4 Load Cases', 'FontSize', 13, 'FontWeight', 'bold');
    legend('Location', 'northeast', 'FontSize', 10);
    saveas(fig3, fullfile('pdf_results', 'Four_Cases_Convergence_Comparison.png'));
    safe_exportgraphics(fig3, fullfile('pdf_results', 'Four_Cases_Convergence_Comparison.pdf'), 'vector');
    fprintf('Saved: %s\n', fullfile('pdf_results', 'Four_Cases_Convergence_Comparison.pdf'));
    
    disp('All individual and comparison PDF files exported successfully!');
end

function safe_exportgraphics(fig, filepath, contentType)
    try
        exportgraphics(fig, filepath, 'ContentType', contentType);
    catch ME
        warning('Cannot export %s (possibly open in viewer): %s', filepath, ME.message);
    end
end
