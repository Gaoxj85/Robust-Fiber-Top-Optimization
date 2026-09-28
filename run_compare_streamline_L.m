% run_compare_streamline_L.m
% 验证与对比L梁连续纤维流线优化的效果 (结合文献第四章 J4 涡度最小化正则化)

% 1. 查找L梁计算结果mat文件
workspace_root = 'c:\Users\dell\Desktop\idcp+随机';
w_dir = dir(fullfile(workspace_root, '**', 'LShape*results.mat'));
if isempty(w_dir)
    error('未在工作区找到任何 LShape*results.mat 结果文件！');
end

% 选择其中一个典型的计算结果进行分析，例如 LShape_SigTheta10_SigF0.10_results.mat
filename = '';
for i = 1:length(w_dir)
    if contains(w_dir(i).name, 'SigTheta10_SigF0.10')
        filename = fullfile(w_dir(i).folder, w_dir(i).name);
        break;
    end
end
if isempty(filename)
    filename = fullfile(w_dir(1).folder, w_dir(1).name);
end

fprintf('▶ 正在加载结果文件进行优化流线提取对比:\n  %s\n', filename);
data = load(filename);

% 提取所需变量
x_phys = data.x_phys;
x_rhoi = data.x_rhoi;
x_theta = data.x_theta;
m = data.m;
if isfield(data, 'ls_threshold')
    ls = data.ls_threshold;
else
    ls = 0.5;
end
if isfield(data, 'V_f')
    V_f = data.V_f;
elseif isfield(data, 'volfrac')
    V_f = data.volfrac;
else
    V_f = 0.1;
end

% 2. 运行旧版绘图并在原处保存
fprintf('\n--- 运行旧版流线处理方法 ---\n');
if exist('post_process_streamline_LL', 'file')
    post_process_streamline_LL(x_phys, x_rhoi, x_theta, m, ls, V_f);
else
    post_process_streamline_L(x_phys, x_rhoi, x_theta, m, ls);
end
title('旧版流面法（边界漏失、非贴边）', 'FontWeight', 'bold', 'FontSize', 12);
save_path_old = fullfile(workspace_root, 'L_Streamline_Old.png');
fprintf('▶ 正在保存旧版结果图片到: %s\n', save_path_old);
exportgraphics(gcf, save_path_old, 'Resolution', 300);
close(gcf);

% 3. 运行新版绘图 (无涡度正则化 gamma = 0)
fprintf('\n--- 运行新版优化流线处理方法 (无涡度正则化 gamma = 0) ---\n');
post_process_streamline_L_opt(x_phys, x_rhoi, x_theta, m, ls, V_f, 0.0);
title('优化版（无涡度正则，仅切投影与图Laplacian）', 'FontWeight', 'bold', 'FontSize', 12);
save_path_opt_noreg = fullfile(workspace_root, 'L_Streamline_Opt_NoReg.png');
fprintf('▶ 正在保存新版(无正则)结果图片到: %s\n', save_path_opt_noreg);
exportgraphics(gcf, save_path_opt_noreg, 'Resolution', 300);
close(gcf);

% 4. 运行新版绘图 (带涡度正则化 gamma = 0.2, 文献中的 J4 方法)
fprintf('\n--- 运行新版优化流线处理方法 (带涡度正则化 gamma = 0.2) ---\n');
post_process_streamline_L_opt(x_phys, x_rhoi, x_theta, m, ls, V_f, 0.2);
title('优化版（带 J4 涡度正则，曲率平滑，可打印性好）', 'FontWeight', 'bold', 'FontSize', 12);
save_path_opt = fullfile(workspace_root, 'L_Streamline_Opt.png');
fprintf('▶ 正在保存新版(带涡度正则)结果图片到: %s\n', save_path_opt);
exportgraphics(gcf, save_path_opt, 'Resolution', 300);
close(gcf);

disp('✅ 对比运行完毕，已生成 L_Streamline_Old.png、L_Streamline_Opt_NoReg.png 和 L_Streamline_Opt.png。');
