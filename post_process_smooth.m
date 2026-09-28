function [ve, ls] = post_process_smooth(x_phys, x_rhoi, x_theta, m, ax, ls_in)
    % POST_PROCESS_SMOOTH 提取FPTO的平滑边界逻辑，并叠加连续纤维方向
    
    [nely, nelx] = size(x_phys);
    xmin = 1e-6;
    
    % ================= 第一阶段：FPTO等体积平滑阈值寻根 =================
    ve = x_phys; 
    ngrid = 20; % 细化 20 倍的超密网格
    [elex, eley] = meshgrid(1:nelx, 1:nely);
    [fnx, fny] = meshgrid(1:1/ngrid:nelx, 1:1/ngrid:nely);
    
    % 将粗网格密度线性插值到细网格上
    xgrid = interp2(elex, eley, x_phys, fnx, fny, 'linear');
    
    if nargin >= 6 && ~isempty(ls_in)
        ls = ls_in;
    else
        l1 = 0; l2 = 1;
        % 二分法寻找阈值 ls
        while (l2 - l1) > 1.0e-10
            ls = (l1 + l2) / 2.0;
            for i = 2:nelx-1
                for j = 2:nely-1
                    i1 = ngrid*(i-1)-ngrid/2+1 : ngrid*(i-1)+ngrid/2+1;
                    j1 = ngrid*(j-1)-ngrid/2+1 : ngrid*(j-1)+ngrid/2+1;
                    % 计算细网格二值化后的单元等效密度
                    ve(j,i) = sum(sum(max(sign(xgrid(j1,i1)-ls), xmin))) / (ngrid+1)^2;
                end
            end
            % 保证平滑前后的整体体积严格相等
            if sum(ve(:)) - sum(x_phys(:)) > 0
                l1 = ls; 
            else
                l2 = ls; 
            end
        end
    end
    
% ================= 第二阶段：绘图与光顺叠加 =================
    if nargin < 5 || isempty(ax)
        figure('Color', 'w', 'Name', 'FPTO 平滑边界与纤维方向');
        clf;
        ax = gca;
    end
    hold(ax, 'on');
    
    % ================= 【核心修复：底板与边界的像素级闭合贴合】 =================
    % 1. 利用 padarray 在超密网格四周补一圈 0 (绝对空洞)
    xgrid_pad = padarray(xgrid, [1 1], 0);
    
        % ================= 新增：滤除悬浮孤岛与填补微小孔洞 =================
    % 将超密网格依据阈值 ls 进行二值化
    BW = xgrid_pad > ls; 
    
    % 1. 滤除面积小于 150 个细网格像素的悬浮固体孤岛
    BW = bwareaopen(BW, 150); 
    
    % 2. 填补面积小于 150 个细网格像素的微小空洞
    BW = ~bwareaopen(~BW, 150);
    
    % 将滤波后的二值矩阵重新写回 xgrid_pad
    xgrid_pad(BW) = max(xgrid(:));
    xgrid_pad(~BW) = 0;
    % ===================================================================

    % 2. 坐标网格向外严格延展一个细网格步长 (1/ngrid)
    % 这样插值画出的黑线将100%贴合在实体结构的物理边缘！
    [X_pad, Y_pad] = meshgrid(1-1/ngrid : 1/ngrid : nelx+1/ngrid, ...
                              1-1/ngrid : 1/ngrid : nely+1/ngrid);
    
    % 3. 绘制极简 of 浅灰色实体底板 (使用扩大后的共享网格)
    contourf(ax, X_pad, Y_pad, xgrid_pad, [ls, max(xgrid(:))+1], 'LineColor', 'none', 'FaceColor', [0.88 0.88 0.88]);
    
    % =====================================================================

    % 【关键】：翻转Y轴，使有限元矩阵坐标 (j向下) 与画图坐标一致
    set(ax, 'YDir', 'reverse'); 
    axis(ax, 'equal'); axis(ax, 'tight'); axis(ax, 'off');
    % title('平滑拓扑边界与连续纤维方向映射 (无缝闭合版)', 'FontWeight', 'bold');
    
    % ================= 第三阶段：叠加彩色连续纤维方向 (高精边界裁剪 + 细化线宽 + 矢量化加速版) =================
    n_sub = 2^m;
    color_map = lines(n_sub); % 这里直接生成颜色矩阵即可
    
    for k_plot = 1:n_sub
        % 收集当前子区间占主导且在实体区域内的所有纤维起点和方向
        C_x = []; C_y = []; dx_all = []; dy_all = [];
        
        for i = 1:nelx
            for j = 1:nely
                % 仅在平滑实体区域内绘制纤维 (通过超密网格 xgrid_pad 的对应位置进行精确过滤)
                row_idx = (j-1)*ngrid + 2;
                col_idx = (i-1)*ngrid + 2;
                if xgrid_pad(row_idx, col_idx) >= ls
                    max_W = -1; k_max = 1;
                    % 寻找当前单元占主导的子区间
                    for k = 1:n_sub
                        bin_path = dec2bin(k-1, m);
                        W_k = 1.0;
                        for v = 1:m
                            rho_v = x_rhoi(j, i, v);
                            if bin_path(v) == '0'
                                W_k = W_k * (1 - rho_v);
                            else
                                W_k = W_k * rho_v;
                            end
                        end
                        if W_k > max_W
                            max_W = W_k;
                            k_max = k;
                        end
                    end
                    
                    if k_max == k_plot
                        theta_mid = (2*k_max - 1 - n_sub) / (2 * n_sub) * pi;
                        theta_total = theta_mid + x_theta(j, i);
                        
                        C_x(end+1) = i;
                        C_y(end+1) = j;
                        dx_all(end+1) = 0.45 * cos(theta_total);
                        dy_all(end+1) = -0.45 * sin(theta_total); % Y轴翻转，角度需要反向映射
                    end
                end
            end
        end
        
        N = length(C_x);
        if N > 0
            % 矢量化坐标生成：将所有纤维的41个采样点打包为矩阵一次性计算
            t = (-1:0.05:1)'; % 列向量 (41x1)
            PX = repmat(C_x, 41, 1) + t * dx_all; % 矩阵 (41xN)
            PY = repmat(C_y, 41, 1) + t * dy_all; % 矩阵 (41xN)
            
            % 核心加速：仅调用一次 interp2 对所有采样点进行批量插值！(时间开销从数十秒降至数毫秒)
            VALS = interp2(X_pad, Y_pad, xgrid_pad, PX, PY, 'linear', 0);
            
            plot_x = [];
            plot_y = [];
            idx_center = 21; % t=0 对应的索引
            
            for n = 1:N
                vals = VALS(:, n);
                if vals(idx_center) >= ls
                    % 向右搜索边界交叉点 (t > 0)
                    t_r = 1.0;
                    for idx = idx_center:41
                        if vals(idx) < ls
                            frac = (vals(idx-1) - ls) / (vals(idx-1) - vals(idx));
                            t_r = t(idx-1) + frac * (t(idx) - t(idx-1));
                            break;
                        end
                    end
                    % 向左搜索边界交叉点 (t < 0)
                    t_l = -1.0;
                    for idx = idx_center:-1:1
                        if vals(idx) < ls
                            frac = (vals(idx+1) - ls) / (vals(idx+1) - vals(idx));
                            t_l = t(idx+1) + frac * (t(idx) - t(idx+1));
                            break;
                        end
                    end
                    
                    % 若裁剪后长度有效，则保留该线段
                    if t_r > t_l
                        x1 = C_x(n) + t_l * dx_all(n);
                        y1 = C_y(n) + t_l * dy_all(n);
                        x2 = C_x(n) + t_r * dx_all(n);
                        y2 = C_y(n) + t_r * dy_all(n);
                        
                        plot_x = [plot_x, x1, x2, NaN];
                        plot_y = [plot_y, y1, y2, NaN];
                    end
                end
            end
            
            % 利用 plot 一次性高效绘制该颜色的所有纤维，线宽设为 0.6 (比原先的 1.2 更细更美观)
            if ~isempty(plot_x)
                plot(ax, plot_x, plot_y, 'Color', color_map(k_plot, :), 'LineWidth', 0.6);
            end
        end
    end
 
    contour(ax, X_pad, Y_pad, xgrid_pad, [ls, ls], 'LineColor', 'k', 'LineWidth', 1.5);

    disp(['平滑处理完成！找到的等体积阈值 ls = ', num2str(ls)]);
end