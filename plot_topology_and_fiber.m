function plot_topology_and_fiber(x_phys, x_rhoi, x_theta, m)
    % PLOT_TOPOLOGY_AND_FIBER 同时绘制结构拓扑底图与连续材料方向(纤维)
    % 采用不同颜色区分不同的离散子区间 (复刻原论文可视化风格)
    
    [nely, nelx] = size(x_phys);
    n_sub = 2^m; % 子区间总数
    
    % 1. 绘制底层的拓扑密度图
    figure(1); clf;
    colormap(flipud(gray)); % 翻转灰度，使 1 为黑色 (实体)，0 为白色 (空洞)
    imagesc(x_phys);
    clim([0 1]);
    axis equal; axis tight; axis off;
    hold on;
    
    % 2. 准备颜色映射 (为每个子区间分配独特的颜色)
    % 采用 MATLAB 自带的 lines 颜色库，颜色对比度高
    color_map = lines(n_sub);
    
    % 3. 逐个子区间计算并绘制纤维方向
    % 我们按子区间分类收集线条坐标，以便用矢量化的高效方式(quiver)一次性画出同色线条
    for k_plot = 1:n_sub
        X_k = []; Y_k = []; U_k = []; V_k = [];
        
        for i = 1:nelx
            for j = 1:nely
                % 仅在材料密度大于阈值(例如 0.4)的地方绘制纤维，避免在空洞区域画乱线
                if x_phys(j, i) > 0.4
                    
                    % 寻找当前单元占主导地位的子区间 (权重最大)
                    max_W = -1; 
                    k_max = 1;
                    for k = 1:n_sub
                        bin_path = dec2bin(k-1, m);
                        W_k = 1.0;
                        for v = 1:m
                            % 绘图时直接使用 x_rhoi 的值即可判断所属区间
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
                    
                    % 如果当前单元的主导区间正好是当前循环要画的区间 k_plot
                    if k_max == k_plot
                        % 计算绝对物理角度 = 子区间中心角 + 局部连续角
                        if n_sub == 2
                            % 针对 m=1 故意使用非对称偏置，打破边界分叉陷阱
                            phase_shift = 0 * pi / 180;
                        else
                            % m>=2 时使用标准的对中偏置
                            phase_shift = 0;
                        end
                        % phase_shift = 0;%pi / (2 * n_sub);
                        theta_mid = (2*k_max - 1 - n_sub) / (2 * n_sub) * pi + phase_shift;
                        theta_total = theta_mid + x_theta(j, i);
                        
                        X_k(end+1) = i;
                        Y_k(end+1) = j;
                        
                        % 计算线段的 X 和 Y 投影 (长度缩放为 0.45 以免超出 1x1 单元格)
                        U_k(end+1) = 0.45 * cos(theta_total);
                        % 【专家级避坑】：imagesc的Y轴向下，为了视觉上逆时针旋转为正，Y方向需取反
                        V_k(end+1) = -0.45 * sin(theta_total); 
                    end
                end
            end
        end
        
        % 4. 叠加绘制当前子区间的纤维线段
        if ~isempty(X_k)
            % 使用 quiver 绘制无箭头的线段，画正反两段构成一根穿过单元中心的完整纤维
            quiver(X_k, Y_k,  U_k,  V_k, 0, 'ShowArrowHead', 'off', 'Color', color_map(k_plot, :), 'LineWidth', 1.2);
            quiver(X_k, Y_k, -U_k, -V_k, 0, 'ShowArrowHead', 'off', 'Color', color_map(k_plot, :), 'LineWidth', 1.2);
        end
    end
    
    drawnow;
end