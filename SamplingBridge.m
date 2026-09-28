function [ximat,ximat4] = SamplingBridge(Sigma)
% 设置样本数目
global Nloadcase
Nloadcase   = 6;
mu = -pi/2;
Loadcase = 1;
if Loadcase ==1
    %% case #1
    Nsd  = 1.0E3; % 方向样本数目
    Meanmag1  = 0.5;
    Sigmamag1 = 0.1;
    
    Meanmag2  = 3;
    Sigmamag2 = 0.6;
    
    Meanmag3  = 0.5;
    Sigmamag3 = 0.1;
    %%  生成服从标准正态分布的方向角度
    Ang1 = normrnd(mu,Sigma,[1,Nsd]);
    mag1 = normrnd(Meanmag1,Sigmamag1,[1,Nsd]);
    mag2 = normrnd(Meanmag2,Sigmamag2,[1,Nsd]);
    mag3 = normrnd(Meanmag3,Sigmamag3,[1,Nsd]);
else
    % case #2
    Nsd  = 1.0E7; % 方向样本数目
    Ang1 = normrnd(mu,Sigma,[1,Nsd]);
    mag1  = 0.5;
    mag2  = 3;
    mag3  = 0.5;
end
    %% 计算荷载在水平方向投影的样本分量
    Xi = cell(Nloadcase,1);
    Xi{1}   = kron(mag1,cos(Ang1));
    Xi{2}   = kron(mag1,sin(Ang1));
    Xi{3}   = kron(mag2,cos(Ang1));
    Xi{4}   = kron(mag2,sin(Ang1));
    Xi{5}   = kron(mag3,cos(Ang1));
    Xi{6}   = kron(mag3,sin(Ang1));

% 计算坐标xi的二阶矩
ximat   = zeros(Nloadcase,Nloadcase);
for I = 1:1:Nloadcase
    for J = I:1:Nloadcase
        ximat(I,J) = mean(Xi{I}.*Xi{J},'all');
        if J>I
           ximat(J,I) = ximat(I,J); 
        end
    end
end
% 计算坐标xi的四阶矩
ximat4 = zeros(Nloadcase,Nloadcase,Nloadcase,Nloadcase);
for II = 1:1:Nloadcase
    for JJ = 1:1:Nloadcase
        for KK = 1:1:Nloadcase
            for LL = 1:1:Nloadcase
                ximat4(II,JJ,KK,LL) = mean((Xi{II}.*Xi{JJ}).*(Xi{KK}.*Xi{LL}),'all');
            end
        end
    end
end
end

