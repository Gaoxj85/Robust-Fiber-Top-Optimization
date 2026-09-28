function [ximat,ximat4] = SamplingCantilever(Sigma)
% 设置样本数目
global Nloadcase
Nsd  = 1.0E7; % 方向样本数目
mu = -pi/2;
mag1 = 1;

% 生成服从标准正态分布的方向角度
Ang1 = normrnd(mu,Sigma,[1,Nsd]);
% 计算荷载在水平方向投影的样本分量
Xi = cell(2,1);
Xi{1}   = kron(mag1,cos(Ang1));
Xi{2}   = kron(mag1,sin(Ang1));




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

