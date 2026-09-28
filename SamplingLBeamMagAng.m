function [ximat,ximat4] = SamplingLBeamMagAng(magMean,magStd,angStd)
%% 设置样本数目 magMean,magStd
% 相关系数
% 正相关 rho(A,B)=1, 协方差矩阵副对角线元素=sigma1,sigma2
% 不相关 rho(A,B)=0, 副对角线元素为0;
% 负相关 rho(A,B)=-1,副对角线元素 为 -sigma1，-sigma2.
%% Initiation
global Nloadcase
Nsdm  = 1.0E3;    % 幅值样本数目
Nsda  = 1.0E4; % 方向样本数目
angMean = - pi/2;   
Ang = normrnd(angMean,angStd,[1,Nsda]); % 生成服从标准正态分布的方向角度
mag = normrnd(magMean,magStd,[1,Nsdm]);
%% 计算荷载在水平方向投影的样本分量
Xi = cell(Nloadcase,1);
Xi{1} = kron(mag,cos(Ang));
Xi{2} = kron(mag,sin(Ang));
%% 计算坐标xi的二阶矩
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

