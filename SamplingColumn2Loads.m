function [ximat,ximat4] = SamplingColumn2Loads(magMean,magStd,angStd)
%% 设置样本数目 magMean,magStd
% 相关系数
% 正相关 rho(A,B)=1, 协方差矩阵副对角线元素=sigma1,sigma2
% 不相关 rho(A,B)=0, 副对角线元素为0;
% 负相关 rho(A,B)=-1,副对角线元素 为 -sigma1，-sigma2.
%% Initiation
global Nloadcase
Nsdm  = 3.0E7; % 幅值样本数目
Nsda  = 1;%1.0E4; % 方向样本数目
angMean = -pi/2;
%% 假定两荷载方向角度正相关，幅值相关性为不同的情况
iicase = 1; % 相关性情况
IsMultiVariable = 0;
if IsMultiVariable
    Covariance = magStd^2;
    AngCovMat = (angStd^2)*[1 0;0 1];
    AngMeanMat=[angMean angMean];
    Ang1  = mvnrnd(AngMeanMat,AngCovMat,Nsda);
    % 生成不同相关系数的幅值
    muMat = [magMean magMean];
    switch iicase
        case 1
            CovMat = [1 1;1 1];  %
        case 2
            CovMat = [1 0; 0 1]; %
        case 3
            CovMat = [1 -1;-1 1];%
    end
    sigmaMat = Covariance*CovMat;
    Rmag = mvnrnd(muMat,sigmaMat,Nsdm);
    mag1 =  Rmag(:,1);
    mag2 =  Rmag(:,2); % -表示幅值方向相反
else    
    Ang1 = normrnd(angMean,angStd,[1,Nsda]);% 生成服从标准正态分布的方向角度
%     Ang1 = angMean;
%     mag1 = magMean;
    mag1 = normrnd(magMean,magStd,[1,Nsdm]);
end
% mag1 = magMean;
% mag2 = magMean;

% Teststd1 = std(Rmag(:,1))
% Teststd2 = std(Rmag(:,2))
% Teststd3 = corrcoef(Rmag(:,1),Rmag(:,2))
%% 计算荷载在水平方向投影的样本分量
Xi = cell(Nloadcase,1);
Xi{1}   = kron(mag1,cos(Ang1));
Xi{2}   = kron(mag1,sin(Ang1));
% Xi{3}   = kron(mag2,cos(Ang1));
% Xi{4}   = kron(mag2,sin(Ang1));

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
%% following just for a simple test
% testMagMean = mean(Xi{2})
% textMagstd  = std(Xi{2})
% testsum1= sum(sum(sum(sum(ximat4))))
% sigma2C = 0.0;
% for II = 1:1:Nloadcase
%     for JJ = 1:1:Nloadcase
%         for KK = 1:1:Nloadcase
%             for LL = 1:1:Nloadcase
%                 sigma2C = sigma2C + (ximat4(II,JJ,KK,LL)-ximat(II,JJ)*ximat(KK,LL));
%             end
%         end
%     end
% end
% sigma2C 
end

