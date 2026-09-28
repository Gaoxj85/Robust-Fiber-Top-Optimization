function [ximat,ximat4] = SamplingCantileverMag901(magMean,magStd)
% 设置样本数目 magMean,magStd
global Nloadcase
Nsd  = 1.0E7; 
Xi = cell(Nloadcase,1);
n = 1;
%% 四种工况
switch Nloadcase
    case 1
        muMat  = magMean; 
        sigmaMat = magStd.^2;
        Rmag = mvnrnd(muMat,sigmaMat,Nsd);
        Xi{1} = Rmag;
    case 2
        tStart0 = tic;
        for ii=1:1:n
        muMat = [magMean magMean];
        sigmaMat = magStd^2*[1 0; 0 1];
        Rmag = mvnrnd(muMat,sigmaMat,Nsd);
%         Xi{1} =  Rmag(:,1);
%         Xi{2} =  Rmag(:,2);
        end
        tEnd0 = toc(tStart0);
    case 3
        muMat = [magMean magMean magMean];
        sigmaMat = magStd^2*[1 0 0; 0 1 0; 0 0 1];
        Rmag = mvnrnd(muMat,sigmaMat,Nsd);
        Xi{1} =  Rmag(:,1);
        Xi{2} =  Rmag(:,2);
        Xi{3} =  Rmag(:,3);
    case 4
        muMat = [magMean magMean magMean magMean];
        sigmaMat = magStd^2*[1 0 0 0; 0 1 0 0; 0 0 1 0;0 0 0 1];
        Rmag = mvnrnd(muMat,sigmaMat,Nsd);
        Xi{1} =  Rmag(:,1);
        Xi{2} =  Rmag(:,2);
        Xi{3} =  Rmag(:,3);
        Xi{4} =  Rmag(:,4);
end
Tss0 = tEnd0/n
Xi{1} =  Rmag(:,1);
Xi{2} =  Rmag(:,2);
% Meanmag2   = -Meanmag1;
% Sigmamag2  =  Sigmamag1;

% n = 10; 
% tic
% for ii=1:1:n
% 生成服从标准正态分布的方向角度
% mag1 = normrnd(Meanmag1,Sigmamag1,[1,Nsd]);
% mag2 = normrnd(Meanmag2,Sigmamag2,[1,Nsd]);
% end
% timeTotal = toc;
% tLoop1 = timeTotal/n
% Teststd1 = std(Rmag(:,1))
% Teststd2 = std(Rmag(:,2))
% Teststd3 = corrcoef(Rmag(:,1),Rmag(:,2))
%% 相关系数为1时
% Xi = cell(1,1); % 相关系数为1时，Nloadcase为1，一个工况，2个荷载同时作用
% Xi{1}   = kron(mag1,sin(Ang1)); 
% 计算坐标xi的二阶矩
tStart1 = tic;
for iii=1:n
ximat   = zeros(Nloadcase,Nloadcase);
for I = 1:1:Nloadcase
    for J = I:1:Nloadcase
        ximat(I,J) = mean(Xi{I}.*Xi{J},'all');
        if J>I
           ximat(J,I) = ximat(I,J); 
        end
    end
end
end 
T2 = toc(tStart1)/n
% 计算坐标xi的四阶矩
TStart4 = tic;
for iii=1:n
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
T4 = toc(TStart4)/n
xxx=1
end

