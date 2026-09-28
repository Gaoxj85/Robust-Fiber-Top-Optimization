function [ximat,ximat4] = SamplingLBeamMag(magMean,magStd)
% 设置样本数目 magMean,magStd
global Nloadcase
Nsd  = 1.0E7; 
Ang  = -pi/2;
mag = normrnd(magMean,magStd,[1,Nsd]);
Xi = cell(2,1); % 相关系数不为1时
Xi{1}   = kron(cos(Ang),mag); 
Xi{2}   = kron(sin(Ang),mag); 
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

