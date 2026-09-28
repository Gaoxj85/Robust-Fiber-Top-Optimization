function [ximat,ximat4] = SamplingCarrierPlate(sigma0)
% 设置样本数目
global Nloadcase
 Nsd  = 1.0E7; % 方向样本数目
 mu0 = - pi/2;
 qmag  = 0.10;
%% 生成服从标不同概率密度分布的方向角度
 ProbabilityType = 1;
 switch ProbabilityType
     case 1 % Normal distribution Ang = normrnd(mu0,Sigma0,[1,Nsd]);
         Rnum = makedist('Normal','mu',mu0,'sigma',sigma0);
         Ang = random(Rnum,[1,Nsd]); 
     case 2 % Uniform distribution Ang = -4*pi/9+pi/9*rand(1,Nsd);
         bondValue = [mu0+sqrt(3)*sigma0 mu0-sqrt(3)*sigma0];
         a0 = min(bondValue);b0 = max(bondValue);
         Rnum = makedist('Uniform','lower',a0,'upper',b0);
         Ang = random(Rnum,[1,Nsd]); 
     case 3 % Gumbel distribution
         gamma   = 0.5772156649; %% Constant
         % 确定Matlab函数中的参数 Location(mu) 和 Scale（Sigma)
         sigma = sqrt(6)*sigma0/pi;mu = mu0 - gamma*sigma;
         % 生成Gumbel分布
         Rnum = makedist('ExtremeValue','mu',-mu,'sigma',sigma);
         Ang = -random(Rnum,[1,Nsd]); 
 end
%  mu1 = [mean(Ang) mu0]
%  sigma1 = [std(Ang) sigma0] 
% %% Generate Probality density function
% x0 = linspace(-2.5,0.5,Nsd);
% Rho_theta = pdf(Rnum,-x0);  % for Gumbel  use -x0
% plot(x0,Rho_theta);
%==========================================================================
%% 计算荷载在水平方向投影的样本分量
Xi = cell(Nloadcase,1);
Xi{1}   = kron(qmag,cos(Ang));
Xi{2}   = kron(qmag,sin(Ang));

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

