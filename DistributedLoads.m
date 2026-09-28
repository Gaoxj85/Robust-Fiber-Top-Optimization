function [EigOut,EigVecOut] = DistributedLoads(CL,LoadLocXY,s0)
% Expected compliance of structures under distributed loads with
% uncertainty
% CL: Correlation lenght of random field
% LoadLocXY: X and Y coordinates of load location
% s0: Significance of measure and its threshold value
% =========================================================================
NumLoad = size(LoadLocXY,1);
M0 = 0;Flag = 1;
%% Calculate the eigenvalues of the covariance matrix
CovMat  = zeros(NumLoad,NumLoad);
for II = 1:NumLoad
    NormLoadLoc = sqrt((LoadLocXY(:,1)-LoadLocXY(II,1)).^2+(LoadLocXY(:,2)-LoadLocXY(II,2)).^2); 
    CovMat(II,:) = exp(-NormLoadLoc/CL);
end
[Qvec,Lambdamat]=eigs(CovMat,min(NumLoad,50));
Lambda = diag(Lambdamat);
SumLambda = 0.0;
%% Determine the number M according to the significance measure and the threshold
CritValue = sum(diag(CovMat))*s0;
while Flag
    M0 = M0+1;
    SumLambda = SumLambda+Lambda(M0);
    Flag =  (SumLambda <CritValue);
end
%% Output the weight and load case
EigOut = ones(M0+1,1);
EigVecOut = zeros(NumLoad,M0+1);
EigOut(2:end) = Lambda(1:M0);
EigVecOut(:,1) = 1.0;
EigVecOut(:,2:end) = Qvec(:,1:M0);
end

