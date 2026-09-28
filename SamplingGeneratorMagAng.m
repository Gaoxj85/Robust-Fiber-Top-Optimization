function [ximat,ximat4] = SamplingGeneratorMagAng(magMean,magStd,angStd)
% Define the optimization problem and output file name
global ExamCase 
switch ExamCase
    case 701 % Column under two concentrated loads
     [ximat,ximat4] = SamplingColumn2Loads(magMean,magStd,angStd); 
    case 801 % L-shape
     [ximat,ximat4] = SamplingLBeamMagAng(magMean,magStd,angStd);        
end
end

