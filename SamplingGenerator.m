function [ximat,ximat4] = SamplingGenerator(sigma)
% Define the optimization problem and output file name
global ExamCase 
switch ExamCase
    case 101 % Cantilever Beam #1
      [ximat,ximat4] = SamplingCantilever1(sigma);
    case 102 % Cantilever Beam #2
         
    case 201 % Bridge Structure #1
         [ximat,ximat4] = SamplingBridge(sigma);
    case 301 % Column
        [ximat,ximat4] = SamplingColumn(sigma);
    case 401 % Carrier plate
        [ximat,ximat4] = SamplingCarrierPlate(sigma);
    case 501 % Clamped beam
        [ximat,ximat4] = SamplingClampedBeam(sigma);
    case 601 % Clamped beam
        [ximat,ximat4] = SamplingSquarePlate(sigma);
    case 801 % L Shape beam    
        [ximat,ximat4] = SamplingLBeam(sigma);      
end
end

