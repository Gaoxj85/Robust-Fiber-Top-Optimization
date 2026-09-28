% run_deterministic_all.m
% 一键运行三个确定性算例并导出连续纤维结果
try
    disp('=== Starting Deterministic Cantilever ===');
    DeterministicDCP_Cantilever;
catch ME
    disp('Error in Cantilever:');
    disp(ME.message);
end

try
    disp('=== Starting Deterministic Column ===');
    DeterministicDCP_Column;
catch ME
    disp('Error in Column:');
    disp(ME.message);
end

try
    disp('=== Starting Deterministic L-Shape ===');
    DeterministicDCP_LShape;
catch ME
    disp('Error in L-Shape:');
    disp(ME.message);
end

disp('=== All calculations finished! ===');
exit;
