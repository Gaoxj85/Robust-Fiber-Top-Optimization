% Run all Phase 4 numerical validation studies.

clear; clc; close all;
script_dir = fileparts(mfilename('fullpath'));
cd(script_dir);

fprintf('============================================================\n');
fprintf('Phase 4 validation: coupled sensitivities\n');
fprintf('============================================================\n');
run('verify_coupled_sensitivities.m');

fprintf('\n============================================================\n');
fprintf('Phase 4 validation: compliance statistics\n');
fprintf('============================================================\n');
run('validate_compliance_statistics.m');

fprintf('\nAll Phase 4 validation studies completed.\n');
