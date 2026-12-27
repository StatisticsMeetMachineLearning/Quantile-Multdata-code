% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 4.2 (nested design, Table 3)
% PRODUCES: launches the chunks of settings 14-17 (nested rho 0.6 x 50% and rho 0.9 x {35,50,65}%)
%
% Starts 16 MATLAB processes (one core each): the 4 nested settings (settings 14-17 of sim_42_075) x 4 chunks of 50 samples.
% Results (simulated data only): <this folder>\sim42_nested ; logs log_<setting>_<chunk>.txt
here = fileparts(mfilename('fullpath'));
outdir = fullfile(here, 'sim42_nested');
if ~exist(outdir, 'dir'), mkdir(outdir); end
fprintf('This computer reports %d cores.\n', feature('numcores'));
exe = fullfile(matlabroot, 'bin', 'matlab.exe');
for c = 14:17
    for k = 1:4
        r0 = 50*(k-1) + 1;  r1 = 50*k;
        cmd = sprintf(['maxNumCompThreads(1); cd(''%s''); addpath(''%s''); diary(''%s''); ' ...
            'sim_42_075d(''all'', 500, 200, 50, 11, ''%s'', %d, %d, %d); diary off;'], ...
            here, here, fullfile(outdir, sprintf('log_%d_%d.txt', c, k)), outdir, c, r0, r1);
        system(sprintf('start "s42_%d_%d" /min "%s" -batch "%s"', c, k, exe, cmd));
    end
end
disp('Started 16 MATLAB processes.');
