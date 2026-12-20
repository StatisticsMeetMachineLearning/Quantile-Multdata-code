% Starts five separate MATLAB processes, one per missing setting of the nested design (n = 2500, 200 samples, 50 perturbed estimates per scheme).
% Results (simulated data only): <this folder>\nested_grid_results\*_summary.csv ; logs: log_1.txt ... log_5.txt
here = fileparts(mfilename('fullpath'));
cd(here);
outdir = fullfile(here, 'nested_grid_results');
if ~exist(outdir, 'dir'), mkdir(outdir); end
jobs = [0.3 0.35; 0.3 0.50; 0.3 0.65; 0.6 0.35; 0.6 0.65];
exe = fullfile(matlabroot, 'bin', 'matlab.exe');
for k = 1:size(jobs, 1)
    cmd = sprintf(['maxNumCompThreads(1); cd(''%s''); addpath(''%s''); diary(''%s''); ' ...
        'sim_suite(''nested'', %g, %g, 2500, 200, 50, 11, 0.05, 0.25, ''%s''); diary off;'], ...
        here, here, fullfile(outdir, sprintf('log_%d.txt', k)), jobs(k, 1), jobs(k, 2), outdir);
    system(sprintf('start "nested%d" /min "%s" -batch "%s"', k, exe, cmd));
end
fprintf('Started %d MATLAB processes (%d logical cores on this computer). Logs in %s\n', size(jobs, 1), feature('numcores'), outdir);
