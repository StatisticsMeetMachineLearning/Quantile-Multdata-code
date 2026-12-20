% Restarts chunk 2 of setting (rho = 0.3, censoring 50%) after its first run stopped with a linprog error (cqr_fit_path.m now catches such errors).
here = fileparts(mfilename('fullpath'));
outdir = fullfile(here, 'nested_chunks');
exe = fullfile(matlabroot, 'bin', 'matlab.exe');
cmd = sprintf(['maxNumCompThreads(1); cd(''%s''); addpath(''%s''); diary(''%s''); ' ...
    'sim_suite(''nested'', 0.3, 0.5, 2500, 67, 50, 102, 0.05, 0.25, ''%s''); diary off;'], ...
    here, here, fullfile(outdir, 'log_2_2b.txt'), outdir);
system(sprintf('start "nest2_2b" /min "%s" -batch "%s"', exe, cmd));
disp('restarted chunk 2 of rho 0.3, censoring 0.5');
