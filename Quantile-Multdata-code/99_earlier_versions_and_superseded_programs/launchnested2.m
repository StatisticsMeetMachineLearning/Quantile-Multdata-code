% Stops the five MATLAB processes started by launchnested.m (only those whose command line names nested_grid_results), then starts
% 15 new MATLAB processes: each of the five missing settings is split into 3 chunks of 67, 67 and 66 samples with different seeds.
% Results (simulated data only): <this folder>\nested_chunks ; logs log_<setting>_<chunk>.txt ; merge afterwards with mergenested
here = fileparts(mfilename('fullpath'));
cd(here);
ps = fullfile(here, 'killold.ps1');
fid = fopen(ps, 'w');
fprintf(fid, ['Get-CimInstance Win32_Process -Filter "Name=''MATLAB.exe''" | Where-Object { $_.CommandLine -like ''*nested_grid_results*'' } | ' ...
    'ForEach-Object { Stop-Process -Id $_.ProcessId -Force }\r\n']);
fclose(fid);
system(sprintf('powershell -NoProfile -ExecutionPolicy Bypass -File "%s"', ps));
pause(3);
outdir = fullfile(here, 'nested_chunks');
if ~exist(outdir, 'dir'), mkdir(outdir); end
jobs = [0.3 0.35; 0.3 0.50; 0.3 0.65; 0.6 0.35; 0.6 0.65];
R = [67 67 66];  seeds = [101 102 103];
exe = fullfile(matlabroot, 'bin', 'matlab.exe');
for k = 1:size(jobs, 1)
    for c = 1:3
        cmd = sprintf(['maxNumCompThreads(1); cd(''%s''); addpath(''%s''); diary(''%s''); ' ...
            'sim_suite(''nested'', %g, %g, 2500, %d, 50, %d, 0.05, 0.25, ''%s''); diary off;'], ...
            here, here, fullfile(outdir, sprintf('log_%d_%d.txt', k, c)), jobs(k, 1), jobs(k, 2), R(c), seeds(c), outdir);
        system(sprintf('start "nest%d_%d" /min "%s" -batch "%s"', k, c, exe, cmd));
    end
end
fprintf('Started %d MATLAB processes. Logs in %s\n', 15, outdir);
