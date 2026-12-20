function T = run_nested_grid(R, Bmult)
% Completes the nested-endpoints design of Section 4.2 to the full 3 x 3 grid  rho in {0.3, 0.6, 0.9}  x  censoring rate in {35%, 50%, 65%}.
% The four settings (0.6,50%), (0.9,35%), (0.9,50%), (0.9,65%) already exist; this program runs the five missing ones
% (0.3,35%), (0.3,50%), (0.3,65%), (0.6,35%), (0.6,65%) with the same program (sim_suite 'nested'), n = 2500, R samples, Bmult draws.
%   run_nested_grid            % R = 200, Bmult = 50  (as in the manuscript)
%   run_nested_grid(4, 4)      % smoke test, a few minutes
% Output folder nested_grid_results: one .mat per setting (all samples), nested_grid_summary.csv, nested_grid_time.csv, console_log.txt.
% Simulated data only. Needs sim_suite.m, summarize_suite.m, cqr_fit_path.m in the same folder.
if nargin < 1 || isempty(R), R = 200; end
if nargin < 2 || isempty(Bmult), Bmult = 50; end
SEED = 11;  STEP = 0.05;  N = 2500;
outdir = 'nested_grid_results';
if ~exist(outdir, 'dir'), mkdir(outdir); end
diary(fullfile(outdir, 'console_log.txt'));
cleaner = onCleanup(@() diary('off'));
addpath(fileparts(mfilename('fullpath')));
jobs = [0.3 0.35; 0.3 0.50; 0.3 0.65; 0.6 0.35; 0.6 0.65];
nj = size(jobs, 1);
sec = zeros(nj, 1);
usePar = license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel'));
if usePar
    try
        if isempty(gcp('nocreate')), parpool; end
        here = fileparts(mfilename('fullpath'));
        pctRunOnAll(sprintf('addpath(''%s'')', strrep(here, '''', '''''')));
        fprintf('Using %d workers, one setting per worker.\n', gcp().NumWorkers);
    catch ME
        fprintf('No parallel pool (%s); running serially.\n', strtrim(ME.message));  usePar = false;
    end
end
T0 = tic;
if usePar
    parfor j = 1:nj
        t1 = tic;
        sim_suite('nested', jobs(j, 1), jobs(j, 2), N, R, Bmult, SEED, STEP, 0.25, outdir);
        sec(j) = toc(t1);
    end
else
    for j = 1:nj
        t1 = tic;
        fprintf('\n[setting %d/%d] rho = %g, censoring = %g\n', j, nj, jobs(j, 1), jobs(j, 2));
        sim_suite('nested', jobs(j, 1), jobs(j, 2), N, R, Bmult, SEED, STEP, 0.25, outdir);
        sec(j) = toc(t1);
    end
end
fprintf('\nAll done in %.1f min\n', toc(T0)/60);
T = summarize_suite(fullfile(outdir, sprintf('nested_*_s%d.mat', SEED)));
writetable(T, fullfile(outdir, 'nested_grid_summary.csv'));
writetable(table(jobs(:, 1), jobs(:, 2), sec/60, 'VariableNames', {'rho', 'cens', 'minutes'}), fullfile(outdir, 'nested_grid_time.csv'));
disp(T);
fprintf('Written %s (simulated data only).\n', fullfile(outdir, 'nested_grid_summary.csv'));
end
