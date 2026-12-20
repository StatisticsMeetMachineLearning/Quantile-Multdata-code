function run_robust(level, varargin)
% Robustness experiments: (1) censoring mechanism, (2) small n and larger clusters. Same one-command style as run_all_simulations.
%   run_robust('test')                       a few minutes, tiny sizes: checks that everything runs
%   run_robust('final')                      article scale, one process (about 10 core-hours)
%   run_robust('final','part',k,'of',N)      this process does jobs k, k+N, k+2N ... (used by run_robust_parallel.bat)
%   run_robust('final','summarize',true)     merge all finished jobs into robust/summary_final.csv and a zip 
% Finished jobs leave marker files, so stopping (Ctrl-C) and re-running the same command resumes.
% Needs in the folder: sim_robust.m, cqr_fit_path.m (Optimization Toolbox, linprog).
if nargin < 1, level = 'test'; end
p = inputParser;  addParameter(p, 'part', 1);  addParameter(p, 'of', 1);  addParameter(p, 'summarize', false);
parse(p, varargin{:});  o = p.Results;
root = 'robust';  rdir = fullfile(root, level);  ddir = fullfile(root, ['done_' level]);
for d = {root, rdir, ddir}, if ~exist(d{1}, 'dir'), mkdir(d{1}); end, end
warning('off', 'MATLAB:nearlySingularMatrix');  warning('off', 'MATLAB:singularMatrix');

if strcmp(level, 'test'), Rch = 2;  B = 10; else, Rch = 25; B = 100; end
% columns: scenario, n, J, number of chunks of Rch replicates, first chunk id (the chunk id decides the random seed)
% experiment 1: censoring mechanism (n = 200, J = 2); experiment 2: size (J = 2) and cluster size (n = 100)
cfg = {'indep', 200, 2, 8, 1; 'covdep', 200, 2, 8, 1; 'common', 200, 2, 8, 1; 'info3', 200, 2, 8, 1; 'info6', 200, 2, 8, 1; ...
       'indep', 30, 2, 8, 1; 'indep', 50, 2, 8, 1; 'indep', 100, 2, 8, 1; 'indep', 100, 5, 8, 1; 'indep', 100, 10, 8, 1};
if strcmp(level, 'test'), cfg = cfg([1 4 9], :); cfg(:, 2) = {60; 60; 40}; cfg(:, 4) = {2; 2; 2}; end
if strcmp(level, 'extra')    % follow-up: more replicates (new seeds) for the covariate-dependent censoring and the small-n anomaly
    cfg = {'covdep', 200, 2, 24, 101; 'covdep', 400, 2, 16, 101; 'indep', 30, 2, 16, 101; 'indep', 50, 2, 16, 101};
end
jobs = {};
for q = 1:size(cfg, 1), for c = cfg{q,5} + (0:cfg{q,4}-1), jobs(end+1, :) = {cfg{q,1}, cfg{q,2}, cfg{q,3}, c}; end, end   %#ok<AGROW>

if o.summarize, summarize(rdir, root, level, cfg); return; end
diary off;  diary(fullfile(root, sprintf('log_%s_part%d.txt', level, o.part)));  diary on;
fprintf('==== run_robust(%s) part %d of %d | %s | MATLAB %s ====\n', level, o.part, o.of, datestr(now), version);
mine = find(mod((1:size(jobs, 1)) - 1, o.of) == o.part - 1);
T0 = tic;
for ii = 1:numel(mine)
    k = mine(ii);  [scen, n, J, c] = jobs{k, :};
    tag = sprintf('%s_n%d_J%d_c%d', scen, n, J, c);  marker = fullfile(ddir, [tag '.txt']);
    if exist(marker, 'file'), fprintf('[%d/%d] %s already finished, skipped\n', ii, numel(mine), tag); continue; end
    fprintf('\n[%d/%d] %s start %s\n', ii, numel(mine), tag, datestr(now));
    t1 = tic;
    try
        sim_robust(scen, n, J, Rch, B, c, fullfile(rdir, [tag '.mat']));
        fid = fopen(marker, 'w');  fprintf(fid, '%s\n', datestr(now));  fclose(fid);
        fprintf('[%d/%d] %s finished in %.1f min; process total %.1f min\n', ii, numel(mine), tag, toc(t1)/60, toc(T0)/60);
    catch ME
        fprintf(2, '[%d/%d] %s FAILED: %s\n', ii, numel(mine), tag, ME.message);
    end
end
fprintf('\nPart %d finished, total %.1f min. When every part is done run: run_robust(''%s'',''summarize'',true)\n', o.part, toc(T0)/60, level);
diary off;
end

function summarize(rdir, root, level, cfg)
rows = {};  REP = [0.25 0.50];
for q = 1:size(cfg, 1)
    f = dir(fullfile(rdir, sprintf('%s_n%d_J%d_c*.mat', cfg{q,1}, cfg{q,2}, cfg{q,3})));
    if isempty(f), continue; end
    S = arrayfun(@(x) load(fullfile(x.folder, x.name)), f);
    grid = S(1).grid;  idx = S(1).idx;  win = S(1).win;  truth = 0.5;
    beta = cat(3, S.beta);  cens = [S.cens];
    for sch = {'cluster', 'member'}
        sd = cat(3, S.(['sd_' sch{1}]));  supt = [S.(['supt_' sch{1}])];  cst = cat(1, S.(['cst_' sch{1}]));
        nrep = size(beta, 3);
        simcov = mean(squeeze(max(abs(beta(win, 2, :) - truth) ./ sd(win, 2, :), [], 1))' <= supt);
        crej = mean(cst(:, 1) > cst(:, 2));
        for j = 1:2
            b = squeeze(beta(idx(j), 2, :));  s = squeeze(sd(idx(j), 2, :));
            rows(end+1, :) = {cfg{q,1}, cfg{q,2}, cfg{q,3}, sch{1}, REP(j), nrep, mean(cens), mean(b) - truth, std(b), mean(s), ...
                mean(abs(b - truth) <= 1.96 * s), simcov, crej};   %#ok<AGROW>
        end
    end
end
T = cell2table(rows, 'VariableNames', {'scenario', 'n', 'J', 'scheme', 'tau', 'nrep', 'censoring', 'bias', 'ESD', 'mean_SE', 'coverage95', 'supt_coverage', 'const_test_reject'});
disp(T);
writetable(T, fullfile(root, ['summary_' level '.csv']));
zipfile = fullfile(root, ['robust_summaries_' level '.zip']);
zip(zipfile, {fullfile(root, ['summary_' level '.csv']), fullfile(root, 'log_*.txt')});
fprintf('Written %s and %s (simulated data only). Send the zip back.\n', fullfile(root, ['summary_' level '.csv']), zipfile);
end
