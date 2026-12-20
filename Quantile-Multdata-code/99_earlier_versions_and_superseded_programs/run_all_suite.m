function A = run_all_suite(scale)
% Run the whole Monte Carlo suite (items 1-6) and archive the results; returns the archive folder.
%   run_all_suite('pilot')  quick check: grid/het/disc n=200, R=40, Bmult=40; nested n=1000, R=30, Bmult=30
%   run_all_suite('final')  article scale:  grid/het/disc n=200, R=500, Bmult=100; nested n=2500, R=200, Bmult=100
% Set USE_PAR = true below if you have the Parallel Computing Toolbox.
if nargin < 1, scale = 'pilot'; end
USE_PAR = false;
SEED = 11;  STEP = 0.05;
switch scale
    case 'pilot'
        R_GRID = 40;   B_GRID = 40;   N_GRID = 200;   R_NEST = 30;   B_NEST = 30;   N_NEST = 1000;
    case 'final'
        R_GRID = 500;  B_GRID = 100;  N_GRID = 200;   R_NEST = 200;  B_NEST = 100;  N_NEST = 2500;
    otherwise
        error('scale must be ''pilot'' or ''final''');
end

jobs = {};   % {mode, A, B, n, R, Bmult}
jobs(end+1, :) = {'nested', 0.9, 0.5, N_NEST, R_NEST, B_NEST};
for ry = [0 0.6 0.9]
    for rx = [0 0.5 1]
        jobs(end+1, :) = {'grid', ry, rx, N_GRID, R_GRID, B_GRID};
    end
end
for ry = [0.6 0.9]
    jobs(end+1, :) = {'het',  ry, 0.5, N_GRID, R_GRID, B_GRID};
    jobs(end+1, :) = {'disc', ry, 0.5, N_GRID, R_GRID, B_GRID};
end
jobs(end+1, :) = {'nested', 0.9, 0.35, N_NEST, R_NEST, B_NEST};
jobs(end+1, :) = {'nested', 0.9, 0.65, N_NEST, R_NEST, B_NEST};
jobs(end+1, :) = {'nested', 0.6, 0.5,  N_NEST, R_NEST, B_NEST};

A = archive_start('suite', true);    % results, console log and figure are archived in this folder
nj = size(jobs, 1);
totRep = sum(cell2mat(jobs(:, 5)));
fprintf('%d configurations, %d replicates in total\n', nj, totRep);
T0 = tic;
if USE_PAR
    parfor j = 1:nj
        sim_suite(jobs{j, 1}, jobs{j, 2}, jobs{j, 3}, jobs{j, 4}, jobs{j, 5}, jobs{j, 6}, SEED, STEP, 0.25, A);
    end
else
    doneRep = 0;
    for j = 1:nj
        fprintf('\n[config %d/%d] %s A=%g B=%g   replicates done so far: %d/%d\n', j, nj, jobs{j, 1}, jobs{j, 2}, jobs{j, 3}, doneRep, totRep);
        sim_suite(jobs{j, 1}, jobs{j, 2}, jobs{j, 3}, jobs{j, 4}, jobs{j, 5}, jobs{j, 6}, SEED, STEP, 0.25, A);
        doneRep = doneRep + jobs{j, 5};
        el = toc(T0);
        fprintf('[config %d/%d finished] total elapsed %.1f min, estimated remaining %.1f min\n', j, nj, el/60, el/doneRep*(totRep-doneRep)/60);
    end
end
fprintf('\nAll done in %.1f min\n', toc(T0)/60);
T = summarize_suite(fullfile(A, sprintf('*_s%d.mat', SEED)));
writetable(T, fullfile(A, 'suite_summary.csv'));
disp(T);  show_table(T, 'Monte Carlo suite: summary');
% Figure: empirical SD (truth) vs mean multiplier SEs at tau = 0.5, last coefficient of each configuration
cfgs = unique(T.config, 'stable');  M = zeros(numel(cfgs), 3);
for i = 1:numel(cfgs)
    rr = T(strcmp(T.config, cfgs{i}) & T.tau == 0.5, :);  [~, ix] = max(rr.coef);
    M(i, :) = [rr.ESD(ix), rr.ASE_cluster(ix), rr.ASE_member(ix)];
end
fh = figure('Position', [100 100 1100 440]);  bar(M);
set(gca, 'XTick', 1:numel(cfgs), 'XTickLabel', cfgs, 'TickLabelInterpreter', 'none');  xtickangle(60);
legend({'empirical SD (target)', 'cluster multiplier SE', 'member-wise multiplier SE'}, 'Location', 'best');
ylabel('standard error at \tau = 0.5');  title('Standard errors: cluster vs member-wise multiplier');
try, exportgraphics(fh, fullfile(A, 'suite_se_comparison.png'), 'Resolution', 170); catch, saveas(fh, fullfile(A, 'suite_se_comparison.png')); end
fprintf('Results archived in %s\n', A);
if usejava('desktop'), msgbox(sprintf('Finished. Results are archived in:\n%s', fullfile(pwd, A)), 'run_all_suite'); end
archive_stop;
