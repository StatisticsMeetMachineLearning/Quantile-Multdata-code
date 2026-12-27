% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: Appendix B
% PRODUCES: runs every block of sim_unified.m in order (restartable)
% Simulated data only.
%
% One command:  run_everything
% Runs pseudo-true values, then all blocks (grid 0.025, R = 500, B = 50) one after another.
% Finished blocks are skipped, so after an interruption just run  run_everything  again.
% Results: unified_results\*_summary.csv and *_bands.csv  (aggregates only).
cd(fileparts(mfilename('fullpath')));
out = 'unified_results';
if ~exist(out, 'dir'), mkdir(out); end
if ~exist(fullfile(out, 'truth4_misspec.mat'), 'file')
    sim_unified('truth', 1, 1, 1, out);
    old = fullfile(out, 'common_raw.mat');          % results computed with earlier pseudo-true values: keep them aside and rerun
    if exist(old, 'file'), movefile(old, fullfile(out, 'common_raw_old.mat')); end
end
blocks = {'hetero', 'nonnormal', 'robust', 'frailty', 'common', 'main'};   % short ones first
for i = 1:numel(blocks)
    if exist(fullfile(out, [blocks{i} '_raw.mat']), 'file')
        fprintf('Block %s already finished, skipped.\n', blocks{i});
    else
        sim_unified(blocks{i}, 500, 50, 1, out);
    end
end
fprintf('\nALL DONE. Send the *_summary.csv and *_bands.csv files in %s.\n', fullfile(pwd, out));
