function merge_extra(indir, outdir)
% Merge the 8 chunk files of config 4/4 (rho = 0.9, alt) into one result file, then summarise ALL four SOLVD-like configs.
%   merge_extra                      uses archive\solvd_rho09_par and writes archive\solvd_rho09_merged
% Afterwards it looks for the other three configs in archive\solvd_2*\ (from run_all_simulations) and writes solvd_summary_large.csv.
if nargin < 1, indir = fullfile('archive', 'solvd_rho09_par'); end
if nargin < 2, outdir = fullfile('archive', 'solvd_rho09_merged'); end
f = dir(fullfile(indir, 'solvd_rho0.9_alt_*_s*.mat'));
assert(~isempty(f), 'no chunk files found in %s (have all 8 processes finished?)', indir);
fprintf('Merging %d chunk files\n', numel(f));
S = arrayfun(@(x) load(fullfile(x.folder, x.name)), f);
M = S(1);
M.beta = cat(3, S.beta);
for s = {'cluster', 'member', 'boot'}
    M.(['sd_' s{1}])   = cat(3, S.(['sd_' s{1}]));
    M.(['supt_' s{1}]) = cat(1, S.(['supt_' s{1}]));
    M.(['cst_' s{1}])  = cat(3, S.(['cst_' s{1}]));
end
M.cens = [S.cens];  M.nrep = sum([S.nrep]);  M.secs = sum([S.secs]);
fprintf('Total replicates: %d\n', M.nrep);
if ~exist(outdir, 'dir'), mkdir(outdir); end
save(fullfile(outdir, 'solvd_rho0.9_alt_n2569_st0.05_s31.mat'), '-struct', 'M');
g = [dir(fullfile('archive', 'solvd_2*', 'solvd_*_s31.mat')); dir(fullfile(outdir, 'solvd_*_s31.mat'))];
T = summarize_extra(fullfile({g.folder}, {g.name}));
writetable(T, 'solvd_summary_large.csv');  disp(T);
fprintf('Written solvd_summary_large.csv (simulated data only). Send it back.\n');
end
