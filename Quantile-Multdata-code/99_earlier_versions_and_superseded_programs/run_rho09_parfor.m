function run_rho09_parfor(nw)
% Config 4/4 (rho = 0.9, alternative) of the SOLVD-like power study with the Parallel Computing Toolbox: 400 replicates spread
% over nw workers (default 10). Same seeds as the sequential run, so the result is the same data sets as run_solvd_power would use.
%   run_rho09_parfor        or        run_rho09_parfor(12)
% Output: archive\solvd_rho09_merged\solvd_rho0.9_alt_n2569_st0.05_s31.mat and a summary csv next to it. Send the csv back.
if nargin < 1, nw = 10; end
outdir = fullfile('archive', 'solvd_rho09_merged');
if ~exist(outdir, 'dir'), mkdir(outdir); end
delete(gcp('nocreate'));  parpool('Processes', nw);
diary(fullfile(outdir, 'log_parfor.txt'));
tic;
sim_extra_par('nested_solvd', 0.9, 1, 2569, 400, 100, 0, 31, 0.05, outdir);
fprintf('Total %.1f min\n', toc/60);
diary off;
f = dir(fullfile(outdir, 'solvd_*_s31.mat'));
T = summarize_extra(fullfile({f.folder}, {f.name}));
writetable(T, 'solvd_summary_large.csv');  disp(T);
fprintf('Written solvd_summary_large.csv (simulated data only). Send it back.\n');
end
