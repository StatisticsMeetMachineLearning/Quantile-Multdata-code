% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: Appendix B
% PRODUCES: runs run_yxj and run_extra4 unattended
% Simulated data only.
%
function run_overnight(nw, part, nparts, R_extra, R_yxj)
% Runs EVERYTHING unattended (simulated data only):  quick tests, then the Yu-Xiang-Jeong comparison (run_yxj), then all further studies (run_extra4).
% An error in one step is caught and written to overnight_log.txt, and the program goes on with the next step.
%   run_overnight(20)              % one computer, 20 workers.  About 5-9 hours (my estimate, not timed).
%   run_overnight(20, 1, 2)        % computer 1 of 2 (about 3-5 hours).      run_overnight(20, 2, 2)    % computer 2 of 2
%   After computer 2 has finished, copy its folder 'archive' to computer 1 and rename it 'archive_pc2'; then on computer 1:  merge_overnight('archive_pc2')
% Finished chunks are kept: if MATLAB or the computer stops, start the same command again.
% When it is finished (one computer), results_for_claude.zip holds all result files.  Keep the computer awake (power plan: never sleep).
if nargin < 1 || isempty(nw), nw = 20; end
if nargin < 2 || isempty(part), part = 1; end
if nargin < 3 || isempty(nparts), nparts = 1; end
if nargin < 4 || isempty(R_extra), R_extra = 300; end
if nargin < 5 || isempty(R_yxj), R_yxj = 500; end
t0 = tic;
lg(sprintf('START overnight run, %d workers, part %d of %d', nw, part, nparts));
nt = min(nw, 4);
% ---- quick tests (a few minutes each); their folders are kept, so that error messages can be read afterwards ----
try
    lg('test of run_yxj');   run_yxj(nt, 4, 10, sprintf('test%d', part));
    lg('test of run_yxj finished');
catch ME
    lg(['TEST run_yxj FAILED: ' ME.message]);
end
try
    lg('test of run_extra4');   run_extra4(nt, 2, 10, 'test', 1, 1);
    lg('test of run_extra4 finished');
catch ME
    lg(['TEST run_extra4 FAILED: ' ME.message]);
end
move_csv('archive_tests');
% ---- Yu-Xiang-Jeong comparison ----
try
    lg('run_yxj started');   run_yxj(nw, R_yxj, 100, 'final', part, nparts);
    lg(sprintf('run_yxj finished, %.1f min since start', toc(t0)/60));
catch ME
    lg(['run_yxj FAILED: ' ME.message]);
end
% ---- all further studies ----
try
    lg('run_extra4 started');   run_extra4(nw, R_extra, 100, 'final4', part, nparts);
    lg(sprintf('run_extra4 finished, %.1f min since start', toc(t0)/60));
catch ME
    lg(['run_extra4 FAILED: ' ME.message]);
end
if nparts == 1, collect_results(); end
lg(sprintf('END, %.1f min in total', toc(t0)/60));
end

function lg(msg)
line = sprintf('%s  %s', datestr(now, 'yyyy-mm-dd HH:MM:SS'), msg);
disp(line);
fid = fopen('overnight_log.txt', 'a');  if fid > 0, fprintf(fid, '%s\n', line); fclose(fid); end
end

function move_csv(dest)
% test runs write csv files into the current folder; move them away so that they cannot be mistaken for results
if ~exist(dest, 'dir'), mkdir(dest); end
fs = [dir('extra4_*.csv'); dir('yxj_summary.csv'); dir('timing_extra4.csv')];
for i = 1:numel(fs)
    try, movefile(fs(i).name, fullfile(dest, fs(i).name), 'f'); catch, end %#ok<CTCH>
end
end
