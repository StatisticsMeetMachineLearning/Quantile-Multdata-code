function R = run_all_simulations(level, varargin)
% RUN_ALL_SIMULATIONS  Every remaining simulation for the article, in one command, with tic/toc for every stage.
%
%   run_all_simulations('test')    a few minutes: tiny sizes, checks that every stage runs end to end (do this first)
%   run_all_simulations('final')   article scale; can take many hours. Safe to stop (Ctrl-C) and start again with the
%                                  same command: finished stages are skipped (marker files in sim_all/done/).
%   run_all_simulations('final', 'only', {'compare','frailty'})   run only some stages
%   run_all_simulations('final', 'skip', {'power'})               run all except some stages
%   run_all_simulations('final', 'restart', true)                 forget finished stages and run everything again
%
% Stages (in this order; the longest one is last):
%   compare   sim_compare   proposed QR vs marginal Cox vs marginal Weibull AFT; scenarios null / loc / cross  (Section: comparison with other methods)
%   frailty1  sim_frailty   shared gamma frailty (Kendall tau 1/3), unequal cluster sizes                        (non-copula dependence)
%   frailty2  sim_frailty   stronger frailty (theta = 2), clusters of size 2
%   unequal   sim_unequal   unequal cluster sizes: point estimation (n = 200, 400) and cluster vs member-wise inference
%   power     run_solvd_power('large')  SOLVD-like power / size study, scale 'large'
% No SOLVD data are used by any of these stages (the SOLVD-like design is calibrated to published numbers).
% Real-data analyses (Kenya, SOLVD) are separate programs and are NOT run here.
%
% Needs in the current folder: all the .m files of the package (cqr_fit_path.m, sim_*.m, run_solvd_power.m, archive_*.m,
% summarize_unequal.m, show_table.m, sim_extra.m) and kenyaPengLiu.csv. Needs the Optimization and Statistics Toolboxes.
%
% Outputs: sim_all/timing.csv (seconds per stage), sim_all/console_log.txt (everything printed), the stage result folders
% (sim_all/compare, sim_all/frailty1, ..., archive/...), and sim_all_summaries.zip: only SUMMARY tables and logs
% (no individual-level data) - this is the output file.
if nargin < 1, level = 'test'; end
p = inputParser;  addParameter(p, 'only', {});  addParameter(p, 'skip', {});  addParameter(p, 'restart', false);
parse(p, varargin{:});  o = p.Results;
if ischar(o.only), o.only = {o.only}; end
if ischar(o.skip), o.skip = {o.skip}; end
assert(any(strcmp(level, {'test', 'final'})), 'level must be ''test'' or ''final''');

root = 'sim_all';  donedir = fullfile(root, ['done_' level]);
if ~exist(root, 'dir'), mkdir(root); end
if ~exist(donedir, 'dir'), mkdir(donedir); end
if o.restart, delete(fullfile(donedir, '*.txt')); end
logfile = fullfile(root, ['console_log_' level '.txt']);
diary off;  diary(logfile);  diary on;
fprintf('==== run_all_simulations(%s) | %s | MATLAB %s ====\n', level, datestr(now), version);
warning('off', 'MATLAB:nearlySingularMatrix');  warning('off', 'MATLAB:singularMatrix');

% ---------- stage definitions: {name, function handle} ----------
st = {};
if strcmp(level, 'test')
    st(end+1, :) = {'compare',  @() sim_compare(60, 3, 'Bq', 10, 'Bc', 10, 'outdir', fullfile(root, 'compare_test'))};
    st(end+1, :) = {'frailty1', @() sim_frailty(60, 3, 'B', 10, 'Bboot', 0, 'outdir', fullfile(root, 'frailty1_test'))};
    st(end+1, :) = {'frailty2', @() sim_frailty(60, 3, 'theta', 2, 'sizes', 'two', 'B', 10, 'Bboot', 0, 'outdir', fullfile(root, 'frailty2_test'))};
    st(end+1, :) = {'unequal_point', @() sim_unequal('point', 200, 3)};
    st(end+1, :) = {'unequal_infer', @() sim_unequal('infer', 1, 2, 19)};
    st(end+1, :) = {'power',    @() run_solvd_power('pilot')};
else
    st(end+1, :) = {'compare',  @() sim_compare(200, 200, 'Bq', 100, 'Bc', 100, 'outdir', fullfile(root, 'compare'))};
    st(end+1, :) = {'frailty1', @() sim_frailty(200, 300, 'B', 200, 'Bboot', 100, 'outdir', fullfile(root, 'frailty1'))};
    st(end+1, :) = {'frailty2', @() sim_frailty(200, 300, 'theta', 2, 'sizes', 'two', 'B', 200, 'Bboot', 100, 'outdir', fullfile(root, 'frailty2'))};
    st(end+1, :) = {'unequal_point_n200', @() sim_unequal('point', 200, 400)};
    st(end+1, :) = {'unequal_point_n400', @() sim_unequal('point', 400, 400)};
    for c = 0:4                                   % 5 chunks of 60 datasets: an interruption loses at most one chunk
        st(end+1, :) = {sprintf('unequal_infer_%d', c), @() sim_unequal('infer', 1 + 60*c, 60, 99)};   %#ok<AGROW>
    end
    st(end+1, :) = {'power',    @() run_solvd_power('large')};
end

names = st(:, 1);
if ~isempty(o.only)
    keep = false(size(names));
    for k = 1:numel(o.only), keep = keep | strncmp(names, o.only{k}, numel(o.only{k})); end
    st = st(keep, :);
end
for k = 1:numel(o.skip), st = st(~strncmp(st(:, 1), o.skip{k}, numel(o.skip{k})), :); end

tim = struct('stage', {}, 'seconds', {}, 'status', {}, 'message', {});
T0 = tic;
for k = 1:size(st, 1)
    nm = st{k, 1};  marker = fullfile(donedir, [nm '.txt']);
    if exist(marker, 'file')
        fprintf('\n[%d/%d] %s: already finished (marker found), skipped\n', k, size(st, 1), nm);
        tim(end+1) = struct('stage', nm, 'seconds', NaN, 'status', "skipped", 'message', "");   %#ok<AGROW>
        continue
    end
    fprintf('\n[%d/%d] %s: start %s\n', k, size(st, 1), nm, datestr(now));
    t1 = tic;  status = 'ok';  msg = "";
    try
        st{k, 2}();
    catch ME
        status = 'FAILED';  msg = strrep(ME.message, newline, ' ');
        fprintf(2, '  stage %s failed: %s\n', nm, ME.message);
        for q = 1:min(4, numel(ME.stack))
            fprintf(2, '    in %s (line %d)\n', ME.stack(q).name, ME.stack(q).line);
        end
    end
    diary off;  diary(logfile);  diary on;       % the stages call archive_start/archive_stop, which switch the diary off
    sec = toc(t1);
    fprintf('[%d/%d] %s: %s in %.1f min (%.2f h); total so far %.1f min\n', k, size(st, 1), nm, status, sec/60, sec/3600, toc(T0)/60);
    if strcmp(status, 'ok')
        fid = fopen(marker, 'w');  fprintf(fid, '%s\n', datestr(now));  fclose(fid);
    end
    tim(end+1) = struct('stage', nm, 'seconds', sec, 'status', string(status), 'message', string(msg));   %#ok<AGROW>
    writetable(struct2table(tim, 'AsArray', true), fullfile(root, ['timing_' level '.csv']));
end

% ---------- summary tables of the stages that were run ----------
if exist(fullfile('archive', 'unequal'), 'dir') && ~isempty(dir(fullfile('archive', 'unequal', 'infer_*.mat')))
    try, summarize_unequal(fullfile('archive', 'unequal')); catch ME, fprintf(2, 'summarize_unequal failed: %s\n', ME.message); end
    diary off;  diary(logfile);  diary on;
end
fprintf('\n==== all stages finished: %.1f min (%.2f h) in total ====\n', toc(T0)/60, toc(T0)/3600);
disp(struct2table(tim, 'AsArray', true));

% ---------- collect aggregates only ----------
files = {};
pats = {fullfile(root, '*', '*summary*.csv'), fullfile(root, '*', '*.csv'), fullfile(root, '*.csv'), fullfile(root, '*.txt'), ...
        fullfile('archive', '*', '*summary*.csv'), fullfile('archive', '*', 'console_log.txt'), fullfile('archive', '*', '*.tex')};
for k = 1:numel(pats)
    d = dir(pats{k});
    for q = 1:numel(d), files{end+1} = fullfile(d(q).folder, d(q).name); end   %#ok<AGROW>
end
files = unique(files);
files = files(~contains(files, 'kenyaPengLiu') & ~endsWith(files, '.mat'));
if ~isempty(files)
    zipname = ['sim_all_summaries_' level '.zip'];
    zip(zipname, files);
    fprintf('Output: %s (%d files: summary tables and logs only)\n', zipname, numel(files));
end
diary off;
R = struct2table(tim, 'AsArray', true);
end
