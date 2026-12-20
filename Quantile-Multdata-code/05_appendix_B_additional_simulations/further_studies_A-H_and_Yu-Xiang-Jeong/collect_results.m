function collect_results()
% Puts all result files (csv files, logs, test messages) into results_for_claude.zip.  Simulated data only.
files = {};
pats = {'extra4_*.csv', 'yxj_summary.csv', 'timing_extra4.csv', 'overnight_log.txt'};
for i = 1:numel(pats)
    d = dir(pats{i});  for j = 1:numel(d), files{end+1} = d(j).name; end %#ok<AGROW>
end
d = dir(fullfile('archive', '*', 'log_part*.txt'));
for j = 1:numel(d), files{end+1} = fullfile('archive', fileparts_last(d(j).folder), d(j).name); end %#ok<AGROW>
d = dir(fullfile('archive', '*', 'timing_extra4.csv'));
for j = 1:numel(d), files{end+1} = fullfile('archive', fileparts_last(d(j).folder), d(j).name); end %#ok<AGROW>
if exist('archive_tests', 'dir'), files{end+1} = 'archive_tests'; end
if isempty(files), disp('no result files found'); return; end
zip('results_for_claude.zip', files);
fprintf('Written results_for_claude.zip (%d items). Send this one file back.\n', numel(files));
end
function s = fileparts_last(p)
[~, s] = fileparts(p);
end
