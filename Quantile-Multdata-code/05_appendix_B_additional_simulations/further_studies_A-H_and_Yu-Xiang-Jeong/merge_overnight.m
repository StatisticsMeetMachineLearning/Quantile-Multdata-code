function merge_overnight(archive2)
% Run on computer 1 after both computers have finished:  merge_overnight('archive_pc2')
% archive_pc2 = the folder 'archive' copied from computer 2.  Combines the chunk files of both computers, writes all csv files and results_for_claude.zip.
if nargin < 1, archive2 = 'archive_pc2'; end
d1 = {fullfile('archive', 'yxj_final')};  d2 = {fullfile('archive', 'extra4_final4')};
if exist(fullfile(archive2, 'yxj_final'), 'dir'), d1{end+1} = fullfile(archive2, 'yxj_final'); end
if exist(fullfile(archive2, 'extra4_final4'), 'dir'), d2{end+1} = fullfile(archive2, 'extra4_final4'); end
scens = {'indep', 'xpos', 'xneg', 'dbin', 'dw3', 'xw3', 'xw5'};
try
    T = summarize_yxj(d1, scens);  writetable(T, 'yxj_summary.csv');  disp(T);
catch ME
    fprintf('yxj merge failed: %s\n', ME.message);
end
try
    summarize_extra4(d2);
catch ME
    fprintf('extra4 merge failed: %s\n', ME.message);
end
collect_results();
end
