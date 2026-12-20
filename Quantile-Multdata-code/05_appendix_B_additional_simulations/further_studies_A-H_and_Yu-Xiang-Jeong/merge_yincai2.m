function merge_yincai2(varargin)
% merge_yincai2('archive\yincai_final2', 'archive\yincai_final2_pc2')  : combine the chunk folders of the two computers
scens = {'dbin', 'dw3', 'xw3', 'xw5'};
T = summarize_yincai2(varargin, scens);
writetable(T, 'yincai2_summary.csv');  disp(T);
fprintf('Written yincai2_summary.csv (simulated data only). Send it back.\n');
end
