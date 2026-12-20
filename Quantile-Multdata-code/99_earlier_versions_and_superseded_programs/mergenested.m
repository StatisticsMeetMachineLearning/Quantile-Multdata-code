function T = mergenested
% Merges the chunk files of nested_chunks (3 chunks per setting) into one result per setting and writes nested_grid_summary.csv.
here = fileparts(mfilename('fullpath'));
cd(here);  addpath(here);
d = fullfile(here, 'nested_chunks');
f = dir(fullfile(d, 'nested_rho*_s10*.mat'));
tags = unique(regexprep({f.name}, '_s\d+\.mat$', ''));
mf = {};
for i = 1:numel(tags)
    g = dir(fullfile(d, [tags{i} '_s10*.mat']));
    S = load(fullfile(d, g(1).name));
    for j = 2:numel(g)
        U = load(fullfile(d, g(j).name));
        S.beta = cat(3, S.beta, U.beta);
        S.sd_cluster = cat(3, S.sd_cluster, U.sd_cluster);  S.sd_member = cat(3, S.sd_member, U.sd_member);
        S.supt_cluster = cat(1, S.supt_cluster, U.supt_cluster);  S.supt_member = cat(1, S.supt_member, U.supt_member);
        S.cst_cluster = cat(3, S.cst_cluster, U.cst_cluster);  S.cst_member = cat(3, S.cst_member, U.cst_member);
        S.cens = [S.cens, U.cens];  S.nrep = S.nrep + U.nrep;  S.secs = S.secs + U.secs;
    end
    fn = fullfile(d, [tags{i} '_merged.mat']);
    save(fn, '-struct', 'S');  mf{end+1} = fn;
    fprintf('%s: %d samples from %d chunks\n', tags{i}, S.nrep, numel(g));
end
T = summarize_suite(mf);
writetable(T, fullfile(d, 'nested_grid_summary.csv'));  disp(T);
end
