function T = summarize_suite(files)
% Summarise sim_suite output files (cell array of .mat names, or a folder pattern such as 'results/*.mat').
% One row per config x coefficient x tau in {0.25,0.5}: bias, ESD, mean ASE (cluster / member-wise), Wald coverage;
% sup-t band coverage over tau in [0.2,0.7]; rejection rate of the constant-effect test (nominal 5% under null).
if ischar(files) || isstring(files)
    d = dir(files);  files = fullfile({d.folder}, {d.name});
end
rows = {};
for f = 1:numel(files)
    S = load(files{f});  [~, tag] = fileparts(files{f});
    for j = 1:numel(S.KC)
        k = S.KC(j);
        beta = squeeze(S.beta(:, k, :));                      % G x nrep
        for t = 1:numel(S.idx)
            i = S.idx(t);  tv = S.truth(i, k);  b = beta(i, :);
            sc = squeeze(S.sd_cluster(i, k, :))';  sm = squeeze(S.sd_member(i, k, :))';
            win = S.win;
            zc = max(abs(beta(win, :) - S.truth(win, k)) ./ squeeze(S.sd_cluster(win, k, :)), [], 1);
            zm = max(abs(beta(win, :) - S.truth(win, k)) ./ squeeze(S.sd_member(win, k, :)), [], 1);
            rows(end+1, :) = {tag, k, S.REP(t), S.nrep, mean(S.cens), round(S.secs), ...
                mean(b) - tv, std(b), mean(sc), mean(sm), mean(abs(b - tv) <= 1.96 * sc), mean(abs(b - tv) <= 1.96 * sm), ...
                mean(zc <= S.supt_cluster(:, j)'), mean(zm <= S.supt_member(:, j)'), ...
                mean(squeeze(S.cst_cluster(j, 1, :)) > squeeze(S.cst_cluster(j, 2, :))), ...
                mean(squeeze(S.cst_member(j, 1, :)) > squeeze(S.cst_member(j, 2, :)))};
        end
    end
end
T = cell2table(rows, 'VariableNames', {'config', 'coef', 'tau', 'n_rep', 'censoring', 'secs', 'bias', 'ESD', ...
    'ASE_cluster', 'ASE_member', 'cov_cluster', 'cov_member', 'supt_cov_cluster', 'supt_cov_member', ...
    'const_reject_cluster', 'const_reject_member'});
end
