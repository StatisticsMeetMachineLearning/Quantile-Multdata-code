function T = summarize_extra(files)
% Summarise sim_extra output (cell array of .mat names, or a pattern such as 'archive/x/*.mat').
% One row per config x coefficient x tau in {0.25,0.5}: bias (and its Monte Carlo SE), ESD, mean ASE and Wald coverage for
% the cluster multiplier (C), member-wise multiplier (M) and cluster bootstrap (BS); sup-t coverage over tau in [0.2,0.7];
% constant-effect test rejection rate; wald_reject_* = rejection rate of H0: coefficient = 0 by a Wald test with that SE
% (power when the true coefficient is non-zero, size when it is zero, e.g. the interaction in the SOLVD null scenario). Variance schemes that were not run give NaN.
if ischar(files) || isstring(files)
    d = dir(files);  files = fullfile({d.folder}, {d.name});
end
S3 = {'cluster', 'member', 'boot'};
rows = {};
for f = 1:numel(files)
    S = load(files{f});  [~, tag] = fileparts(files{f});
    for j = 1:numel(S.KC)
        k = S.KC(j);
        beta = squeeze(S.beta(:, k, :));
        for t = 1:numel(S.idx)
            i = S.idx(t);  tv = S.truth(i, k);  b = beta(i, :);  win = S.win;
            ase = nan(1, 3);  cov = nan(1, 3);  sup = nan(1, 3);  rej = nan(1, 3);  pw = nan(1, 3);
            for s = 1:3
                sd = squeeze(S.(['sd_' S3{s}])(i, k, :))';
                if all(isnan(sd)), continue; end
                ase(s) = mean(sd);  cov(s) = mean(abs(b - tv) <= 1.96 * sd);  pw(s) = mean(abs(b) > 1.96 * sd);   % Wald rejection of coef = 0 (power, or size if truth is 0)
                z = max(abs(beta(win, :) - S.truth(win, k)) ./ squeeze(S.(['sd_' S3{s}])(win, k, :)), [], 1);
                sup(s) = mean(z <= S.(['supt_' S3{s}])(:, j)');
                rej(s) = mean(squeeze(S.(['cst_' S3{s}])(j, 1, :)) > squeeze(S.(['cst_' S3{s}])(j, 2, :)));
            end
            rows(end+1, :) = {tag, S.n, S.step, k, S.REP(t), S.nrep, mean(S.cens), round(S.secs), ...
                mean(b) - tv, std(b)/sqrt(numel(b)), std(b), sqrt(mean((b - tv).^2)), ase(1), ase(2), ase(3), ...
                cov(1), cov(2), cov(3), sup(1), sup(2), sup(3), rej(1), rej(2), rej(3), pw(1), pw(2), pw(3)};
        end
    end
end
T = cell2table(rows, 'VariableNames', {'config', 'n', 'step', 'coef', 'tau', 'n_rep', 'censoring', 'secs', ...
    'bias', 'bias_mcse', 'ESD', 'RMSE', 'ASE_cluster', 'ASE_member', 'ASE_boot', ...
    'cov_cluster', 'cov_member', 'cov_boot', 'supt_cluster', 'supt_member', 'supt_boot', ...
    'reject_cluster', 'reject_member', 'reject_boot', 'wald_reject_cluster', 'wald_reject_member', 'wald_reject_boot'});
end
