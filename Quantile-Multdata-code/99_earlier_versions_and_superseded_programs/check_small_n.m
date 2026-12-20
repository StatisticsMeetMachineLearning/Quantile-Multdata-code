function T = check_small_n(rdir)
% Diagnostic for the standard-deviation anomaly at n = 30 and 50 (J = 2, independent censoring, slope coefficient).
% Reads the replicate-level results robust\final\indep_n{30,50,100,200}_J2_c*.mat (simulated data only) and writes small_n_check.csv.
% Columns per n, scheme, tau: ESD (usual SD of the 200 slope estimates), robust SD (1.4826*MAD), IQR-based SD, the largest |error|,
% the share of replicates with |error| > 4 robust SD, mean and median estimated SE, and coverage with the mean SE.
% If ESD is much larger than the robust SD, a few extreme replicates inflate ESD, which explains the anomaly.
if nargin < 1, rdir = fullfile('robust', 'final'); end
rows = {};
for n = [30 50 100 200]
    f = dir(fullfile(rdir, sprintf('indep_n%d_J2_c*.mat', n)));
    if isempty(f), continue; end
    S = arrayfun(@(x) load(fullfile(x.folder, x.name)), f);
    beta = cat(3, S.beta);  idx = S(1).idx;  truth = 0.5;
    for sch = {'cluster', 'member'}
        sd = cat(3, S.(['sd_' sch{1}]));
        for j = 1:2
            b = squeeze(beta(idx(j), 2, :)) - truth;  se = squeeze(sd(idx(j), 2, :));
            rsd = 1.4826 * median(abs(b - median(b)));
            q = quantile(b, [0.25 0.75]);  isd = (q(2) - q(1)) / 1.349;
            rows(end+1, :) = {n, sch{1}, S(1).grid(idx(j)), numel(b), std(b), rsd, isd, max(abs(b)), mean(abs(b - median(b)) > 4*rsd), ...
                mean(se), median(se), mean(abs(b) <= 1.96 * se)};   %#ok<AGROW>
        end
    end
end
T = cell2table(rows, 'VariableNames', {'n', 'scheme', 'tau', 'nrep', 'ESD', 'robust_SD', 'IQR_SD', 'max_abs_error', 'share_beyond_4rSD', 'mean_SE', 'median_SE', 'coverage95'});
disp(T);  writetable(T, 'small_n_check.csv');
fprintf('Written small_n_check.csv (aggregates only). Send it back.\n');
end
