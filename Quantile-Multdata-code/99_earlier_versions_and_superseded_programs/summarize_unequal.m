function T = summarize_unequal(A)
% Display and archive the results of sim_unequal('infer', ...) stored in folder A (default archive/unequal).
% For each tau and coefficient: true value, mean estimate, empirical SD over datasets (ESD), mean multiplier SE for the
% cluster and member-wise schemes, and Wald 95% coverage of the truth.
if nargin < 1, A = fullfile('archive', 'unequal'); end
f = dir(fullfile(A, 'infer_*.mat'));
assert(~isempty(f), 'no infer_*.mat files in %s', A);
TAUS = [0.25 0.50 0.70];  names = {'Intercept', 'D (cluster-level)', 'X (member-level)'};
E = []; SC = []; SM = [];
for i = 1:numel(f)
    s = load(fullfile(f(i).folder, f(i).name));
    E(:, :, i) = s.estT;  SC(:, :, i) = s.se_cluster;  SM(:, :, i) = s.se_margin;   %#ok<AGROW>
end
truth = [-sqrt(2) * erfcinv(2 * TAUS(:)) * 0.7, 0.5 * ones(3, 1), 0.3 * ones(3, 1)];
rows = {};
for t = 1:3
    for k = 1:3
        e = squeeze(E(t, k, :));  sc = squeeze(SC(t, k, :));  sm = squeeze(SM(t, k, :));
        rows(end+1, :) = {TAUS(t), names{k}, numel(e), truth(t, k), mean(e), std(e), mean(sc), mean(sm), ...
            mean(abs(e - truth(t, k)) <= 1.96 * sc), mean(abs(e - truth(t, k)) <= 1.96 * sm)};   %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'tau', 'coef', 'n_datasets', 'truth', 'mean_est', 'ESD', 'ASE_cluster', 'ASE_member', 'cov_cluster', 'cov_member'});
disp(T);  writetable(T, fullfile(A, 'unequal_infer_summary.csv'));  show_table(T, 'sim_unequal: inference summary');
end
