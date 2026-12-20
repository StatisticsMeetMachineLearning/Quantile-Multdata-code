function sim_unequal(task, n, a, b, boot)
% Unequal cluster sizes (MATLAB port of sim_unequal.py).
%   sim_unequal('point', N, REPS)             point estimation at tau = 0.25, 0.50, 0.70, saves point_n<N>.mat
%   sim_unequal('infer', START, COUNT [, B])  multiplier inference (cluster vs member-wise), n = 200 clusters,
%                                             saves infer_<b>.mat for b = START..START+COUNT-1
% Design: cluster size s_i in {1,2,3,4} w.p. (0.49,0.34,0.12,0.05), A_il = I(l <= s_i);
%   D_i ~ Bernoulli(0.5) cluster-level; X_il ~ N(0,1) member-level, within-cluster correlation 0.5;
%   log T_il = 0.5 D_i + 0.3 X_il + 0.7 eps_il, eps exchangeable N(0,1), correlation 0.6;
%   log C_il = 0.85 + 0.15 D_i + 0.90 V_il, V exchangeable, correlation 0.35.
%   beta0(tau) = (0.7*norminv(tau), 0.5, 0.3).  Estimator: stacked rows of the observed members.
if nargin < 5, boot = 49; end
A = archive_start('unequal');          % persistent archive folder (so chunked 'infer' runs accumulate)
cleanupObj = onCleanup(@archive_stop);
TAUS = [0.25 0.50 0.70];
grid = unique(round([0:0.02:0.7, TAUS], 10))';
tidx = arrayfun(@(t) find(abs(grid - t) < 1e-9, 1), TAUS);
t0 = tic;
if strcmp(task, 'point')
    nn = n;  reps = a;  est = nan(reps, numel(TAUS), 3);  keep = false(reps, 1);  cens = nan(reps, 1);
    fprintf('point estimation: n = %d clusters, %d replicates\n', nn, reps);
    for r = 1:reps
        if r == 1 || mod(r, max(1, round(reps/20))) == 0 || r == reps
            fprintf('  rep %d/%d  elapsed %.1f s  remaining ~%.0f s\n', r, reps, toc(t0), toc(t0)/max(r-1,1)*(reps-r+1));
        end
        rng(mod(20261025 + 1000003*nn + 7919*r, 2^32 - 2), 'twister');
        d = generate(nn);
        [e, ok] = cqr_fit_path(d.z, d.y, d.ev, ones(numel(d.y), 1), grid);
        if ok == numel(grid), est(r, :, :) = reshape(e(tidx, :), 1, numel(TAUS), 3); keep(r) = true; cens(r) = 1 - mean(d.ev); end
    end
    est = est(keep, :, :);  fails = reps - sum(keep);  cens = mean(cens(keep));
    save(fullfile(A, sprintf('point_n%d.mat', nn)), 'est', 'cens', 'fails');
    fprintf('n=%d reps=%d fails=%d censoring=%.3f  %.0fs\n', nn, reps, fails, cens, toc(t0));
    names = {'Intercept', 'D', 'X'};  truthv = @(t) [0.7 * (-sqrt(2) * erfcinv(2 * t)), 0.5, 0.3];
    rows = {};
    for t = 1:numel(TAUS)
        tv = truthv(TAUS(t));
        for k = 1:3
            e = est(:, t, k);  rows(end+1, :) = {TAUS(t), names{k}, size(est, 1), tv(k), mean(e), mean(e) - tv(k), std(e)};   %#ok<AGROW>
        end
    end
    Tp = cell2table(rows, 'VariableNames', {'tau', 'coef', 'n_rep', 'truth', 'mean_est', 'bias', 'MC_SD'});
    disp(Tp);  show_table(Tp, 'sim_unequal: point estimation');  writetable(Tp, fullfile(A, sprintf('unequal_point_n%d_summary.csv', nn)));
else
    start = n;  count = a;  nn = 200;  if nargin >= 4, boot = b; end
    fprintf('inference: %d datasets, %d multiplier draws per scheme\n', count, boot);
    for bb = start:start + count - 1
        k0 = bb - start;
        if k0 > 0, fprintf('  dataset %d/%d  elapsed %.1f s  remaining ~%.0f s\n', k0, count, toc(t0), toc(t0)/k0*(count-k0)); end
        rng(mod(20261026 + 1000003*nn + 7919*bb, 2^32 - 2), 'twister');
        d = generate(nn);  m = numel(d.y);
        [est, ok] = cqr_fit_path(d.z, d.y, d.ev, ones(m, 1), grid);
        if ok < numel(grid), continue; end
        estT = est(tidx, :);  Rc = nan(boot, numel(TAUS), 3);  Rm = Rc;  nc = 0;  nm = 0;
        for k = 1:boot
            wc = -log(rand(nn, 1));  wc = wc(d.cl);
            wm = -log(rand(m, 1));
            [e1, o1] = cqr_fit_path(d.z, d.y, d.ev, wc, grid);
            if o1 == numel(grid), nc = nc + 1; Rc(nc, :, :) = reshape(e1(tidx, :), 1, numel(TAUS), 3); end
            [e2, o2] = cqr_fit_path(d.z, d.y, d.ev, wm, grid);
            if o2 == numel(grid), nm = nm + 1; Rm(nm, :, :) = reshape(e2(tidx, :), 1, numel(TAUS), 3); end
        end
        se_cluster = reshape(std(Rc(1:nc, :, :), 0, 1), numel(TAUS), 3);
        se_margin  = reshape(std(Rm(1:nm, :, :), 0, 1), numel(TAUS), 3);
        save(fullfile(A, sprintf('infer_%04d.mat', bb)), 'estT', 'se_cluster', 'se_margin');
    end
    fprintf('infer reps %d..%d done %.0fs\n', start, start + count - 1, toc(t0));
    summarize_unequal(A);
end
end

function d = generate(n)
J = 4;
sizes = 1 + sum(rand(n, 1) > cumsum([0.49 0.34 0.12 0.05]), 2);      % P(1..4) = .49,.34,.12,.05
sizes = min(sizes, 4);
present = (1:J) <= sizes;                                             % n x J, A_il
D = double(rand(n, 1) < 0.5);
X = exch(n, 0.5, J);
logt = 0.5 * D + 0.3 * X + 0.7 * exch(n, 0.6, J);
logc = 0.85 + 0.15 * D + 0.9 * exch(n, 0.35, J);
y = min(logt, logc);  ev = double(logt <= logc);
cl = repmat((1:n)', 1, J);
Dm = repmat(D, 1, J);
% row-major stacking (cluster by cluster, members in order) so that rows match the Python layout
Zfull = [ones(n*J, 1), reshape(Dm.', [], 1), reshape(X.', [], 1)];
keep = reshape(present.', [], 1);
d.z = Zfull(keep, :);
d.y = reshape(y.', [], 1);   d.y = d.y(keep);
d.ev = reshape(ev.', [], 1); d.ev = d.ev(keep);
d.cl = reshape(cl.', [], 1); d.cl = d.cl(keep);
d.size = sizes;
end

function e = exch(n, rho, J)
e = sqrt(rho) * randn(n, 1) + sqrt(1 - rho) * randn(n, J);
end
