function out = sim_compare(n, R, varargin)
% SIM_COMPARE  Proposed marginal quantile regression vs the usual marginal competitors for clustered failure times.
%   out = sim_compare(200, 200)                                 % all three scenarios, B = 100 resamples each
%   out = sim_compare(200, 200, 'scen', {'cross'}, 'seed', 3)   % one scenario (run scenarios in separate MATLAB sessions to parallelise)
%
% Clusters: n pairs of margins (size 2). D_i = cluster-level binary treatment (Bernoulli .5), X_il = member-level N(0,1) covariate,
% eps exchangeable N(0,1) with correlation rho (Gaussian copula), log C = c0 + 0.9*V, V exchangeable (corr .35); c0 calibrated to censoring `cens`.
% Scenarios (log T_il = 0.3*X_il + (0.7 + g*D_i)*eps_il + a*D_i):
%   null : a = 0,   g = 0     treatment has no effect at any quantile        -> rejection rate = SIZE
%   loc  : a = 0.5, g = 0     pure location shift, beta_D(tau) = 0.5         -> rejection rate = POWER
%   cross: a = 0,   g = 0.4   treatment changes the spread: beta_D(tau) = 0.4*norminv(tau), negative below the median, positive above;
%                             survival curves cross, so no single hazard ratio or acceleration factor describes the effect.
% Methods for the treatment effect (all use the stacked observed margins; variances are cluster-robust unless noted):
%   QR cluster / QR member : proposed estimator at tau = 0.25 and 0.50 with cluster multiplier / member-wise (independence) multiplier SEs
%   Cox naive              : marginal Cox model (coxphfit on stacked rows), model-based SE that ignores clustering
%   Cox cluster-boot       : same estimate, SE from a cluster bootstrap (Lin-Wei type robust inference)
%   AFT cluster-boot       : marginal Weibull AFT by weighted maximum likelihood (independence working model), cluster-bootstrap SE
% Reported per method: mean estimate, empirical SD, mean SE, rejection rate of H0 (|est/SE| > 1.96), and for QR the coverage of the true beta_D(tau).
% Cox and AFT estimate ONE number (log hazard ratio / log acceleration factor); their "truth" is not beta_D(tau), so coverage is not reported for them.
% Needs cqr_fit_path.m, Optimization Toolbox (linprog, fminunc) and Statistics Toolbox (coxphfit, norminv).
p = inputParser;
addParameter(p, 'scen', {'null', 'loc', 'cross'});  addParameter(p, 'Bq', 100);  addParameter(p, 'Bc', 100);
addParameter(p, 'rho', 0.6);  addParameter(p, 'cens', 0.35);  addParameter(p, 'step', 0.05);  addParameter(p, 'rep', [0.25 0.5]);
addParameter(p, 'seed', 7);  addParameter(p, 'outdir', 'compare_results');
parse(p, varargin{:});  o = p.Results;  if ischar(o.scen), o.scen = {o.scen}; end
if ~exist(o.outdir, 'dir'), mkdir(o.outdir); end
grid = round((0:o.step:max(o.rep))', 10);  G = numel(grid);
idx = arrayfun(@(t) find(abs(grid - t) < 1e-9, 1), o.rep);  nt = numel(idx);
allT = table();
for sc = 1:numel(o.scen)
    scen = o.scen{sc};
    switch scen
        case 'null',  a = 0;    g = 0;
        case 'loc',   a = 0.5;  g = 0;
        case 'cross', a = 0;    g = 0.4;
        otherwise, error('unknown scenario %s', scen);
    end
    c0 = calibrate(a, g, o.rho, o.cens);
    truth = a + g*(-sqrt(2)*erfcinv(2*o.rep(:)'));                       % 1 x nt, beta_D(tau)
    fprintf('\n=== scenario %s: n=%d, R=%d, c0=%.3f, truth beta_D(tau) = %s ===\n', scen, n, R, c0, mat2str(truth, 3));
    Q = nan(R, nt, 3);  QSE = nan(R, nt, 2);              % estimate; SE cluster, SE member
    CX = nan(R, 3);  AF = nan(R, 2);                      % Cox: est, naive SE, boot SE ; AFT: est, boot SE
    good = false(R, 1);  t0 = tic;
    for r = 1:R
        rng(o.seed*100000 + 1000*sc + r, 'twister');
        [Z, y, ev, cid] = gen(n, a, g, o.rho, c0);
        [e0, nok] = cqr_fit_path(Z, y, ev, ones(2*n, 1), grid);
        if nok < G, continue; end
        good(r) = true;  Q(r, :, 1) = e0(idx, 2)';
        rng(o.seed*100000 + 1000*sc + 50000 + r, 'twister');
        % --- proposed: cluster and member-wise multipliers
        for s = 1:2
            Rm = nan(o.Bq, nt);  nv = 0;
            for b = 1:o.Bq
                if s == 1, wc = -log(rand(n, 1));  w = wc(cid); else, w = -log(rand(2*n, 1)); end
                [e2, nk2] = cqr_fit_path(Z, y, ev, w, grid);
                if nk2 == G, nv = nv + 1;  Rm(nv, :) = e2(idx, 2)'; end
            end
            QSE(r, :, s) = std(Rm(1:nv, :), 0, 1);
        end
        % --- marginal Cox (stacked rows)
        t = exp(y);  Xc = Z(:, 2:3);
        try
            [bc, ~, ~, st] = coxphfit(Xc, t, 'Censoring', 1 - ev);
            bb = nan(o.Bc, 1);
            for b = 1:o.Bc
                cnt = accumarray(randi(n, n, 1), 1, [n 1]);  fr = cnt(cid);  kp = fr > 0;
                try, bq = coxphfit(Xc(kp, :), t(kp), 'Censoring', 1 - ev(kp), 'Frequency', fr(kp));  bb(b) = bq(1); catch, end
            end
            CX(r, :) = [bc(1), st.se(1), std(bb, 'omitnan')];
        catch
        end
        % --- marginal Weibull AFT by weighted ML
        try
            th0 = aft_fit(Z, y, ev, ones(2*n, 1), []);
            ab = nan(o.Bc, 1);
            for b = 1:o.Bc
                cnt = accumarray(randi(n, n, 1), 1, [n 1]);  fr = cnt(cid);
                tb = aft_fit(Z, y, ev, fr, th0);  ab(b) = tb(2);
            end
            AF(r, :) = [th0(2), std(ab, 'omitnan')];
        catch
        end
        if r == 1 || mod(r, max(1, round(R/20))) == 0 || r == R
            el = toc(t0);  fprintf('  rep %d/%d  elapsed %.1f min  remaining ~%.1f min\n', r, R, el/60, el/r*(R-r)/60);
        end
    end
    kp = find(good);  rows = {};
    for j = 1:nt
        e = Q(kp, j, 1);
        for s = 1:2
            se = QSE(kp, j, s);  nm = {'QR cluster', 'QR member'};
            rows(end+1, :) = {scen, sprintf('%s tau=%.2f', nm{s}, o.rep(j)), mean(e), std(e), mean(se), mean(abs(e./se) > 1.96), mean(abs(e - truth(j)) <= 1.96*se)}; %#ok<AGROW>
        end
    end
    ok = ~isnan(CX(kp, 1));
    rows(end+1, :) = {scen, 'Cox naive',        mean(CX(kp(ok), 1)), std(CX(kp(ok), 1)), mean(CX(kp(ok), 2)), mean(abs(CX(kp(ok), 1)./CX(kp(ok), 2)) > 1.96), NaN};
    rows(end+1, :) = {scen, 'Cox cluster-boot', mean(CX(kp(ok), 1)), std(CX(kp(ok), 1)), mean(CX(kp(ok), 3)), mean(abs(CX(kp(ok), 1)./CX(kp(ok), 3)) > 1.96), NaN};
    ok = ~isnan(AF(kp, 1));
    rows(end+1, :) = {scen, 'AFT cluster-boot', mean(AF(kp(ok), 1)), std(AF(kp(ok), 1)), mean(AF(kp(ok), 2)), mean(abs(AF(kp(ok), 1)./AF(kp(ok), 2)) > 1.96), NaN};
    T = cell2table(rows, 'VariableNames', {'scenario', 'method', 'mean_est', 'ESD', 'mean_SE', 'reject_rate', 'coverage_trueBeta'});
    T.n = repmat(n, height(T), 1);  T.nrep = repmat(numel(kp), height(T), 1);  T.censoring = repmat(o.cens, height(T), 1);
    disp(T);  allT = [allT; T]; %#ok<AGROW>
    save(fullfile(o.outdir, sprintf('compare_raw_%s_n%d.mat', scen, n)), 'Q', 'QSE', 'CX', 'AF', 'truth', 'o');
end
writetable(allT, fullfile(o.outdir, sprintf('compare_summary_n%d.csv', n)));
out.T = allT;
end

function [Z, y, ev, cid] = gen(n, a, g, rho, c0)
D = double(rand(n, 1) < 0.5);
z = randn(n, 1);  e = sqrt(rho)*z + sqrt(1 - rho)*randn(n, 2);          % exchangeable N(0,1) errors, correlation rho
X = randn(n, 2);
lt = 0.3*X + (0.7 + g*D) .* e + a*D;                                    % n x 2
v = sqrt(0.35)*randn(n, 1) + sqrt(0.65)*randn(n, 2);
lc = c0 + 0.9*v;
ev1 = lt <= lc;  y1 = min(lt, lc);
y = [y1(:, 1); y1(:, 2)];  ev = double([ev1(:, 1); ev1(:, 2)]);
Z = [ones(2*n, 1), [D; D], [X(:, 1); X(:, 2)]];
cid = [(1:n)'; (1:n)'];
end

function c0 = calibrate(a, g, rho, target)
n = 40000;  rng(99, 'twister');  st = rng;
f = @(c) cens_at(c, a, g, rho, n, st) - target;
c0 = fzero(f, [-4 6]);
end
function r = cens_at(c0, a, g, rho, n, st)
rng(st);  [~, ~, ev] = gen(n, a, g, rho, c0);  r = 1 - mean(ev);
end

function th = aft_fit(Z, y, ev, fr, start)
% Weibull AFT: log T = b0 + bD*D + bX*X + sigma*W, W standard smallest-extreme-value; frequency weights fr (bootstrap counts)
kp = fr > 0;  Zk = Z(kp, :);  yk = y(kp);  ek = ev(kp);  fk = fr(kp);
if isempty(start), start = [mean(yk); 0; 0; 0]; end
f = @(q) negll(q, Zk, yk, ek, fk);
if exist('fminunc', 'file') == 2 && license('test', 'Optimization_Toolbox')
    opts = optimoptions('fminunc', 'Display', 'off', 'Algorithm', 'quasi-newton');
    th = fminunc(f, start(:), opts);
else
    th = fminsearch(f, start(:), optimset('Display', 'off', 'TolX', 1e-8, 'TolFun', 1e-10, 'MaxFunEvals', 4000, 'MaxIter', 4000));
end
th = th(:);
end
function v = negll(q, Zk, yk, ek, fk)
s = exp(q(4));  zz = (yk - Zk*q(1:3))/s;
ll = ek .* (zz - exp(zz) - q(4)) + (1 - ek) .* (-exp(zz));
v = -sum(fk .* ll);
end
