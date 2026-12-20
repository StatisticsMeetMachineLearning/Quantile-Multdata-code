function out = sim_frailty(n, R, varargin)
% SIM_FRAILTY  Non-copula dependence and unequal cluster sizes for the clustered censored quantile estimator.
%   out = sim_frailty(200, 300)                         % theta = 1 (Kendall tau = 1/3), unequal sizes, B = 200 multiplier draws
%   out = sim_frailty(200, 300, 'theta', 2, 'sizes', 'two')
%
% Data-generating model (shared gamma frailty, Weibull baseline; NOT a Gaussian copula):
%   cluster i has size s_i (unequal: 1,2,3,4 w.p. .49,.34,.12,.05; or 'two': always 2),
%   D_i ~ Bernoulli(.5) at cluster level, X_il ~ N(0,1) at member level, U_i ~ Gamma(mean 1, variance theta),
%   T_il = lambda * ( E_il / (U_i * exp(b_D*D_i + b_X*X_il)) )^(1/k),  E_il ~ Exp(1),  lambda = 1, k = 1.5,  b_D = -0.6, b_X = 0.4.
%   Marginally  S(t|x) = (1 + theta*(t/lambda)^k*exp(b'x))^(-1/theta), so the marginal tau-quantile of log T is EXACTLY linear in x:
%       Q_tau(log T | D,X) = log(lambda) + (1/k)*log( ((1-tau)^(-theta) - 1)/theta ) - (b_D*D + b_X*X)/k .
%   Censoring: log C_il = c0 + 0.9*V_il, V_il = sqrt(.35)*a_i + sqrt(.65)*e_il (cluster-correlated), c0 calibrated to the target rate.
% Estimator: stacked rows of observed members, one weight per cluster ('cluster' multiplier), one independent weight per
% row ('member' multiplier, ignores dependence), optional cluster bootstrap. Needs cqr_fit_path.m (linprog).
% Output: out.T (table) and <outdir>/frailty_summary.csv, plus the raw replicates in <outdir>/frailty_raw.mat.
p = inputParser;
addParameter(p, 'theta', 1);  addParameter(p, 'sizes', 'unequal');  addParameter(p, 'B', 200);  addParameter(p, 'Bboot', 100);
addParameter(p, 'cens', 0.30);  addParameter(p, 'step', 0.05);  addParameter(p, 'taumax', 0.5);  addParameter(p, 'rep', [0.25 0.5]);
addParameter(p, 'seed', 11);  addParameter(p, 'outdir', 'frailty_results');
parse(p, varargin{:});  o = p.Results;
if ~exist(o.outdir, 'dir'), mkdir(o.outdir); end
th = o.theta;  k = 1.5;  bD = -0.6;  bX = 0.4;
grid = round((0:o.step:o.taumax)', 10);  G = numel(grid);
idx = arrayfun(@(t) find(abs(grid - t) < 1e-9, 1), o.rep);
c0 = calibrate(th, o.sizes, o.cens, k, bD, bX);
fprintf('sim_frailty: n=%d clusters, R=%d, theta=%g (Kendall tau %.2f), sizes=%s, c0=%.3f, B=%d, Bboot=%d\n', ...
    n, R, th, th/(th+2), o.sizes, c0, o.B, o.Bboot);
truth = zeros(numel(idx), 3);        % intercept, D, X
for j = 1:numel(idx)
    tau = o.rep(j);
    truth(j, :) = [(1/k)*log(((1-tau)^(-th) - 1)/th), -bD/k, -bX/k];
end
S = {'cluster', 'member', 'boot'};  nd = [o.B, o.B, o.Bboot];
est = nan(R, numel(idx), 3);  sd = nan(R, numel(idx), 3, 3);  cens = nan(R, 1);  ok = false(R, 1);  t0 = tic;
for r = 1:R
    rng(o.seed*100000 + r, 'twister');
    [Z, y, ev, cid, ns] = gen(n, th, o.sizes, c0, k, bD, bX);
    [e0, nok] = cqr_fit_path(Z, y, ev, ones(size(Z, 1), 1), grid);
    if nok < G, continue; end
    ok(r) = true;  cens(r) = 1 - mean(ev);
    est(r, :, :) = reshape(e0(idx, :), 1, numel(idx), 3);
    rng(o.seed*100000 + 50000 + r, 'twister');
    for s = 1:3
        if nd(s) < 2, continue; end
        Rm = nan(nd(s), numel(idx), 3);  nv = 0;
        for b = 1:nd(s)
            switch s
                case 1, w = -log(rand(n, 1));  w = w(cid);
                case 2, w = -log(rand(size(Z, 1), 1));
                case 3, w = accumarray(randi(n, n, 1), 1, [n 1]);  w = w(cid);
            end
            [e2, nk2] = cqr_fit_path(Z, y, ev, w, grid);
            if nk2 == G, nv = nv + 1;  Rm(nv, :, :) = reshape(e2(idx, :), 1, numel(idx), 3); end
        end
        sd(r, :, :, s) = reshape(std(Rm(1:nv, :, :), 0, 1), 1, numel(idx), 3);
    end
    if r == 1 || mod(r, max(1, round(R/20))) == 0 || r == R
        el = toc(t0);  fprintf('  rep %d/%d  elapsed %.1f min  remaining ~%.1f min\n', r, R, el/60, el/r*(R-r)/60);
    end
end
keep = find(ok);  fprintf('complete paths: %d of %d replicates\n', numel(keep), R);
names = {'intercept', 'treatment_D', 'covariate_X'};
rows = {};
for j = 1:numel(idx)
    for c = 1:3
        e = est(keep, j, c);  esd = std(e);
        for s = 1:3
            if nd(s) < 2, continue; end
            se = sd(keep, j, c, s);
            cover = mean(abs(e - truth(j, c)) <= 1.96*se);
            rows(end+1, :) = {o.rep(j), names{c}, S{s}, truth(j, c), mean(e) - truth(j, c), esd, mean(se), mean(se)/esd, cover}; %#ok<AGROW>
        end
    end
end
T = cell2table(rows, 'VariableNames', {'tau', 'coef', 'scheme', 'truth', 'bias', 'ESD', 'meanSE', 'SE_over_ESD', 'coverage95'});
T.n = repmat(n, height(T), 1);  T.theta = repmat(th, height(T), 1);  T.sizes = repmat(string(o.sizes), height(T), 1);
T.censoring = repmat(mean(cens(keep)), height(T), 1);  T.nrep = repmat(numel(keep), height(T), 1);
writetable(T, fullfile(o.outdir, sprintf('frailty_summary_n%d_th%g_%s.csv', n, th, o.sizes)));
save(fullfile(o.outdir, sprintf('frailty_raw_n%d_th%g_%s.mat', n, th, o.sizes)), 'est', 'sd', 'truth', 'o', 'cens', 'ok');
disp(T);  out.T = T;  out.truth = truth;  out.est = est;  out.sd = sd;
end

function [Z, y, ev, cid, ns] = gen(n, th, sizes, c0, k, bD, bX)
if strcmp(sizes, 'two'), ns = 2*ones(n, 1); else, ns = 1 + sum(rand(n, 1) > [0.49 0.83 0.95], 2); end
cid = repelem((1:n)', ns);  m = numel(cid);
D = double(rand(n, 1) < 0.5);  U = rgam(1/th, n) * th;  a = randn(n, 1);
Dm = D(cid);  Xm = randn(m, 1);  E = -log(rand(m, 1));
T = (E ./ (U(cid) .* exp(bD*Dm + bX*Xm))).^(1/k);
C = exp(c0 + 0.9*(sqrt(0.35)*a(cid) + sqrt(0.65)*randn(m, 1)));
ev = double(T <= C);  y = log(min(T, C));  Z = [ones(m, 1), Dm, Xm];
end

function c0 = calibrate(th, sizes, target, k, bD, bX)
rng(99, 'twister');  n = 40000;
st = rng;
f = @(c) cens_at(c, th, sizes, k, bD, bX, n, st) - target;
c0 = fzero(f, [-4 8]);
end

function r = cens_at(c0, th, sizes, k, bD, bX, n, st)
rng(st);  [~, ~, ev] = gen(n, th, sizes, c0, k, bD, bX);  r = 1 - mean(ev);
end

function g = rgam(a, n)
% Gamma(shape a, scale 1) by Marsaglia-Tsang (no toolbox needed); valid for any a > 0
if a < 1, g = rgam(a + 1, n) .* rand(n, 1).^(1/a); return; end
d = a - 1/3;  c = 1/sqrt(9*d);  g = zeros(n, 1);  todo = true(n, 1);
while any(todo)
    m = nnz(todo);  x = randn(m, 1);  v = (1 + c*x).^3;  u = rand(m, 1);
    acc = (v > 0) & (log(u) < 0.5*x.^2 + d - d*v + d*log(max(v, realmin)));
    idx = find(todo);  g(idx(acc)) = d*v(acc);  todo(idx(acc)) = false;
end
end
