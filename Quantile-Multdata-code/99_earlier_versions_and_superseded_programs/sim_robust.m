function out = sim_robust(scen, n, J, R, B, seed, outfile)
% Robustness experiments for the clustered censored quantile estimator (cluster multiplier vs member-wise multiplier).
%   scen  censoring mechanism (the failure times are always the same):
%         'indep'   censoring independent of everything (baseline, as in the main simulations)
%         'covdep'  censoring depends on the covariate (still independent of T given X: the method is valid)
%         'common'  censoring partly shared within a cluster (marginally non-informative: the method is valid)
%         'info3'   informative censoring, corr(log C, error of log T) = 0.3  (assumption violated)
%         'info6'   informative censoring, corr = 0.6                           (assumption violated)
%   n clusters, J members per cluster, R replicates, B multiplier draws per scheme, seed, outfile (.mat).
% Design: log T_ij = 0.5 X_ij + 0.7 e_ij, rho_y = 0.9 (errors), rho_x = 1 (covariate shared in the cluster), 30% censoring.
% True slope = 0.5 at every tau, so the effect is constant and the constant-effect test should have size 0.05.
% Output: bias, empirical SD, mean SE, 95% coverage, simultaneous (sup-t) coverage, constant-effect rejection rate.
ry = 0.9;  rx = 1;  step = 0.05;  tauMax = 0.7;  REP = [0.25 0.50];  winLo = 0.2;
grid = round((0:step:tauMax)', 10);  G = numel(grid);
idx = arrayfun(@(t) find(abs(grid - t) < 1e-9, 1), REP);
win = find(grid >= winLo - 1e-9);
sid = find(strcmp(scen, {'indep', 'covdep', 'common', 'info3', 'info6'}));  assert(~isempty(sid), 'unknown scenario');
seedD = mod(20261213 + 100000 * sid + 1000 * J + n + 7 * seed, 2^31 - 2000000);  seedW = seedD + 1000003;
genf = @(nn, c0) gen(nn, J, ry, rx, c0, scen);
c0 = calibrate(genf, 0.30, J);
fprintf('%s n=%d J=%d: %d replicates, %d draws x 2 schemes, c0=%.3f\n', scen, n, J, R, B, c0);
res = cell(R, 1);  t0 = tic;
for r = 1:R
    rng(seedD + r, 'twister');  [Z, y, ev] = genf(n, c0);
    rng(seedW + r, 'twister');
    res{r} = one_rep(Z, y, ev, n, J, B, grid, win);
    if r == 1 || mod(r, max(1, round(R/10))) == 0 || r == R
        el = toc(t0);  fprintf('  rep %d/%d  elapsed %.1f s  remaining ~%.0f s\n', r, R, el, el/r*(R - r));
    end
end
res = res(~cellfun(@isempty, res));  res = [res{:}];
out.scen = scen;  out.n = n;  out.J = J;  out.B = B;  out.grid = grid;  out.idx = idx;  out.win = win;  out.c0 = c0;
out.nrep = numel(res);  out.secs = toc(t0);
out.beta = cat(3, res.beta);                                   % G x p x nrep
for s = {'cluster', 'member'}
    out.(['sd_' s{1}]) = cat(3, res.(['sd_' s{1}]));
    out.(['supt_' s{1}]) = [res.(['supt_' s{1}])];
    out.(['cst_' s{1}]) = cat(1, res.(['cst_' s{1}]));         % nrep x 2 (statistic, critical value)
end
out.cens = [res.cens];
if nargin >= 7 && ~isempty(outfile), save(outfile, '-struct', 'out'); end
end

function r = one_rep(Z, y, ev, n, J, B, grid, win)
G = numel(grid);  p = size(Z, 2);
[est, ok] = cqr_fit_path(Z, y, ev, ones(size(Z, 1), 1), grid);
if ok < G, r = []; return; end
r.beta = est;  r.cens = 1 - mean(ev);
for s = 1:2
    Rm = nan(B, G, p);  nv = 0;
    for b = 1:B
        if s == 1, w = repelem(-log(rand(n, 1)), J);           % one weight per cluster (rows are cluster-major)
        else,      w = -log(rand(size(Z, 1), 1));              % one weight per member
        end
        [e2, ok2] = cqr_fit_path(Z, y, ev, w, grid);
        if ok2 == G, nv = nv + 1; Rm(nv, :, :) = reshape(e2, 1, G, p); end
    end
    Rm = Rm(1:nv, :, :);
    sd = reshape(std(Rm, 0, 1), G, p);
    Rk = reshape(Rm(:, win, 2), nv, numel(win));
    dev = (Rk - est(win, 2)') ./ sd(win, 2)';
    supt = qtl(max(abs(dev), [], 2), 0.95);
    ek = est(win, 2)';  stat = max(abs(ek - mean(ek)));
    Rc = Rk - mean(Rk, 2);  crit = qtl(max(abs(Rc - (ek - mean(ek))), [], 2), 0.95);
    nm = {'cluster', 'member'};
    r.(['sd_' nm{s}]) = sd;  r.(['supt_' nm{s}]) = supt;  r.(['cst_' nm{s}]) = [stat, crit];
end
end

function q = qtl(x, p)
x = sort(x(:));  pos = (numel(x) - 1) * p + 1;  lo = floor(pos);  hi = ceil(pos);
q = x(lo) + (pos - lo) * (x(hi) - x(lo));
end

function c0 = calibrate(genf, target, J)
N = max(5000, round(200000 / J));
c0 = fzero(@(c) cr(genf, c, N) - target, [-4 8]);
end
function v = cr(genf, c, N)
s = rng;  rng(1);  [~, ~, ev] = genf(N, c);  rng(s);  v = 1 - mean(ev);
end

function [Z, y, ev] = gen(n, J, ry, rx, c0, scen)
X = sqrt(rx) * randn(n, 1) + sqrt(1 - rx) * randn(n, J);      % rx = 1: the covariate is shared within the cluster
e = sqrt(ry) * randn(n, 1) + sqrt(1 - ry) * randn(n, J);
lt = 0.5 * X + 0.7 * e;
switch scen
    case 'indep',  lc = c0 + randn(n, J);
    case 'covdep', lc = c0 + 0.5 * X + randn(n, J);
    case 'common', lc = c0 + sqrt(0.5) * randn(n, 1) + sqrt(0.5) * randn(n, J);
    case 'info3',  lc = c0 + 0.3 * e + sqrt(1 - 0.09) * randn(n, J);
    case 'info6',  lc = c0 + 0.6 * e + sqrt(1 - 0.36) * randn(n, J);
end
T = exp(lt);  C = exp(lc);
ev = reshape(double(T <= C).', [], 1);  y = reshape(log(min(T, C)).', [], 1);
Z = [ones(n * J, 1), reshape(X.', [], 1)];                    % cluster-major: cluster 1 members 1..J, cluster 2, ...
end
