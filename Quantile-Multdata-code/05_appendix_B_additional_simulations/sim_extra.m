function out = sim_extra(mode, A, B, n, R, Bmult, Bboot, seed, step, outdir)
% Extra Monte Carlo checks for the clustered multivariate censored quantile estimator.
% Same generators/truths as sim_suite, plus (i) a cluster (household) bootstrap as a third variance estimator,
% (ii) a user-chosen tau-grid step, (iii) point-estimation-only runs (Bmult = 0).
%
%   out = sim_extra(mode, A, B, n, R, Bmult, Bboot, seed [, step [, outdir]])
%
%   mode, A, B : as in sim_suite ('grid' A=rho_eps B=rho_w;  'nested' A=rho, B=censoring rate;  also 'het','disc')
%                'nested_solvd' A=rho (copula correlation of death and non-fatal event), B=1 (published effects) or 0 (null: the
%                non-fatal event has the same treatment effect as death, so the interaction is zero); see gen_solvd below
%   n          clusters per sample, R Monte Carlo samples
%   Bmult      multiplier draws for the 'cluster' and 'member' schemes (0 = skip both, point estimates only)
%   Bboot      cluster-bootstrap resamples (0 = skip). A resample is implemented as integer cluster weights
%              (multinomial counts), which is identical to resampling whole clusters with replacement.
%   seed       integer; replicate r uses its own data seed, so runs that differ only in step, Bmult or Bboot
%              are computed on the SAME simulated data sets (the resampling weights use a separate seed).
%   step       tau-grid step (default 0.05); grid is 0:step:0.7
%   outdir     optional; if omitted a new folder archive/<tag>_s<seed>_<timestamp> is created.
if nargin < 9 || isempty(step), step = 0.05; end
unit = 0.25;
modeId = find(strcmp(mode, {'grid', 'het', 'disc', 'nested', 'nested_solvd'}));
tauMax = 0.7;  REP = [0.25 0.50];  winLo = 0.2;  winHi = 0.7;
if modeId == 5, tauMax = 0.30;  REP = [0.10 0.25];  winLo = 0.10;  winHi = 0.30; end   % SOLVD: ~40% of patients die, so tau must stay below that
grid = round((0:step:tauMax)', 10);
idx  = arrayfun(@(t) find(abs(grid - t) < 1e-9, 1), REP);
win  = find(grid >= winLo - 1e-9 & grid <= winHi + 1e-9);
seedD = mod(20261208 + 1e5*modeId + 1e3*round(A*100) + 10*round(B*100) + n + 7*seed, 2^31 - 2000000);   % data seed
seedW = seedD + 1000003;                                                                              % weights seed

switch mode
    case {'grid', 'het', 'disc'}
        het = strcmp(mode, 'het');  un = 0;  if strcmp(mode, 'disc'), un = unit; end
        genf = @(nn, c0) gen_grid(nn, A, B, c0, het, un);
        c0 = calibrate(genf, 0.30);
        KC = 2;  tag = sprintf('%s_ry%g_rx%g_n%d_st%g', mode, A, B, n, step);  interleaved = true;
        if strcmp(mode, 'disc'), truth = truth_disc(grid, A, B, unit); else, truth = truth_grid(grid, het); end
    case 'nested'
        genf = @(nn, c0) gen_nested(nn, A, c0);
        c0 = calibrate(genf, B);
        KC = [2 4];  tag = sprintf('nested_rho%g_c%g_n%d_st%g', A, B, n, step);  interleaved = false;
        truth = truth_nested(grid, A);
    case 'nested_solvd'
        P = calibrate_solvd(A, B);
        genf = @(nn, c0) gen_solvd(nn, A, P);  c0 = NaN;
        KC = [2 4];  tag = sprintf('solvd_rho%g_%s_n%d_st%g', A, ternary(B == 1, 'alt', 'null'), n, step);  interleaved = false;
        truth = truth_solvd(grid, A, P);
    otherwise
        error('unknown mode');
end

if Bmult < 2 && Bboot < 2, tag = [tag '_pt']; end          % point-estimate-only runs get their own file name
own = (nargin < 10);
if own, outdir = archive_start(sprintf('%s_s%d', tag, seed), true); end
G = numel(grid);  res = cell(R, 1);  t0 = tic;
fprintf('%s: %d replicates, %d multiplier draws x 2 schemes, %d bootstrap resamples (n = %d clusters, step %g)\n', ...
    tag, R, Bmult, Bboot, n, step);
showEvery = max(1, round(R / 20));
for r = 1:R
    rng(seedD + r, 'twister');  [Z, y, ev] = genf(n, c0);          % data: independent of step, Bmult, Bboot
    rng(seedW + r, 'twister');
    res{r} = one_rep(Z, y, ev, n, Bmult, Bboot, KC, grid, win, interleaved);
    el = toc(t0);
    if r == 1 || mod(r, showEvery) == 0 || r == R
        fprintf('  rep %d/%d (%.0f%%)  elapsed %.1f s  per rep %.1f s  remaining ~%.0f s\n', r, R, 100*r/R, el, el/r, el/r*(R-r));
    end
end
res = res(~cellfun(@isempty, res));  res = [res{:}];
out.mode = mode;  out.A = A;  out.B = B;  out.n = n;  out.c0 = c0;  out.secs = toc(t0);  out.step = step;
out.Bmult = Bmult;  out.Bboot = Bboot;
out.KC = KC;  out.idx = idx;  out.win = win;  out.grid = grid;  out.truth = truth;  out.REP = REP;
out.nrep = numel(res);
out.beta = cat(3, res.beta);                 %#ok<*AGROW> (G x p x nrep)
S = {'cluster', 'member', 'boot'};
for s = 1:3
    out.(['sd_' S{s}])   = cat(3, res.(['sd_' S{s}]));
    out.(['supt_' S{s}]) = cat(1, res.(['supt_' S{s}]));
    out.(['cst_' S{s}])  = cat(3, res.(['cst_' S{s}]));
end
out.cens = [res.cens];
fn = fullfile(outdir, sprintf('%s_s%d.mat', tag, seed));
save(fn, '-struct', 'out');
fprintf('%s done: %d of %d replicates kept, total %.1f s\n', tag, out.nrep, R, out.secs);
Tsum = summarize_extra({fn});  disp(Tsum);  show_table(Tsum, tag);
writetable(Tsum, fullfile(outdir, sprintf('%s_s%d_summary.csv', tag, seed)));
if own, archive_stop; end
end

% ------------------------------------------------------------------------------------------
function r = one_rep(Z, y, ev, n, Bm, Bb, KC, grid, win, interleaved)
G = numel(grid);  p = size(Z, 2);  nKC = numel(KC);
[est, ok] = cqr_fit_path(Z, y, ev, ones(size(Z, 1), 1), grid);
if ok < G, r = []; return; end
r.beta = est;  r.cens = 1 - mean(ev);
names = {'cluster', 'member', 'boot'};
nd = [Bm, Bm, Bb];
for s = 1:3
    r.(['sd_' names{s}]) = nan(G, p);  r.(['supt_' names{s}]) = nan(1, nKC);  r.(['cst_' names{s}]) = nan(nKC, 2);
    if nd(s) < 2, continue; end
    Rm = nan(nd(s), G, p);  nv = 0;
    for b = 1:nd(s)
        switch s
            case 1, wc = -log(rand(n, 1));
            case 2, wc = [];
            case 3, wc = accumarray(randi(n, n, 1), 1, [n 1]);      % cluster bootstrap counts
        end
        if s == 2
            w = -log(rand(size(Z, 1), 1));                          % one independent weight per row
        elseif interleaved
            w = repelem(wc, 2);
        else
            w = [wc; wc];
        end
        [e2, ok2] = cqr_fit_path(Z, y, ev, w, grid);
        if ok2 == G, nv = nv + 1; Rm(nv, :, :) = reshape(e2, 1, G, p); end
    end
    Rm = Rm(1:nv, :, :);
    sd = reshape(std(Rm, 0, 1), G, p);
    supt = zeros(1, nKC);  cst = zeros(nKC, 2);
    for j = 1:nKC
        k = KC(j);
        Rk = reshape(Rm(:, win, k), nv, numel(win));
        dev = (Rk - est(win, k)') ./ sd(win, k)';
        supt(j) = qtl(max(abs(dev), [], 2), 0.95);
        ek = est(win, k)';
        stat = max(abs(ek - mean(ek)));
        Rc = Rk - mean(Rk, 2);
        ref = max(abs(Rc - (ek - mean(ek))), [], 2);
        cst(j, :) = [stat, qtl(ref, 0.95)];
    end
    r.(['sd_' names{s}]) = sd;  r.(['supt_' names{s}]) = supt;  r.(['cst_' names{s}]) = cst;
end
end

function q = qtl(x, p)
x = sort(x(:));  pos = (numel(x) - 1) * p + 1;  lo = floor(pos);  hi = ceil(pos);
q = x(lo) + (pos - lo) * (x(hi) - x(lo));
end

function c0 = calibrate(genf, target)
f = @(c) (rng_fixed(genf, c)) - target;
c0 = fzero(f, [-4 8]);
end
function cr = rng_fixed(genf, c)
s = rng;  rng(1);  [~, ~, ev] = genf(100000, c);  rng(s);
cr = 1 - mean(ev);
end

% ----------------------------- generators ---------------------------------------------------
function [Z, y, ev] = gen_grid(n, ry, rx, c0, het, unit)
u = randn(n, 1);  v = randn(n, 2);
X = sqrt(rx) * u + sqrt(1 - rx) * v;
z = randn(n, 1);  w = randn(n, 2);
e = sqrt(ry) * z + sqrt(1 - ry) * w;
if het
    X = 0.5 * erfc(-X / sqrt(2));                     % normal cdf, covariate in (0,1)
    lt = 0.3 * X + (0.7 + 0.4 * X) .* e;
else
    lt = 0.5 * X + 0.7 * e;
end
lc = c0 + randn(n, 2);
T = exp(lt);  C = exp(lc);
if unit > 0, T = ceil(T / unit) * unit;  C = ceil(C / unit) * unit; end
evm = double(T <= C);  ym = log(min(T, C));
Xv = reshape(X.', [], 1);                              % interleaved: cluster 1 member 1,2, cluster 2 ...
Z = [ones(2*n, 1), Xv];
y = reshape(ym.', [], 1);  ev = reshape(evm.', [], 1);
end

function [Z, y, ev] = gen_nested(n, rho, c0)
trt = double(rand(n, 1) < 0.5);
z1 = randn(n, 1);  z2 = randn(n, 1);
e1 = z1;  e2 = rho * z1 + sqrt(1 - rho^2) * z2;
[lt1, lt2] = lt_nested(trt, e1, e2);
lc = c0 + randn(n, 1);
y1 = min(lt1, lc);  ev1 = double(lt1 <= lc);
y2 = min(lt2, lc);  ev2 = double(lt2 <= lc);
t = [trt; trt];  ty = [zeros(n, 1); ones(n, 1)];
Z = [ones(2*n, 1), t, ty, t .* ty];                    % stacked: margin 1 block, then margin 2 block
y = [y1; y2];  ev = [ev1; ev2];
end

function [lt1, lt2] = lt_nested(trt, e1, e2)
D = 2.2 + 0.10 * trt + 0.8 * e1;                       % log death time
H = 1.8 + 0.25 * trt + 0.8 * e2;                       % log non-fatal event time
lt1 = min(D, H);                                       % composite endpoint (margin 1)
lt2 = D;                                               % death (margin 2), so lt1 <= lt2
end

% ----------------------------- truth ----------------------------------------------------------
function truth = truth_grid(grid, het)
truth = nan(numel(grid), 2);
for g = 2:numel(grid)
    if het, truth(g, 2) = 0.3 + 0.4 * (-sqrt(2) * erfcinv(2 * grid(g))); else, truth(g, 2) = 0.5; end
end
end

function truth = truth_nested(grid, rho)
% (G x 4): columns 2 (treatment effect, margin 1) and 4 (interaction = effect2 - effect1) from a huge uncensored sample.
s = rng;  rng(7);  N = 2000000;
q = cell(2, 1);
for arm = 0:1
    z1 = randn(N, 1);  z2 = randn(N, 1);
    [l1, l2] = lt_nested(arm * ones(N, 1), z1, rho * z1 + sqrt(1 - rho^2) * z2);
    q{arm + 1} = [sort(l1), sort(l2)];
end
rng(s);
truth = nan(numel(grid), 4);
for g = 2:numel(grid)
    pos = (N - 1) * grid(g) + 1;  lo = floor(pos);  hi = ceil(pos);  fr = pos - lo;
    d = zeros(1, 2);
    for j = 1:2
        a = q{2}(lo, j) + fr * (q{2}(hi, j) - q{2}(lo, j));
        b = q{1}(lo, j) + fr * (q{1}(hi, j) - q{1}(lo, j));
        d(j) = a - b;
    end
    truth(g, 2) = d(1);  truth(g, 4) = d(2) - d(1);
end
end

function truth = truth_disc(grid, ry, rx, unit)
% Pseudo-true coefficients of the rounded-time model: ordinary quantile regression of log(rounded T) on (1, X) in a large
% uncensored sample (rounding up makes the conditional quantile a step function of X, so the best linear fit is the target).
s0 = rng;  rng(7);
[Z, y] = gen_grid(10000, ry, rx, 1e6, false, unit);        % c0 huge: no censoring
rng(s0);
N = numel(y);  truth = nan(numel(grid), 2);
try
    opts = optimoptions('linprog', 'Algorithm', 'dual-simplex-highs', 'Display', 'off');
catch
    opts = optimoptions('linprog', 'Algorithm', 'dual-simplex', 'Display', 'off');
end
Aeq = [sparse(Z), speye(N), -speye(N)];  lb = [-inf(2, 1); zeros(2*N, 1)];
for g = 2:numel(grid)
    tau = grid(g);
    c = [zeros(2, 1); tau * ones(N, 1); (1 - tau) * ones(N, 1)];
    x = linprog(c, [], [], Aeq, y, lb, [], opts);
    truth(g, :) = x(1:2)';
end
end

% ----------------------------- SOLVD-like design ----------------------------------------------
% Mimics the SOLVD treatment trial (n = 2569, enalapril vs placebo, mean follow-up about 41 months).
% Published targets used for calibration (SOLVD Investigators, NEJM 1991;325:293-302; please re-check before submission):
%   death: 39.7% placebo, 35.2% enalapril;  death or hospitalisation for heart failure: 57.3% placebo, 47.7% enalapril.
% Latent times in DAYS on the log scale (Weibull-type accelerated failure time, extreme-value errors, sigma = SIG):
%   log D = aD + bD*trt + g1*age + g2*ef + SIG*W1          (death)
%   log H = aH + bH*trt + g1*age + g2*ef + SIG*W2          (non-fatal event)
% (W1, W2) have standard minimum-extreme-value margins joined by a Gaussian copula with correlation rho.
% Margin 1 = min(D, H) (composite), margin 2 = D, so the margins are nested.  Covariates enter additively and identically in both
% latent times, hence they shift every quantile of both margins by the same linear term and the treatment and interaction
% coefficients are exactly the arm-wise quantile differences (truth_solvd).
% Administrative censoring: accrual uniform on [0, ACC] days, follow-up closes at LEND days, C = LEND - accrual; times are rounded
% UP to whole days.  ASSUMPTIONS (not taken from the paper, change if you know better): ACC = 36 months, LEND = ACC/2 + 41.4 months,
% SIG = 1, covariate effects: hazard ratio 1.2 per SD of age (g1 = -SIG*log(1.2)), 0.85 per SD of ejection fraction (g2 = +SIG*log(1/0.85)).
function P = calibrate_solvd(rho, scen)
P.sig = 1;  P.g = [-log(1.2), -log(0.85)];  P.acc = 36 * 30.4375;  P.lend = P.acc / 2 + 41.4 * 30.4375;
tgt.death = [0.397 0.352];  tgt.comp = [0.573 0.477];
s0 = rng;  rng(1);  N = 300000;
z1 = randn(N, 1);  z2 = rho * z1 + sqrt(1 - rho^2) * randn(N, 1);
W1 = ev_min(z1);  W2 = ev_min(z2);  xg = randn(N, 2) * P.g';  C = P.lend - P.acc * rand(N, 1);
rate = @(lt) mean(ceil(exp(lt)) <= ceil(C));
P.aD = fzero(@(a) rate(a + xg + P.sig * W1) - tgt.death(1), [2 14]);
P.bD = fzero(@(b) rate(P.aD + b + xg + P.sig * W1) - tgt.death(2), [-1 3]);
P.aH = fzero(@(a) rate(min(P.aD + xg + P.sig * W1, a + xg + P.sig * W2)) - tgt.comp(1), [2 14]);
if scen == 1
    P.bH = fzero(@(b) rate(min(P.aD + P.bD + xg + P.sig * W1, P.aH + b + xg + P.sig * W2)) - tgt.comp(2), [-1 3]);
else
    P.bH = P.bD;                                  % null scenario: same effect on both latent times => interaction = 0
end
chk = [rate(P.aD + xg + P.sig * W1), rate(P.aD + P.bD + xg + P.sig * W1), ...
       rate(min(P.aD + xg + P.sig * W1, P.aH + xg + P.sig * W2)), rate(min(P.aD + P.bD + xg + P.sig * W1, P.aH + P.bH + xg + P.sig * W2))];
fprintf('SOLVD-like calibration (rho = %g, scenario %d): bD = %.3f, bH = %.3f (log-time scale; exp(-b/SIG) is the hazard ratio)\n', rho, scen, P.bD, P.bH);
fprintf('  event proportions  death: placebo %.3f / treated %.3f;  composite: placebo %.3f / treated %.3f   (targets %.3f %.3f %.3f %.3f)\n', ...
    chk, tgt.death, tgt.comp);
rng(s0);
end

function w = ev_min(z)
u = 0.5 * erfc(-z / sqrt(2));  u = min(max(u, 1e-12), 1 - 1e-12);  w = log(-log(1 - u));
end

function r = ternary(c, a, b)
if c, r = a; else, r = b; end
end

function [Z, y, ev] = gen_solvd(n, rho, P)
trt = double(rand(n, 1) < 0.5);
x = randn(n, 2);                                   % standardised age and ejection fraction
z1 = randn(n, 1);  z2 = rho * z1 + sqrt(1 - rho^2) * randn(n, 1);
xg = x * P.g';
lD = P.aD + P.bD * trt + xg + P.sig * ev_min(z1);
lH = P.aH + P.bH * trt + xg + P.sig * ev_min(z2);
C  = ceil(P.lend - P.acc * rand(n, 1));
T1 = ceil(exp(min(lD, lH)));  T2 = ceil(exp(lD));
y1 = log(min(T1, C));  ev1 = double(T1 <= C);
y2 = log(min(T2, C));  ev2 = double(T2 <= C);
t = [trt; trt];  ty = [zeros(n, 1); ones(n, 1)];  xx = [x; x];
Z = [ones(2*n, 1), t, ty, t .* ty, xx];            % stacked: margin 1 block, margin 2 block
y = [y1; y2];  ev = [ev1; ev2];
end

function truth = truth_solvd(grid, rho, P)
% (G x 4): column 2 = treatment effect on the composite (margin 1), column 4 = effect on death minus effect on composite,
% from arm-specific quantiles of a sample of 2e6 uncensored clusters (covariates are an additive shift and drop out).
s = rng;  rng(7);  N = 2000000;  q = cell(2, 1);
for arm = 0:1
    z1 = randn(N, 1);  z2 = rho * z1 + sqrt(1 - rho^2) * randn(N, 1);
    lD = P.aD + P.bD * arm + P.sig * ev_min(z1);  lH = P.aH + P.bH * arm + P.sig * ev_min(z2);
    q{arm + 1} = [sort(min(lD, lH)), sort(lD)];
end
rng(s);
truth = nan(numel(grid), 4);
for g = 2:numel(grid)
    pos = (N - 1) * grid(g) + 1;  lo = floor(pos);  hi = ceil(pos);  fr = pos - lo;
    d = zeros(1, 2);
    for j = 1:2
        a = q{2}(lo, j) + fr * (q{2}(hi, j) - q{2}(lo, j));
        b = q{1}(lo, j) + fr * (q{1}(hi, j) - q{1}(lo, j));
        d(j) = a - b;
    end
    truth(g, 2) = d(1);  truth(g, 4) = d(2) - d(1);
end
end
