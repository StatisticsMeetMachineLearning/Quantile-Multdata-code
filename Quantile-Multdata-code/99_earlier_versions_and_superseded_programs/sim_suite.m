function out = sim_suite(mode, A, B, n, R, Bmult, seed, step, unit, outdir)
% Monte Carlo suite for the clustered multivariate censored quantile estimator
% (MATLAB port of sim_grid.py; items 1-6).
%
%   out = sim_suite(mode, A, B, n, R, Bmult, seed [, step [, unit]])
%
%   mode 'grid'   A=rho_y, B=rho_x : 2 members per cluster, continuous covariate, slope 0.5 for all tau   (items 1,5)
%        'het'    A=rho_y, B=rho_x : slope varies with tau: 0.3+0.4*norminv(tau)  (power of constant-effect test, item 4)
%        'disc'   A=rho_y, B=rho_x : as 'grid' but times rounded UP to multiples of `unit` (atoms/plateaus, item 3);
%                 reference value = pseudo-true slope (large-sample uncensored quantile regression of the rounded model)
%        'nested' A=rho(D,H), B=censoring rate : SOLVD-like, binary treatment, margin 1 = min(D,H),
%                 margin 2 = D (truly nested), shared censoring; coefficient 4 = treatment x type
%                 interaction = cross-margin contrast (item 2).
%   n clusters, R replicates, Bmult multiplier draws per scheme, seed integer, step = tau-grid step (default 0.05),
%   unit = rounding unit for 'disc' (default 0.25).
%   'cluster' scheme = one weight per cluster; 'member' = independent weight per row (= ignoring dependence).
%   outdir (optional): folder for the results. If omitted, a new folder archive/<tag>_s<seed>_<timestamp> is created and the
%   console output is recorded there. At the end the results table is displayed and saved as CSV; the .mat file holds all replicates.
if nargin < 8, step = 0.05; end
if nargin < 9, unit = 0.25; end
grid = round((0:step:0.7)', 10);
REP  = [0.25 0.50];
idx  = arrayfun(@(t) find(abs(grid - t) < 1e-9, 1), REP);
win  = find(grid >= 0.2 - 1e-9 & grid <= 0.7 + 1e-9);
modeId = find(strcmp(mode, {'grid', 'het', 'disc', 'nested'}));
rng(mod(20261208 + 1e5*modeId + 1e3*round(A*100) + 10*round(B*100) + n + 7*seed, 2^32 - 2), 'twister');

switch mode
    case {'grid', 'het', 'disc'}
        het = strcmp(mode, 'het');  un = 0;  if strcmp(mode, 'disc'), un = unit; end
        genf = @(nn, c0) gen_grid(nn, A, B, c0, het, un);
        c0 = calibrate(genf, 0.30);
        KC = 2;  tag = sprintf('%s_ry%g_rx%g', mode, A, B);  interleaved = true;
        if strcmp(mode, 'disc'), truth = truth_disc(grid, A, B, unit); else, truth = truth_grid(grid, het); end
    case 'nested'
        genf = @(nn, c0) gen_nested(nn, A, c0);
        c0 = calibrate(genf, B);
        KC = [2 4];  tag = sprintf('nested_rho%g_c%g', A, B);  interleaved = false;
        truth = truth_nested(grid, A);
    otherwise
        error('unknown mode');
end

own = (nargin < 10);
if own, outdir = archive_start(sprintf('%s_s%d', tag, seed), true); end
G = numel(grid);  res = cell(R, 1);  t0 = tic;
fprintf('%s: %d replicates x %d multiplier draws x 2 schemes (n = %d clusters)\n', tag, R, Bmult, n);
showEvery = max(1, round(R / 20));
for r = 1:R
    [Z, y, ev] = genf(n, c0);
    res{r} = one_rep(Z, y, ev, n, Bmult, KC, grid, win, interleaved);
    el = toc(t0);
    if r == 1 || mod(r, showEvery) == 0 || r == R
        fprintf('  rep %d/%d (%.0f%%)  elapsed %.1f s  per rep %.1f s  remaining ~%.0f s\n', r, R, 100*r/R, el, el/r, el/r*(R-r));
    end
end
res = res(~cellfun(@isempty, res));  res = [res{:}];
out.mode = mode;  out.A = A;  out.B = B;  out.n = n;  out.c0 = c0;  out.secs = toc(t0);
out.KC = KC;  out.idx = idx;  out.win = win;  out.grid = grid;  out.truth = truth;  out.REP = REP;
out.nrep = numel(res);
out.beta = cat(3, res.beta);                 %#ok<*AGROW> (G x p x nrep)
out.sd_cluster = cat(3, res.sd_cluster);  out.sd_member = cat(3, res.sd_member);
out.supt_cluster = cat(1, res.supt_cluster);  out.supt_member = cat(1, res.supt_member);   % nrep x nKC
out.cst_cluster = cat(3, res.cst_cluster);  out.cst_member = cat(3, res.cst_member);       % nKC x 2 x nrep
out.cens = [res.cens];
fn = fullfile(outdir, sprintf('%s_s%d.mat', tag, seed));
save(fn, '-struct', 'out');
fprintf('%s done: %d of %d replicates kept, total %.1f s\n', tag, out.nrep, R, out.secs);
Tsum = summarize_suite({fn});  disp(Tsum);  show_table(Tsum, tag);
writetable(Tsum, fullfile(outdir, sprintf('%s_s%d_summary.csv', tag, seed)));
if own, archive_stop; end
end

% ------------------------------------------------------------------------------------------
function r = one_rep(Z, y, ev, n, Bm, KC, grid, win, interleaved)
G = numel(grid);
[est, ok] = cqr_fit_path(Z, y, ev, ones(2*n, 1), grid);
if ok < G, r = []; return; end
r.beta = est;  r.cens = 1 - mean(ev);
schemes = {'cluster', 'member'};
for s = 1:2
    p = size(Z, 2);  Rm = nan(Bm, G, p);  nv = 0;
    for b = 1:Bm
        wc = -log(rand(n, 1));                       % Exp(1)
        if s == 1
            if interleaved, w = repelem(wc, 2); else, w = [wc; wc]; end
        else
            w = -log(rand(2*n, 1));
        end
        [e2, ok2] = cqr_fit_path(Z, y, ev, w, grid);
        if ok2 == G, nv = nv + 1; Rm(nv, :, :) = reshape(e2, 1, G, p); end
    end
    Rm = Rm(1:nv, :, :);
    sd = reshape(std(Rm, 0, 1), G, p);
    supt = zeros(1, numel(KC));  cst = zeros(numel(KC), 2);
    for j = 1:numel(KC)
        k = KC(j);
        Rk = reshape(Rm(:, win, k), nv, numel(win));
        dev = (Rk - est(win, k)') ./ sd(win, k)';
        supt(j) = qtl(max(abs(dev), [], 2), 0.95);                       % sup-t critical value
        ek = est(win, k)';
        stat = max(abs(ek - mean(ek)));                                  % constant-effect statistic
        Rc = Rk - mean(Rk, 2);
        ref = max(abs(Rc - (ek - mean(ek))), [], 2);
        cst(j, :) = [stat, qtl(ref, 0.95)];
    end
    r.(['sd_' schemes{s}]) = sd;  r.(['supt_' schemes{s}]) = supt;  r.(['cst_' schemes{s}]) = cst;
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
