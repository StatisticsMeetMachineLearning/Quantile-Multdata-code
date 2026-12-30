% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 4.2 Dependence within clusters and the two multiplier schemes
% PRODUCES: Tables 2 and 3, Figure 1 (22 settings: 13 two-member, 9 nested; tau grid up to 0.75)
% Chunked, restartable version (settings 1-22); use the arguments cfgIdx, r0, r1 to run chunks in separate MATLAB processes. Simulated data only.
%
function T = sim_42_075d(part, R2, Rn, Bmult, seed, outdir, cfgIdx, r0, r1)
% sim_42_075d = sim_42_075c plus settings 18-22 (nested rho 0.3 x {35,50,65}% and rho 0.6 x {35,65}%); cfgIdx indexes the list of 22 (use part 'all')
% Chunked version of sim_42_075: runs only the settings cfgIdx (indices into the list of 22) and only the samples r0..r1, serially,
% and saves <setting>_p<r0>.mat.  Each sample keeps its own random stream, so the chunks together equal the full run.
% Section 4.2 simulations (two-member and nested designs) with the quantile grid extended to 0.75 -- one parallel program.
%
%   T = sim_42_075(part, R2, Rn, Bmult, seed, outdir)
%
%   part   'all' (default), 'two' (the 13 two-member settings) or 'nested' (the 4 nested settings)
%   R2     Monte Carlo samples per two-member setting, n = 200 clusters         (default 500)
%   Rn     Monte Carlo samples per nested setting, n = 2500 clusters            (default 200)
%   Bmult  multiplier draws per scheme (cluster and member-wise)               (default 50)
%   seed   integer; every sample has its own random stream, so the results do not depend on the number of workers (default 11)
%   outdir output folder                                                        (default 'sim42_results')
%
% Settings (the same designs as sim_suite.m, Section 4.2 of the manuscript):
%   two-member, n = 200, censoring rate 30%:   rho_eps x rho_w in {0, 0.6, 0.9} x {0, 0.5, 1}    (9 settings, slope 0.5)
%                                              varying slope and rounded times, rho_w = 0.5, rho_eps in {0.6, 0.9}   (4 settings)
%   nested, n = 2500:   (rho, censoring) = (0.6, 50%), (0.9, 35%), (0.9, 50%), (0.9, 65%)
% Grid 0, 0.025, ..., 0.75.  Results at tau = 0.25, 0.50 and 0.75.  The simultaneous band and the constant-effect test use tau in [0.2, 0.7]
% as before, so that every number except the tau = 0.75 rows is comparable with the earlier run.  The estimator at a grid point does not
% depend on later grid points, so extending the grid to 0.75 changes nothing at tau <= 0.7 for given data.
%
% Output (outdir): sim42_summary.csv (one row per setting, coefficient and tau: bias, ESD, mean SE of the cluster and of the member-wise
%   multiplier, Wald coverage of both, simultaneous band coverage, rejection rate of the constant-effect test), sim42_time.csv,
%   <setting>.mat (all samples, simulated data only), console_log.txt.
% Safe to stop and restart: a setting whose .mat file exists is skipped.  To split the work over two computers, run part 'two' on one and
%   part 'nested' on the other, then copy the .mat files into one folder and run   sim_42_075('summary', [], [], [], [], 'that_folder').
% Needs cqr_fit_path.m in the same folder, the Optimization Toolbox (linprog), and uses parfor when the Parallel Computing Toolbox is available.
% Smoke test (a few minutes):  sim_42_075('all', 4, 2, 4, 11, 'test42')
% Estimated run time on 14 workers: 'two' about 2 hours, 'nested' about 6 to 10 hours (the nested cost is a rough guess; look at the
%   first progress lines).  Full run:  sim_42_075('all', 500, 200, 50, 11, 'sim42_results')
if nargin < 1 || isempty(part), part = 'all'; end
if nargin < 2 || isempty(R2), R2 = 500; end
if nargin < 3 || isempty(Rn), Rn = 200; end
if nargin < 4 || isempty(Bmult), Bmult = 50; end
if nargin < 5 || isempty(seed), seed = 11; end
if nargin < 6 || isempty(outdir), outdir = 'sim42_results'; end
if ~exist(outdir, 'dir'), mkdir(outdir); end
if nargin < 7 || isempty(cfgIdx), cfgIdx = 1:22; end
if nargin < 8 || isempty(r0), r0 = 1; end
if nargin < 9 || isempty(r1), r1 = inf; end
if strcmp(part, 'summary')
    T = summarize_all(outdir);  writetable(T, fullfile(outdir, 'sim42_summary.csv'));  disp(T);  return
end
here = fileparts(mfilename('fullpath'));
addpath(here);
if isempty(which('cqr_fit_path'))
    error('cqr_fit_path.m not found. Put sim_42_075.m into the folder that contains cqr_fit_path.m.');
end
warning('off', 'MATLAB:nearlySingularMatrix');  warning('off', 'MATLAB:singularMatrix');
usePar = false;
if usePar
    try
        if isempty(gcp('nocreate')), parpool; end
        pl = gcp;  fprintf('Using %d workers.\n', pl.NumWorkers);
        pctRunOnAll(sprintf('addpath(''%s''); warning(''off'', ''MATLAB:nearlySingularMatrix''); warning(''off'', ''MATLAB:singularMatrix'');', strrep(here, '''', '''''')));
    catch ME
        fprintf('Could not start the parallel pool (%s).\nRunning serially instead.\n', strtrim(ME.message));
        usePar = false;
    end
end
if ~usePar, fprintf('Serial mode (no parallel pool).\n'); end

cfgs = {};   % {mode, A, B, n, R}
if any(strcmp(part, {'all', 'two'}))
    for ry = [0 0.6 0.9]
        for rx = [0 0.5 1]
            cfgs(end+1, :) = {'grid', ry, rx, 200, R2};   %#ok<AGROW>
        end
    end
    for ry = [0.6 0.9]
        cfgs(end+1, :) = {'het',  ry, 0.5, 200, R2};   %#ok<AGROW>
        cfgs(end+1, :) = {'disc', ry, 0.5, 200, R2};   %#ok<AGROW>
    end
end
if any(strcmp(part, {'all', 'nested'}))
    cfgs(end+1, :) = {'nested', 0.6, 0.50, 2500, Rn};
    cfgs(end+1, :) = {'nested', 0.9, 0.35, 2500, Rn};
    cfgs(end+1, :) = {'nested', 0.9, 0.50, 2500, Rn};
    cfgs(end+1, :) = {'nested', 0.9, 0.65, 2500, Rn};
    % settings 18-22 (added in sim_42_075d): the five nested settings of Table 'tab:simnested' that were not in the first run
    cfgs(end+1, :) = {'nested', 0.3, 0.35, 2500, Rn};
    cfgs(end+1, :) = {'nested', 0.3, 0.50, 2500, Rn};
    cfgs(end+1, :) = {'nested', 0.3, 0.65, 2500, Rn};
    cfgs(end+1, :) = {'nested', 0.6, 0.35, 2500, Rn};
    cfgs(end+1, :) = {'nested', 0.6, 0.65, 2500, Rn};
end
if isempty(cfgs), error('part must be ''all'', ''two'', ''nested'' or ''summary''.'); end

grid = round((0:0.025:0.75)', 10);
REP  = [0.25 0.50 0.75];
win  = find(grid >= 0.2 - 1e-9 & grid <= 0.7 + 1e-9);
timeRows = cell(0, 4);
T0 = tic;
for c = cfgIdx(:)'
    [mode, A, B, n, R] = deal(cfgs{c, :});
    rlist = r0:min(r1, R);  R = numel(rlist);
    tag = cfg_tag(mode, A, B);
    fn = fullfile(outdir, sprintf('%s_p%d.mat', tag, r0));
    if exist(fn, 'file')
        fprintf('\n[%d/%d] %s: finished earlier, skipped.\n', c, size(cfgs, 1), tag);  continue
    end
    modeId = find(strcmp(mode, {'grid', 'het', 'disc', 'nested'}));
    base = mod(20261208 + 1e5*modeId + 1e3*round(A*100) + 10*round(B*100) + n + 7*seed, 2^32 - 2);
    switch mode
        case {'grid', 'het', 'disc'}
            het = strcmp(mode, 'het');  un = 0;  if strcmp(mode, 'disc'), un = 0.25; end
            genf = @(nn, c0) gen_grid(nn, A, B, c0, het, un);
            c0 = calibrate(genf, 0.30);
            KC = 2;  interleaved = true;
            if strcmp(mode, 'disc'), truth = truth_disc(grid, A, B, 0.25); else, truth = truth_grid(grid, het); end
        case 'nested'
            genf = @(nn, c0) gen_nested(nn, A, c0);
            c0 = calibrate(genf, B);
            KC = [2 4];  interleaved = false;
            truth = truth_nested(grid, A);
    end
    fprintf('\n=== [%d/%d] %s: n = %d clusters, %d samples, %d multiplier draws per scheme ===\n', c, size(cfgs, 1), tag, n, R, Bmult);
    t0 = tic;  res = cell(R, 1);
    if usePar
        dq = parallel.pool.DataQueue;
        afterEach(dq, @(x) tick(x, R, t0));
        parfor r = 1:R
            rng(mod(base + 7919 * r, 2^32 - 2), 'twister');
            [Z, y, ev] = genf(n, c0);
            res{r} = one_rep(Z, y, ev, n, Bmult, KC, grid, win, interleaved);
            send(dq, 1);
        end
    else
        for ri = 1:R
            r = rlist(ri);  rng(mod(base + 7919 * r, 2^32 - 2), 'twister');
            [Z, y, ev] = genf(n, c0);
            res{ri} = one_rep(Z, y, ev, n, Bmult, KC, grid, win, interleaved);
            tick(1, R, t0);
        end
    end
    ok = ~cellfun(@isempty, res);  fails = R - sum(ok);  res = res(ok);  res = [res{:}];
    out.mode = mode;  out.A = A;  out.B = B;  out.n = n;  out.c0 = c0;  out.secs = toc(t0);  out.KC = KC;
    out.grid = grid;  out.truth = truth;  out.REP = REP;  out.win = win;  out.nrep = numel(res);  out.fails = fails;
    out.idx = arrayfun(@(t) find(abs(grid - t) < 1e-9, 1), REP);
    out.beta = cat(3, res.beta);
    out.sd_cluster = cat(3, res.sd_cluster);  out.sd_member = cat(3, res.sd_member);
    out.supt_cluster = cat(1, res.supt_cluster);  out.supt_member = cat(1, res.supt_member);
    out.cst_cluster = cat(3, res.cst_cluster);  out.cst_member = cat(3, res.cst_member);
    out.cens = [res.cens];
    save(fn, '-struct', 'out');
    fprintf('%s: %d of %d samples kept (%d failed paths), censoring rate %.3f, %.1f min\n', tag, out.nrep, R, fails, mean(out.cens), toc(t0)/60);
    timeRows(end+1, :) = {tag, out.nrep, mean(out.cens), toc(t0)/60};   %#ok<AGROW>
    Tt = cell2table(timeRows, 'VariableNames', {'config', 'nrep', 'censoring', 'total_minutes'});
    writetable(Tt, fullfile(outdir, sprintf('sim42_time_p%d.csv', r0)));
end
fprintf('\nAll done in %.1f min.  Results in %s\n', toc(T0)/60, outdir);
T = [];
end

% ----------------------------------------------------------------------------------------------
function tag = cfg_tag(mode, A, B)
if strcmp(mode, 'nested'), tag = sprintf('nested_rho%g_c%g', A, B); else, tag = sprintf('%s_ry%g_rx%g', mode, A, B); end
end

function r = one_rep(Z, y, ev, n, Bm, KC, grid, win, interleaved)
G = numel(grid);
[est, ok] = cqr_fit_path(Z, y, ev, ones(2*n, 1), grid);
if ok < G, r = []; return; end
r.beta = est;  r.cens = 1 - mean(ev);
schemes = {'cluster', 'member'};
for s = 1:2
    p = size(Z, 2);  Rm = nan(Bm, G, p);  nv = 0;
    for b = 1:Bm
        wc = -log(rand(n, 1));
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
        supt(j) = qtl(max(abs(dev), [], 2), 0.95);
        ek = est(win, k)';
        stat = max(abs(ek - mean(ek)));
        Rc = Rk - mean(Rk, 2);
        ref = max(abs(Rc - (ek - mean(ek))), [], 2);
        cst(j, :) = [stat, qtl(ref, 0.95)];
    end
    r.(['sd_' schemes{s}]) = sd;  r.(['supt_' schemes{s}]) = supt;  r.(['cst_' schemes{s}]) = cst;
end
end

function T = summarize_all(outdir)
d = dir(fullfile(outdir, '*.mat'));
rows = {};
for f = 1:numel(d)
    S = load(fullfile(d(f).folder, d(f).name));  [~, tag] = fileparts(d(f).name);
    for j = 1:numel(S.KC)
        k = S.KC(j);
        beta = squeeze(S.beta(:, k, :));
        for t = 1:numel(S.idx)
            i = S.idx(t);  tv = S.truth(i, k);  b = beta(i, :);
            sc = squeeze(S.sd_cluster(i, k, :))';  sm = squeeze(S.sd_member(i, k, :))';
            win = S.win;
            zc = max(abs(beta(win, :) - S.truth(win, k)) ./ squeeze(S.sd_cluster(win, k, :)), [], 1);
            zm = max(abs(beta(win, :) - S.truth(win, k)) ./ squeeze(S.sd_member(win, k, :)), [], 1);
            rows(end+1, :) = {tag, k, S.REP(t), S.nrep, mean(S.cens), ...
                mean(b) - tv, std(b), mean(sc), mean(sm), mean(abs(b - tv) <= 1.96 * sc), mean(abs(b - tv) <= 1.96 * sm), ...
                mean(zc <= S.supt_cluster(:, j)'), mean(zm <= S.supt_member(:, j)'), ...
                mean(squeeze(S.cst_cluster(j, 1, :)) > squeeze(S.cst_cluster(j, 2, :))), ...
                mean(squeeze(S.cst_member(j, 1, :)) > squeeze(S.cst_member(j, 2, :)))};   %#ok<AGROW>
        end
    end
end
T = cell2table(rows, 'VariableNames', {'config', 'coef', 'tau', 'n_rep', 'censoring', 'bias', 'ESD', ...
    'ASE_cluster', 'ASE_member', 'cov_cluster', 'cov_member', 'supt_cov_cluster', 'supt_cov_member', ...
    'const_reject_cluster', 'const_reject_member'});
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

function tick(~, R, t0)
persistent k
if isempty(k), k = 0; end
k = k + 1;
if k == 1 || mod(k, max(1, round(R / 20))) == 0 || k == R
    el = toc(t0);
    fprintf('  sample %d/%d  elapsed %.1f min  remaining ~%.1f min\n', k, R, el / 60, el / k * (R - k) / 60);
end
if k == R, k = []; end
end

% ----------------------------- generators (as in sim_suite.m) ----------------------------------
function [Z, y, ev] = gen_grid(n, ry, rx, c0, het, unit)
u = randn(n, 1);  v = randn(n, 2);
X = sqrt(rx) * u + sqrt(1 - rx) * v;
z = randn(n, 1);  w = randn(n, 2);
e = sqrt(ry) * z + sqrt(1 - ry) * w;
if het
    X = 0.5 * erfc(-X / sqrt(2));
    lt = 0.3 * X + (0.7 + 0.4 * X) .* e;
else
    lt = 0.5 * X + 0.7 * e;
end
lc = c0 + randn(n, 2);
T = exp(lt);  C = exp(lc);
if unit > 0, T = ceil(T / unit) * unit;  C = ceil(C / unit) * unit; end
evm = double(T <= C);  ym = log(min(T, C));
Xv = reshape(X.', [], 1);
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
Z = [ones(2*n, 1), t, ty, t .* ty];
y = [y1; y2];  ev = [ev1; ev2];
end

function [lt1, lt2] = lt_nested(trt, e1, e2)
D = 2.2 + 0.10 * trt + 0.8 * e1;
H = 1.8 + 0.25 * trt + 0.8 * e2;
lt1 = min(D, H);
lt2 = D;
end

% ----------------------------- truth ------------------------------------------------------------
function truth = truth_grid(grid, het)
truth = nan(numel(grid), 2);
for g = 2:numel(grid)
    if het, truth(g, 2) = 0.3 + 0.4 * (-sqrt(2) * erfcinv(2 * grid(g))); else, truth(g, 2) = 0.5; end
end
end

function truth = truth_nested(grid, rho)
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
s0 = rng;  rng(7);
[Z, y] = gen_grid(10000, ry, rx, 1e6, false, unit);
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
