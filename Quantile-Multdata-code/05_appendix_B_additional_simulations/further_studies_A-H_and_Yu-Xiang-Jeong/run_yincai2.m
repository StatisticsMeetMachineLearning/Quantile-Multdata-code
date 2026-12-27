% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: Appendix B.6
% PRODUCES: second comparison with Yin and Cai (2005) (Table 26)
% Simulated data only.
%
function run_yincai2(nw, R, B, tag, part, nparts)
% Second comparison with Yin and Cai (2005): weaker dependence of censoring, and a Kaplan-Meier curve stratified by the treatment D.
% SIMULATED DATA ONLY. Parallel over ALL (scenario, sample) jobs at once, and it can be split over two computers.
%
%   run_yincai2                       % 12 workers, 500 samples per scenario, 100 resamples, all on this computer
%   run_yincai2(20)                   % 20 workers
%   run_yincai2(20, 500, 100, 'final2', 1, 2)    % computer 1 of 2: does the odd-numbered jobs
%   run_yincai2(12, 500, 100, 'final2', 2, 2)    % computer 2 of 2: does the even-numbered jobs
%   run_yincai2(2, 4, 10, 'test')     % quick test (a few minutes)
%   When nparts = 1 the summary yincai2_summary.csv is written at the end.  When nparts = 2, copy the folder archive\yincai_final2
%   of computer 2 to computer 1 (rename it archive\yincai_final2_pc2) and run   merge_yincai2('archive\yincai_final2','archive\yincai_final2_pc2')
%
% Same design as run_yincai_parfor (n = 200 clusters of two members, 35% censoring):
%   log T_il = 0.3 X_il + 0.5 D_i + 0.7 eps_il, eps exchangeable N(0,1) with correlation 0.6; log C_il = c0 + gX X_il + gD D_i + 0.9 V_il.
%   scenario  gX   gD
%   dbin       0   0.8   (repeat of the first run: same seeds, so proposed and pooled Yin-Cai must reproduce the first run)
%   dw3        0   0.3   weaker dependence of censoring on the treatment
%   xw3       0.3   0    weaker dependence on the continuous covariate X
%   xw5       0.5   0    intermediate dependence on X
% Methods at tau = 0.25 and 0.5:
%   proposed      : sequential LP estimator (cqr_fit_path), standard error from the cluster multiplier (B draws)
%   YinCai        : one pooled Kaplan-Meier curve of the censoring times, cluster bootstrap (B resamples)         (as in the first run)
%   YinCai_strat  : Kaplan-Meier curve of the censoring times estimated separately for D = 0 and D = 1, same bootstrap resamples
if nargin < 1 || isempty(nw), nw = 12; end
if nargin < 2 || isempty(R),  R  = 500; end
if nargin < 3 || isempty(B),  B  = 100; end
if nargin < 4 || isempty(tag), tag = 'm40k'; end
if nargin < 5 || isempty(part), part = 1; end
if nargin < 6 || isempty(nparts), nparts = 1; end
n = 200;
scens = {'dbin', 'dw3', 'xw3', 'xw5'};   sids = [4 5 6 7];
outdir = fullfile('archive', ['yincai_' tag]);
if ~exist(outdir, 'dir'), mkdir(outdir); end
c0s = zeros(1, numel(scens));
for s = 1:numel(scens), c0s(s) = calibrate_c0(scens{s}, 0.35);  fprintf('scenario %s: c0 = %.3f\n', scens{s}, c0s(s)); end
% flat list of jobs, interleaved over scenarios, so that every worker always has work
J = zeros(0, 2);
for r = 1:R, for s = 1:numel(scens), J(end+1, :) = [s r]; end, end %#ok<AGROW>
idx = (1:size(J, 1))';  J = J(mod(idx - 1, nparts) == part - 1, :);
delete(gcp('nocreate'));  parpool('Processes', nw);
diary(fullfile(outdir, sprintf('log_part%d.txt', part)));
CK = 3*nw;  nch = ceil(size(J, 1)/CK);  t0 = tic;
for c = 1:nch
    f = fullfile(outdir, sprintf('chunk_p%d_%04d.mat', part, c));
    if exist(f, 'file'), continue; end
    jj = (c-1)*CK+1 : min(c*CK, size(J, 1));
    res = cell(numel(jj), 1);
    Jc = J(jj, :);
    parfor k = 1:numel(jj)
        s = Jc(k, 1);
        res{k} = one_rep(scens{s}, sids(s), Jc(k, 2), c0s(s), B, n);
    end
    save(f, 'res', 'Jc');
    fprintf('  chunk %d of %d done, %.1f min elapsed\n', c, nch, toc(t0)/60);
end
if nparts == 1
    T = summarize_yincai2({outdir}, scens);  writetable(T, 'yincai2_summary.csv');  disp(T);
    fprintf('Total %.1f min.\nWritten yincai2_summary.csv (simulated data only). Send it back.\n', toc(t0)/60);
else
    fprintf('Total %.1f min. Part %d of %d finished. Chunk files are in %s\n', toc(t0)/60, part, nparts, outdir);
end
diary off;
end

% ---------------------------------------------------------------------------------------------------------------------
function out = one_rep(scen, sid, r, c0, B, n)
out = struct('ok', false, 'scen', scen);
TAUS = [0.25 0.5];
grid = round((0:0.05:0.5)', 10);  G = numel(grid);
gidx = arrayfun(@(t) find(abs(grid - t) < 1e-9, 1), TAUS);
rng(20261213 + 100003*sid + r, 'twister');
[Z, y, ev, cid] = gen_data(n, scen, c0);
m = numel(y);  strat = Z(:, 2);
[e0, nok] = cqr_fit_path(Z, y, ev, ones(m, 1), grid);
if nok < G, return; end
estQ = e0(gidx, :);
rng(20261213 + 100003*sid + 50000 + r, 'twister');
Rq = nan(B, 2, 3);  nv = 0;
for b = 1:B
    wc = -log(rand(n, 1));  w = wc(cid);
    [e2, nk2] = cqr_fit_path(Z, y, ev, w, grid);
    if nk2 == G, nv = nv + 1;  Rq(nv, :, :) = reshape(e2(gidx, :), 1, 2, 3); end
end
if nv < 10, return; end
seQ = reshape(std(Rq(1:nv, :, :), 0, 1), 2, 3);
estY = nan(2, 3);  estS = nan(2, 3);
for k = 1:2
    bk = yc_fit(Z, y, ev, TAUS(k), []);      if isempty(bk), return; end,  estY(k, :) = bk';
    bs = yc_fit(Z, y, ev, TAUS(k), strat);   if isempty(bs), return; end,  estS(k, :) = bs';
end
Ry = nan(B, 2, 3);  Rs = nan(B, 2, 3);  nb = 0;
for b = 1:B
    cl = randi(n, n, 1);  rows = [cl; cl + n];
    bb = nan(2, 3);  bt = nan(2, 3);  okb = true;
    for k = 1:2
        bk = yc_fit(Z(rows, :), y(rows), ev(rows), TAUS(k), []);
        bs = yc_fit(Z(rows, :), y(rows), ev(rows), TAUS(k), strat(rows));
        if isempty(bk) || isempty(bs), okb = false; break; end
        bb(k, :) = bk';  bt(k, :) = bs';
    end
    if okb, nb = nb + 1;  Ry(nb, :, :) = reshape(bb, 1, 2, 3);  Rs(nb, :, :) = reshape(bt, 1, 2, 3); end
end
if nb < 10, return; end
seY = reshape(std(Ry(1:nb, :, :), 0, 1), 2, 3);  seS = reshape(std(Rs(1:nb, :, :), 0, 1), 2, 3);
out.ok = true;  out.estQ = estQ;  out.seQ = seQ;  out.estY = estY;  out.seY = seY;  out.estS = estS;  out.seS = seS;
out.cens = 1 - mean(ev);  out.nvQ = nv;  out.nvY = nb;
end

% ---------------------------------------------------------------------------------------------------------------------
function [Z, y, ev, cid] = gen_data(n, scen, c0)
switch scen
    case 'dbin',  gX = 0;    gD = 0.8;
    case 'dw3',   gX = 0;    gD = 0.3;
    case 'xw3',   gX = 0.3;  gD = 0;
    case 'xw5',   gX = 0.5;  gD = 0;
    otherwise, error('unknown scenario %s', scen);
end
D = double(rand(n, 1) < 0.5);
e = sqrt(0.6)*randn(n, 1) + sqrt(0.4)*randn(n, 2);
X = randn(n, 2);
lt = 0.3*X + 0.7*e + 0.5*D;
v = sqrt(0.35)*randn(n, 1) + sqrt(0.65)*randn(n, 2);
lc = c0 + gX*X + gD*D + 0.9*v;
ev1 = lt <= lc;  y1 = min(lt, lc);
y = [y1(:, 1); y1(:, 2)];  ev = double([ev1(:, 1); ev1(:, 2)]);
Z = [ones(2*n, 1), [D; D], [X(:, 1); X(:, 2)]];
cid = [(1:n)'; (1:n)'];
end

function c0 = calibrate_c0(scen, target)
n = 20000;                                   % clusters of two members: 40,000 members  rng(99, 'twister');  st = rng;
f = @(c) cens_at(c, scen, n, st) - target;
c0 = fzero(f, [-4 6]);
end
function r = cens_at(c0, scen, n, st)
rng(st);  [~, ~, ev] = gen_data(n, scen, c0);  r = 1 - mean(ev);
end

% ---------------------------------------------------------------------------------------------------------------------
function b = yc_fit(Z, y, ev, tau, strat)
% Kaplan-Meier weighted (IPCW) quantile regression of Yin and Cai (2005), iterated convex programs.
% strat = [] : one pooled Kaplan-Meier curve.  strat = vector of stratum labels: one curve per stratum.  Returns [] on failure.
b = [];
m = numel(y);
if isempty(strat), strat = zeros(m, 1); end
lab = unique(strat);  ix = cell(numel(lab), 1);  tu = ix;  Sv = ix;
for q = 1:numel(lab)
    ix{q} = find(strat == lab(q));
    [tu{q}, Sv{q}] = km_cens(y(ix{q}), ev(ix{q}));
end
w0 = ev ./ max(gall(y, ix, tu, Sv, m), 1e-8);
b0 = wqr(Z, y, w0, tau);
if isempty(b0), return; end
p = size(Z, 2);
opts = lp_opts();
c1 = (1 - tau) * sum(Z, 1)';
A  = [-sparse(Z), -speye(m)];
lb = [-inf(p, 1); zeros(m, 1)];
bcur = b0;
for it = 1:30
    g = gall(Z*bcur, ix, tu, Sv, m);
    wi = zeros(m, 1);  pos = g > 0;  wi(pos) = 1 ./ g(pos);
    [x, ~, flag] = linprog([c1; wi], A, -y, [], [], lb, [], opts);
    if flag <= 0, return; end
    bn = x(1:p);
    if max(abs(bn - bcur)) < 1e-5, bcur = bn; break; end
    bcur = bn;
end
b = bcur;
end

function g = gall(t, ix, tu, Sv, m)
g = ones(m, 1);
for q = 1:numel(ix), g(ix{q}) = gval(t(ix{q}), tu{q}, Sv{q}); end
end

function b = wqr(Z, y, w, tau)
% weighted check-loss quantile regression, rows with w > 0 only
b = [];
keep = w > 0;  Zk = Z(keep, :);  yk = y(keep);  wk = w(keep);  k = numel(yk);  p = size(Z, 2);
Aeq = [sparse(Zk), speye(k), -speye(k)];
f = [zeros(p, 1); tau*wk; (1 - tau)*wk];
lb = [-inf(p, 1); zeros(2*k, 1)];
[x, ~, flag] = linprog(f, [], [], Aeq, yk, lb, [], lp_opts());
if flag > 0, b = x(1:p); end
end

function opts = lp_opts()
try
    opts = optimoptions('linprog', 'Algorithm', 'dual-simplex-highs', 'Display', 'off', 'OptimalityTolerance', 1e-8, 'ConstraintTolerance', 1e-8);
catch
    opts = optimoptions('linprog', 'Algorithm', 'dual-simplex', 'Display', 'off', 'OptimalityTolerance', 1e-8, 'ConstraintTolerance', 1e-8);
end
end

function [tu, S] = km_cens(y, ev)
% Kaplan-Meier estimate of the censoring survival function G(t) = prod_{u<=t} (1 - dN_C(u)/Y(u)), pooled over all members
m = numel(y);  [ys, o] = sort(y);  cs = 1 - ev(o);
[tu, ia, ic] = unique(ys, 'first');
d = accumarray(ic, cs);
nrisk = m - ia + 1;
S = cumprod(1 - d ./ nrisk);
end

function g = gval(t, tu, S)
idx = discretize(t, [tu(:); Inf]);
g = ones(size(t));  ok = ~isnan(idx);  g(ok) = S(idx(ok));
end
