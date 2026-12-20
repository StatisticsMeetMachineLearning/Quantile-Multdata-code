function run_yincai_parfor(nw, R, B, tag)
% Numerical comparison of the proposed estimator with the Kaplan-Meier weighted estimator of Yin and Cai (2005, Biometrics 61:151-161).
% SIMULATED DATA ONLY. Parallel (Parallel Computing Toolbox, 'Processes' pool). Needs cqr_fit_path.m (same folder) and the Optimization Toolbox.
%
%   run_yincai_parfor                 % 10 workers, 500 samples per scenario, 100 resamples          (final run)
%   run_yincai_parfor(12)             % 12 workers
%   run_yincai_parfor(2, 4, 10, 'test')   % quick test (a few minutes): check that it runs, then start the final run
%
% Design (n = 200 clusters of two members, the design of sim_compare):
%   D_i ~ Bernoulli(0.5) (cluster level), X_il ~ N(0,1) (member level),  log T_il = 0.3 X_il + 0.7 eps_il + 0.5 D_i,
%   eps exchangeable N(0,1) with correlation 0.6, so beta(tau) = (0.7*Phi^-1(tau), 0.5, 0.3).
%   log C_il = c0 + gX*X_il + gD*D_i + 0.9 V_il, V exchangeable N(0,1) with correlation 0.35; c0 gives 35% censoring.
%   scenario  gX    gD    censoring
%   indep      0     0    independent of T and of the covariates (the assumption of Yin and Cai holds)
%   xpos      0.8    0    depends on the continuous covariate X (later censoring for larger X)
%   xneg     -0.8    0    depends on X (earlier censoring for larger X)
%   dbin       0    0.8   depends on the cluster-level treatment D
%   In all four scenarios C is independent of T given the covariates, so the proposed estimator is valid.
% Methods at tau = 0.25 and 0.5:
%   proposed : sequential LP estimator (cqr_fit_path), standard error from the cluster multiplier (B draws)
%   Yin-Cai  : weights 1/G(Z'b) with ONE Kaplan-Meier curve G of the censoring times of all members; iterate (their Steps 1-3):
%              start from the weighted check-loss estimator with weights Delta/G(X); then repeatedly solve the convex problem
%              min_b sum_i w_i (y_i - Z_i'b)^+ + (1-tau) sum_i Z_i'b,  w_i = 1/G(Z_i'b_old)   (a linear program; its subgradient is their
%              estimating function), until b changes by less than 1e-5; standard error from a cluster bootstrap (B resamples).
%              (Their paper writes the equation with tau where the usual convention has 1-tau; we use the usual convention.)
% Output: yincai_summary.csv (send it back; simulated data only) and chunk files in archive\yincai_<tag> (a stopped run resumes where it left off).
if nargin < 1 || isempty(nw), nw = 10; end
if nargin < 2 || isempty(R),  R  = 500; end
if nargin < 3 || isempty(B),  B  = 100; end
if nargin < 4 || isempty(tag), tag = 'final'; end
n = 200;
scens = {'indep', 'xpos', 'xneg', 'dbin'};
outdir = fullfile('archive', ['yincai_' tag]);
if ~exist(outdir, 'dir'), mkdir(outdir); end
delete(gcp('nocreate'));  parpool('Processes', nw);
diary(fullfile(outdir, 'log.txt'));
K = 2*nw;  t0 = tic;
for s = 1:numel(scens)
    sc = scens{s};  sid = s;
    c0 = calibrate_c0(sc, 0.35);
    fprintf('scenario %s: c0 = %.3f\n', sc, c0);
    for c = 1:ceil(R/K)
        f = fullfile(outdir, sprintf('chunk_%s_%03d.mat', sc, c));
        if exist(f, 'file'), continue; end
        rs = (c-1)*K+1 : min(c*K, R);
        res = cell(numel(rs), 1);
        parfor j = 1:numel(rs)
            res{j} = one_rep(sc, sid, rs(j), c0, B, n);
        end
        save(f, 'res', 'rs', 'c0');
        fprintf('  %s: replicates %d-%d done, %.1f min elapsed\n', sc, rs(1), rs(end), toc(t0)/60);
    end
end
T = summarize(outdir, scens);
writetable(T, 'yincai_summary.csv');  disp(T);
fprintf('Total %.1f min.\nWritten yincai_summary.csv (simulated data only). Send it back.\n', toc(t0)/60);
diary off;
end

% ---------------------------------------------------------------------------------------------------------------------
function out = one_rep(scen, sid, r, c0, B, n)
out = struct('ok', false);
TAUS = [0.25 0.5];
grid = round((0:0.05:0.5)', 10);  G = numel(grid);
gidx = arrayfun(@(t) find(abs(grid - t) < 1e-9, 1), TAUS);
rng(20261213 + 100003*sid + r, 'twister');
[Z, y, ev, cid] = gen_data(n, scen, c0);
m = numel(y);
% proposed estimator and cluster multiplier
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
% Yin-Cai estimator and cluster bootstrap
estY = nan(2, 3);
for k = 1:2
    bk = yc_fit(Z, y, ev, TAUS(k));
    if isempty(bk), return; end
    estY(k, :) = bk';
end
Ry = nan(B, 2, 3);  nb = 0;
for b = 1:B
    cl = randi(n, n, 1);  rows = [cl; cl + n];
    bb = nan(2, 3);  okb = true;
    for k = 1:2
        bk = yc_fit(Z(rows, :), y(rows), ev(rows), TAUS(k));
        if isempty(bk), okb = false; break; end
        bb(k, :) = bk';
    end
    if okb, nb = nb + 1;  Ry(nb, :, :) = reshape(bb, 1, 2, 3); end
end
if nb < 10, return; end
seY = reshape(std(Ry(1:nb, :, :), 0, 1), 2, 3);
out.ok = true;  out.estQ = estQ;  out.seQ = seQ;  out.estY = estY;  out.seY = seY;
out.cens = 1 - mean(ev);  out.nvQ = nv;  out.nvY = nb;
end

% ---------------------------------------------------------------------------------------------------------------------
function [Z, y, ev, cid] = gen_data(n, scen, c0)
switch scen
    case 'indep', gX = 0;    gD = 0;
    case 'xpos',  gX = 0.8;  gD = 0;
    case 'xneg',  gX = -0.8; gD = 0;
    case 'dbin',  gX = 0;    gD = 0.8;
    otherwise, error('unknown scenario %s', scen);
end
D = double(rand(n, 1) < 0.5);
e = sqrt(0.6)*randn(n, 1) + sqrt(0.4)*randn(n, 2);          % exchangeable N(0,1), correlation 0.6
X = randn(n, 2);
lt = 0.3*X + 0.7*e + 0.5*D;
v = sqrt(0.35)*randn(n, 1) + sqrt(0.65)*randn(n, 2);        % exchangeable N(0,1), correlation 0.35
lc = c0 + gX*X + gD*D + 0.9*v;
ev1 = lt <= lc;  y1 = min(lt, lc);
y = [y1(:, 1); y1(:, 2)];  ev = double([ev1(:, 1); ev1(:, 2)]);
Z = [ones(2*n, 1), [D; D], [X(:, 1); X(:, 2)]];
cid = [(1:n)'; (1:n)'];
end

function c0 = calibrate_c0(scen, target)
n = 40000;  rng(99, 'twister');  st = rng;
f = @(c) cens_at(c, scen, n, st) - target;
c0 = fzero(f, [-4 6]);
end
function r = cens_at(c0, scen, n, st)
rng(st);  [~, ~, ev] = gen_data(n, scen, c0);  r = 1 - mean(ev);
end

% ---------------------------------------------------------------------------------------------------------------------
function b = yc_fit(Z, y, ev, tau)
% Kaplan-Meier weighted (IPCW) quantile regression of Yin and Cai (2005), iterated convex programs. Returns [] on failure.
b = [];
[tu, S] = km_cens(y, ev);
w0 = ev ./ max(gval(y, tu, S), 1e-8);
b0 = wqr(Z, y, w0, tau);
if isempty(b0), return; end
[m, p] = size(Z);
opts = lp_opts();
c1 = (1 - tau) * sum(Z, 1)';
A  = [-sparse(Z), -speye(m)];
lb = [-inf(p, 1); zeros(m, 1)];
bcur = b0;
for it = 1:30
    g = gval(Z*bcur, tu, S);
    wi = zeros(m, 1);  pos = g > 0;  wi(pos) = 1 ./ g(pos);
    [x, ~, flag] = linprog([c1; wi], A, -y, [], [], lb, [], opts);
    if flag <= 0, return; end
    bn = x(1:p);
    if max(abs(bn - bcur)) < 1e-5, bcur = bn; break; end
    bcur = bn;
end
b = bcur;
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

% ---------------------------------------------------------------------------------------------------------------------
function T = summarize(outdir, scens)
rows = {};  TAUS = [0.25 0.5];  names = {'intercept', 'D', 'X'};
for s = 1:numel(scens)
    sc = scens{s};  f = dir(fullfile(outdir, sprintf('chunk_%s_*.mat', sc)));
    EQ = [];  SQ = [];  EY = [];  SY = [];  cens = [];
    for i = 1:numel(f)
        L = load(fullfile(f(i).folder, f(i).name));
        for j = 1:numel(L.res)
            r = L.res{j};
            if ~r.ok, continue; end
            EQ = cat(3, EQ, r.estQ);  SQ = cat(3, SQ, r.seQ);  EY = cat(3, EY, r.estY);  SY = cat(3, SY, r.seY);  cens(end+1) = r.cens; %#ok<AGROW>
        end
    end
    nr = size(EQ, 3);
    for k = 1:2
        tr = [0.7*(-sqrt(2)*erfcinv(2*TAUS(k))), 0.5, 0.3];
        for c = 1:3
            for mth = 1:2
                if mth == 1, e = squeeze(EQ(k, c, :));  se = squeeze(SQ(k, c, :));  nm = 'proposed';
                else,        e = squeeze(EY(k, c, :));  se = squeeze(SY(k, c, :));  nm = 'YinCai';  end
                rows(end+1, :) = {sc, nm, TAUS(k), names{c}, tr(c), nr, mean(cens), mean(e) - tr(c), std(e), sqrt(mean((e - tr(c)).^2)), ...
                    mean(se), mean(se)/std(e), mean(abs(e - tr(c)) <= 1.96*se)}; %#ok<AGROW>
            end
        end
    end
end
T = cell2table(rows, 'VariableNames', {'scenario', 'method', 'tau', 'coef', 'truth', 'nrep', 'censoring', 'bias', 'ESD', 'RMSE', 'meanSE', 'SE_over_ESD', 'coverage95'});
end
