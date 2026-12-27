% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: Appendix B.7
% PRODUCES: comparison with Yu, Xiang and Jeong (Table 27)
% Simulated data only.
%
function run_yxj(nw, R, B, tag, part, nparts)
% Comparison with Yu, Xiang and Jeong (Statistica Sinica, to appear): quantile residual lifetime regression for multivariate failure times,
% at t0 = 0 (the quantile of log T), SIMULATED DATA ONLY.  Same data as the Yin-Cai comparisons (scenarios 4-7 have the same seeds as run_yincai2).
%   run_yxj(2, 4, 10, 'test')                 % quick test, a few minutes
%   run_yxj(20)                               % 20 workers, 500 samples per scenario, B = 100 perturbations
%   run_yxj(20, 500, 100, 'final', 1, 2)      % computer 1 of 2
%   run_yxj(20, 500, 100, 'final', 2, 2)      % computer 2 of 2;  then merge_yxj('archive\yxj_final', 'archive\yxj_final_pc2')
% Design: n = 200 clusters of two members, 35% censoring:
%   log T_il = 0.3 X_il + 0.5 D_i + 0.7 eps_il, eps exchangeable N(0,1) with correlation 0.6;  log C_il = c0 + gX X_il + gD D_i + 0.9 V_il, V correlation 0.35.
%   scenario  gX    gD
%   indep      0     0
%   xpos      0.8    0
%   xneg     -0.8    0
%   dbin       0    0.8
%   dw3        0    0.3
%   xw3       0.3    0
%   xw5       0.5    0
% Estimator (their equation (2.6) with t0 = 0, solved as the linear program (2.7)); standard error by their perturbation method FR: one Exp(1)
% multiplier per cluster, applied to the estimating function AND to the Kaplan-Meier estimate of the censoring distribution; B perturbations.
% Three versions of the censoring weight Ghat:
%   YXJ_pooled : one Kaplan-Meier curve (their estimator)
%   YXJ_strat  : one Kaplan-Meier curve for each value of D
%   YXJ_cox    : Cox model for the censoring time with covariates D and X, Ghat(t | D, X)  (the extension that they suggest in their Discussion)
if nargin < 1 || isempty(nw), nw = 12; end
if nargin < 2 || isempty(R),  R  = 500; end
if nargin < 3 || isempty(B),  B  = 100; end
if nargin < 4 || isempty(tag), tag = 'm40k'; end
if nargin < 5 || isempty(part), part = 1; end
if nargin < 6 || isempty(nparts), nparts = 1; end
n = 200;
scens = {'indep', 'xpos', 'xneg', 'dbin', 'dw3', 'xw3', 'xw5'};   sids = 1:7;
outdir = fullfile('archive', ['yxj_' tag]);
if ~exist(outdir, 'dir'), mkdir(outdir); end
c0s = zeros(1, numel(scens));
for s = 1:numel(scens), c0s(s) = calibrate_c0(scens{s}, 0.35);  fprintf('scenario %s: c0 = %.3f\n', scens{s}, c0s(s)); end
J = zeros(0, 2);
for r = 1:R, for s = 1:numel(scens), J(end+1, :) = [s r]; end, end %#ok<AGROW>
idx = (1:size(J, 1))';  J = J(mod(idx - 1, nparts) == part - 1, :);
delete(gcp('nocreate'));
pc = parcluster('Processes');  if pc.NumWorkers < nw, pc.NumWorkers = nw; end
parpool(pc, nw);
diary(fullfile(outdir, sprintf('log_part%d.txt', part)));
CK = 3*nw;  nch = ceil(size(J, 1)/CK);  t0 = tic;
for c = 1:nch
    f = fullfile(outdir, sprintf('chunk_p%d_%04d.mat', part, c));
    if exist(f, 'file'), continue; end
    jj = (c-1)*CK+1 : min(c*CK, size(J, 1));
    res = cell(numel(jj), 1);  Jc = J(jj, :);
    parfor k = 1:numel(jj)
        s = Jc(k, 1);
        res{k} = safe_rep(scens{s}, sids(s), Jc(k, 2), c0s(s), B, n);
    end
    save(f, 'res', 'Jc');
    for q = 1:numel(res)
        if ~res{q}.ok && isfield(res{q}, 'why') && strncmp(res{q}.why, 'error', 5), fprintf('  %s (%s)\n', res{q}.why, res{q}.scen); break; end
    end
    fprintf('  chunk %d of %d done, %.1f min elapsed\n', c, nch, toc(t0)/60);
end
if nparts == 1
    T = summarize_yxj({outdir}, scens);  writetable(T, 'yxj_summary.csv');  disp(T);
    fprintf('Total %.1f min.\nWritten yxj_summary.csv (simulated data only). Send it back.\n', toc(t0)/60);
else
    fprintf('Total %.1f min. Part %d of %d finished. Chunk files are in %s\n', toc(t0)/60, part, nparts, outdir);
end
diary off;
end

% ---------------------------------------------------------------------------------------------------------------------
function out = safe_rep(scen, sid, r, c0, B, n)
try
    out = one_rep(scen, sid, r, c0, B, n);
catch ME
    out = struct('ok', false, 'scen', scen, 'why', ['error: ' ME.message]);
end
end

function out = one_rep(scen, sid, r, c0, B, n)
out = struct('ok', false, 'scen', scen, 'why', '');
TAUS = [0.25 0.5];  types = {'pooled', 'strat', 'cox'};  nt = numel(types);
rng(20261213 + 100003*sid + r, 'twister');
[Z, y, ev, cid] = gen_data(n, scen, c0);
m = numel(y);  strat = Z(:, 2);  covZ = Z(:, 2:3);  one = ones(m, 1);
est = nan(nt, 2, 3);
for t = 1:nt
    G = cens_surv(types{t}, y, ev, one, strat, covZ);
    for k = 1:2
        b = yxj_fit(Z, y, ev, TAUS(k), one, G);
        if isempty(b), return; end
        est(t, k, :) = b';
    end
end
rng(20261213 + 100003*sid + 70000 + r, 'twister');
Rm = nan(B, nt, 2, 3);  nv = 0;
for b = 1:B
    wc = -log(rand(n, 1));  gam = wc(cid);
    tmp = nan(nt, 2, 3);  okb = true;
    for t = 1:nt
        G = cens_surv(types{t}, y, ev, gam, strat, covZ);
        for k = 1:2
            bb = yxj_fit(Z, y, ev, TAUS(k), gam, G);
            if isempty(bb), okb = false; break; end
            tmp(t, k, :) = bb';
        end
        if ~okb, break; end
    end
    if okb, nv = nv + 1;  Rm(nv, :, :, :) = reshape(tmp, 1, nt, 2, 3); end
end
if nv < 10, return; end
out.ok = true;  out.est = est;  out.se = reshape(std(Rm(1:nv, :, :, :), 0, 1), nt, 2, 3);  out.cens = 1 - mean(ev);  out.nv = nv;
end

function [Z, y, ev, cid] = gen_data(n, scen, c0)
switch scen
    case 'indep', gX = 0;     gD = 0;
    case 'xpos',  gX = 0.8;   gD = 0;
    case 'xneg',  gX = -0.8;  gD = 0;
    case 'dbin',  gX = 0;     gD = 0.8;
    case 'dw3',   gX = 0;     gD = 0.3;
    case 'xw3',   gX = 0.3;   gD = 0;
    case 'xw5',   gX = 0.5;   gD = 0;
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
