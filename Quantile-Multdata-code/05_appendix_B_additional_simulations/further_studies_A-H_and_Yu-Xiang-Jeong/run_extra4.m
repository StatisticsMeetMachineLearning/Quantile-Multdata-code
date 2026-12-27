% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: Appendix B.3-B.4
% PRODUCES: studies A larger clusters (Table 16), B constant-effect test (Table 17), C misspecified model (Table 20), D informative cluster size (Table 21), E heavy censoring (Table 18), F Clayton copula (Table 19), G marginal Cox vs quantile model (Tables 22-23), H computing time
% Simulated data only.
%
function run_extra4(nw, R, B, tag, part, nparts, only)
% All further simulation studies in ONE program (SIMULATED DATA ONLY; no real data are used or needed).  Includes the earlier run_extra3
% (studies A, B, C: same data, same seeds) and the new studies D-H.  Parallel over all (design, sample) jobs; resumable; can be split
% over two computers.
%   A  larger clusters (J = 5, 10; n = 100): cluster multiplier vs member-wise multiplier
%   B  constant-effect test (size, power) AND coverage of the simultaneous sup-t bands, n = 100, 200, 400, two members, gam = 0, .25, .5
%   C  fitted linear model misspecified (quadratic term in X omitted): coverage for the pseudo-true value
%   D  informative cluster size: sizes 2..6, driven by the cluster error term; two estimators (all members weight 1; weight 1/size)
%   E  heavy censoring (50% and 70%), grid up to tau = 0.6: how far the path can be computed, bias and coverage
%   F  Clayton-copula dependence (Kendall tau 0.2, 0.5, 0.8): cluster vs member-wise multiplier
%   G  marginal Cox model with cluster-robust variance vs the quantile estimator when the effect varies with tau
%   H  computing time of one fit and of 100 multiplier fits
%
%   run_extra4(2, 2, 10, 'test')            % quick test, a few minutes (also tests the timing step and every design)
%   run_extra4(20)                          % one computer, 20 workers, 300 samples per design, B = 100
%   run_extra4(20, 300, 100, 'final4', 1, 2)  % computer 1 of 2
%   run_extra4(20, 300, 100, 'final4', 2, 2)  % computer 2 of 2;  then merge_extra4 (see README)
%   run_extra4(20, 300, 100, 'final4', 1, 1, 'DEFGH')   % only some studies (letters); use another tag for another subset
%
% Basic data (studies A, B, C, E, F, G): n clusters of J members.  D_i ~ Bernoulli(0.5) (cluster level); X_ij = sqrt(.5) a_i + sqrt(.5) b_ij;
%   log T_ij = 0.3 X_ij + 0.5 D_i + qc (X_ij^2 - 1) + 0.7 (1 + gam D_i) eps_ij,
%   eps exchangeable N(0,1) with correlation 0.6 (study F: Clayton copula with N(0,1) margins);
%   log C_ij = c0 + 0.9 V_ij, V exchangeable N(0,1) with correlation 0.35, c0 chosen for the target censoring (35% unless stated).
%   True quantile coefficients (qc = 0): 0.7 Phi^{-1}(tau) (intercept), 0.5 + 0.7 gam Phi^{-1}(tau) (D), 0.3 (X).
% Study D: cluster size J_i = 2 + #{cutpoints below a_i} (cutpoints -0.84, -0.25, 0.25, 0.84, the quintiles of N(0,1)), where a_i ~ N(0,1) is the
%   cluster component of eps (eps_ij = sqrt(.6) a_i + sqrt(.4) z_ij); the coefficient of D is 0.5 + szeff (J_i - 4), szeff = 0 or 0.25.
if nargin < 1 || isempty(nw), nw = 12; end
if nargin < 2 || isempty(R),  R  = 300; end
if nargin < 3 || isempty(B),  B  = 100; end
if nargin < 4 || isempty(tag), tag = 'final4'; end
if nargin < 5 || isempty(part), part = 1; end
if nargin < 6 || isempty(nparts), nparts = 1; end
if nargin < 7 || isempty(only), only = 'ABCDEFGH'; end
DS = extra4_designs();  nd = numel(DS);
sel = find(cellfun(@(d) any(only == d.study), DS));
outdir = fullfile('archive', ['extra4_' tag]);
if ~exist(outdir, 'dir'), mkdir(outdir); end
diary(fullfile(outdir, sprintf('log_part%d.txt', part)));
c0s = zeros(1, nd);
for k = sel, c0s(k) = calibrate_c0(DS{k}, DS{k}.cens);  fprintf('design %s: c0 = %.3f\n', DS{k}.name, c0s(k)); end
delete(gcp('nocreate'));
pc = parcluster('Processes');  if pc.NumWorkers < nw, pc.NumWorkers = nw; end
parpool(pc, nw);
% ---- H: computing time, on one worker, nothing else running ----
if any(only == 'H') && part == 1 && ~exist(fullfile(outdir, 'timing_extra4.csv'), 'file')
    try
        fT = parfeval(@time_fits, 1);  T = fetchOutputs(fT);
        writetable(T, fullfile(outdir, 'timing_extra4.csv'));  disp(T);
    catch ME
        fprintf('timing step failed: %s\n', ME.message);
    end
end
% ---- pseudo-true values for studies C, D, G (one large sample each, computed in parallel) ----
ntruth = 12000;  if strncmp(tag, 'test', 4), ntruth = 800; end
tk = sel(ismember(cellfun(@(d) d.study, DS(sel)), 'CDG'));
truth_idx = tk;  truth_val = cell(numel(tk), 1);
if ~isempty(tk)
    parfor i = 1:numel(tk)
        truth_val{i} = safe_truth(DS{tk(i)}, c0s(tk(i)), ntruth, tk(i));
    end
end
save(fullfile(outdir, 'truth_extra4.mat'), 'truth_idx', 'truth_val');
% ---- jobs ----
J = zeros(0, 2);
for r = 1:R, for k = sel, J(end+1, :) = [k r]; end, end %#ok<AGROW>
idx = (1:size(J, 1))';  J = J(mod(idx - 1, nparts) == part - 1, :);
CK = 3*nw;  nch = ceil(size(J, 1)/CK);  t0 = tic;
for c = 1:nch
    f = fullfile(outdir, sprintf('chunk_p%d_%04d.mat', part, c));
    if exist(f, 'file'), continue; end
    jj = (c-1)*CK+1 : min(c*CK, size(J, 1));
    res = cell(numel(jj), 1);  Jc = J(jj, :);
    parfor k = 1:numel(jj)
        res{k} = safe_job(DS{Jc(k, 1)}, Jc(k, 1), Jc(k, 2), c0s(Jc(k, 1)), B);
    end
    save(f, 'res', 'Jc');
    for q = 1:numel(res)
        if ~res{q}.ok && strncmp(res{q}.why, 'error', 5), fprintf('  %s (design %d)\n', res{q}.why, res{q}.did); break; end
    end
    fprintf('  chunk %d of %d done, %.1f min elapsed\n', c, nch, toc(t0)/60);
end
if nparts == 1
    summarize_extra4({outdir});
    fprintf('Total %.1f min.\nWritten extra4_*.csv (simulated data only). Send them all back.\n', toc(t0)/60);
else
    fprintf('Total %.1f min. Part %d of %d finished. Chunk files are in %s\n', toc(t0)/60, part, nparts, outdir);
end
diary off;
end

% ---------------------------------------------------------------------------------------------------------------------
function out = safe_job(d, did, r, c0, B)
try
    out = one_job(d, did, r, c0, B);
catch ME
    out = struct('ok', false, 'did', did, 'r', r, 'nok', 0, 'why', ['error: ' ME.message], 'cens', nan);
end
end

function T = safe_truth(d, c0, ntruth, k)
try
    T = truth_job(d, c0, ntruth, k);
catch ME
    fprintf('pseudo-true step failed for %s: %s\n', d.name, ME.message);
    T = struct('m1', nan(2, 3), 'm2', nan(2, 3), 'cox', nan(1, 2));
end
end

function out = one_job(d, did, r, c0, B)
out = struct('ok', false, 'did', did, 'r', r, 'nok', 0, 'why', '', 'cens', nan);
n = d.n;
grid = round((0:0.05:d.tmax)', 10);  G = numel(grid);
win = find(grid >= 0.1 - 1e-9 & grid <= 0.5 + 1e-9);
rng(20261214 + 100003*did + r, 'twister');
[Z, y, ev, cid, Jv] = gen_data(d, n, c0);
m = numel(y);
nE = 1 + double(strcmp(d.sizemode, 'info'));
bw = ones(m, nE);
if nE == 2, w2 = 1 ./ Jv(cid);  bw(:, 2) = w2 / mean(w2); end
est = nan(G, 3, nE);  nokv = zeros(1, nE);
for e = 1:nE
    [e0, nk] = cqr_fit_path(Z, y, ev, bw(:, e), grid);
    nokv(e) = nk;  est(:, :, e) = e0;
end
out.nok = min(nokv);  out.cens = 1 - mean(ev);
if out.nok < G, out.why = 'path'; return; end
out.est = est;
if d.cox
    out.cox = cox_summary(Z, y, ev, cid);
end
if ~d.resample, out.ok = true; return; end
rng(20261214 + 100003*did + 50000 + r, 'twister');
nsch = 1 + double(d.member);
SE = nan(G, 3, nsch, nE);  rej = nan(1, 2);  bandCov = nan(2, 3);  bandCrit = nan(2, 3);
zq = -sqrt(2) * erfcinv(2 * grid(win));
trB = [0.7*zq, 0.5 + 0.7*d.gam*zq, 0.3*ones(numel(win), 1)];
for s = 1:nsch
    Rm = nan(B, G, 3, nE);  nv = 0;
    for b = 1:B
        if s == 1, wc = -log(rand(n, 1));  w = wc(cid); else, w = -log(rand(m, 1)); end
        okb = true;  E2 = nan(G, 3, nE);
        for e = 1:nE
            [e2, ok2] = cqr_fit_path(Z, y, ev, w .* bw(:, e), grid);
            if ok2 < G, okb = false; break; end
            E2(:, :, e) = e2;
        end
        if okb, nv = nv + 1;  Rm(nv, :, :, :) = reshape(E2, 1, G, 3, nE); end
    end
    if nv < 10, out.why = 'boot'; return; end
    Rm = Rm(1:nv, :, :, :);
    for e = 1:nE, SE(:, :, s, e) = reshape(std(Rm(:, :, :, e), 0, 1), G, 3); end
    if strcmp(d.study, 'B')
        e0 = est(:, :, 1);
        for c = 1:3                                    % simultaneous sup-t band over tau in [0.1, 0.5]
            ek = e0(win, c)';  Rk = reshape(Rm(:, win, c, 1), nv, numel(win));
            sek = std(Rk, 0, 1);
            dv = abs(Rk - ek) ./ sek;
            crit = qtl(max(dv, [], 2), 0.95);
            bandCov(s, c) = double(all(abs(ek - trB(:, c)') ./ sek <= crit));
            bandCrit(s, c) = crit;
        end
        ek = e0(win, 2)';  Rk = reshape(Rm(:, win, 2, 1), nv, numel(win));    % constant-effect test of the coefficient of D
        st = max(abs(ek - mean(ek)));
        Rc = Rk - mean(Rk, 2);
        ref = max(abs(Rc - (ek - mean(ek))), [], 2);
        rej(s) = double(st > qtl(ref, 0.95));
    end
end
out.ok = true;  out.hasM = d.member;
out.seC = reshape(SE(:, :, 1, :), G, 3, nE);
out.seM = reshape(SE(:, :, nsch, :), G, 3, nE);
out.rej = rej;  out.band = bandCov;  out.bcrit = bandCrit;
end

function cx = cox_summary(Z, y, ev, cid)
[b, V, ys, A] = cox_fit_cluster(Z(:, 2:3), y, ev, cid);
cx.b = b';  cx.se = sqrt(diag(V))';
taus = [0.25 0.5];  ltr = nan(1, 2);
for i = 1:2
    h = -log(1 - taus(i));
    k0 = find(A >= h, 1);  k1 = find(A >= h*exp(-b(1)), 1);     % time at which S(t | D, X = 0) = 1 - tau, D = 0 and D = 1
    if ~isempty(k0) && ~isempty(k1), ltr(i) = ys(k1) - ys(k0); end     % y is the LOG time, so the log time ratio is a difference
end
cx.ltr = ltr;
end

function T = truth_job(d, c0, ntruth, k)
d.n = ntruth;  rng(777, 'twister');
[Z, y, ev, cid, Jv] = gen_data(d, ntruth, c0);
grid = round((0:0.05:0.5)', 10);
T = struct('m1', nan(2, 3), 'm2', nan(2, 3), 'cox', nan(1, 2));
if d.qc ~= 0 || strcmp(d.sizemode, 'info')
    [e0, nok] = cqr_fit_path(Z, y, ev, ones(numel(y), 1), grid);
    if nok < numel(grid), error('large-sample fit for the pseudo-true value failed (%s)', d.name); end
    T.m1 = e0([6 11], :);
    if strcmp(d.sizemode, 'info')
        w2 = 1 ./ Jv(cid);  w2 = w2 / mean(w2);
        [e2, nok] = cqr_fit_path(Z, y, ev, w2, grid);
        if nok < numel(grid), error('large-sample weighted fit failed (%s)', d.name); end
        T.m2 = e2([6 11], :);
    end
end
if d.cox
    b = cox_fit_cluster(Z(:, 2:3), y, ev, cid);  T.cox = b';
end
fprintf('pseudo-true values done for %s\n', d.name);
end

function T = time_fits()
rows = {};
D0 = extra4_designs();  d = D0{1};
for n = [200 1000]
    for Jm = [2 5]
        d.n = n;  d.J = Jm;  c0 = calibrate_c0(d, 0.35);
        rng(5, 'twister');  [Z, y, ev, cid] = gen_data(d, n, c0);  m = numel(y);
        grid = round((0:0.05:0.5)', 10);
        cqr_fit_path(Z, y, ev, ones(m, 1), grid);                       % warm-up
        tic;  for i = 1:3, cqr_fit_path(Z, y, ev, ones(m, 1), grid); end;  t1 = toc/3;
        tic;  for i = 1:3, wc = -log(rand(n, 1));  cqr_fit_path(Z, y, ev, wc(cid), grid); end;  t2 = toc/3;
        rows(end+1, :) = {n, Jm, m, 1 - mean(ev), t1, t2, 100*t2}; %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'n_clusters', 'J', 'n_obs', 'censoring', 'sec_one_fit', 'sec_one_multiplier_fit', 'sec_B100_multiplier_fits'});
end

function [Z, y, ev, cid, Jv] = gen_data(d, n, c0)
if strcmp(d.sizemode, 'info')
    Jmax = 6;
    D = double(rand(n, 1) < 0.5);
    a = randn(n, 1);  ax = randn(n, 1);
    X = sqrt(0.5)*ax + sqrt(0.5)*randn(n, Jmax);
    e = sqrt(0.6)*a + sqrt(0.4)*randn(n, Jmax);
    Jv = 2 + (a > -0.8416) + (a > -0.2533) + (a > 0.2533) + (a > 0.8416);
    bD = 0.5 + d.szeff*(Jv - 4);
    lt = 0.3*X + bD .* D + d.qc*(X.^2 - 1) + 0.7*(1 + d.gam*D) .* e;
    v = sqrt(0.35)*randn(n, 1) + sqrt(0.65)*randn(n, Jmax);
    lc = c0 + 0.9*v;
    mask = (1:Jmax) <= Jv;
    evm = lt <= lc;  ym = min(lt, lc);
    Dm = repmat(D, 1, Jmax);  cm = repmat((1:n)', 1, Jmax);
    y = ym(mask);  ev = double(evm(mask));
    Z = [ones(nnz(mask), 1), Dm(mask), X(mask)];
    cid = cm(mask);
    return;
end
Jm = d.J;  Jv = Jm * ones(n, 1);
D = double(rand(n, 1) < 0.5);
a = randn(n, 1);  X = sqrt(0.5)*a + sqrt(0.5)*randn(n, Jm);
if strcmp(d.kind, 'clayton')
    th = d.theta;  u1 = rand(n, 1);  w = rand(n, 1);
    u2 = ((w.^(-th/(1 + th)) - 1) .* u1.^(-th) + 1).^(-1/th);
    U = min(max([u1 u2], 1e-12), 1 - 1e-12);
    e = -sqrt(2) * erfcinv(2*U);
else
    e = sqrt(0.6)*randn(n, 1) + sqrt(0.4)*randn(n, Jm);
end
sc = 0.7*(1 + d.gam*D);
lt = 0.3*X + 0.5*D + d.qc*(X.^2 - 1) + sc .* e;
v = sqrt(0.35)*randn(n, 1) + sqrt(0.65)*randn(n, Jm);
lc = c0 + 0.9*v;
evm = lt <= lc;  ym = min(lt, lc);
y = ym(:);  ev = double(evm(:));
Z = [ones(n*Jm, 1), repmat(D, Jm, 1), X(:)];
cid = repmat((1:n)', Jm, 1);
end

function c0 = calibrate_c0(d, target)
nn = 20000;  rng(99, 'twister');  st = rng;
f = @(c) cens_at(c, d, nn, st) - target;
c0 = fzero(f, [-6 8]);
end
function r = cens_at(c0, d, nn, st)
rng(st);  [~, ~, ev] = gen_data(d, nn, c0);  r = 1 - mean(ev);
end

function q = qtl(x, p)
x = sort(x(:));  pos = (numel(x) - 1) * p + 1;  lo = floor(pos);  hi = ceil(pos);
q = x(lo) + (pos - lo) * (x(hi) - x(lo));
end
