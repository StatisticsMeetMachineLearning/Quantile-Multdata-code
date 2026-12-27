% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: Appendix B
% PRODUCES: unequal cluster sizes with n = 400 and inference (Table 15); coverage of the pseudo-true values of the Cox and Weibull AFT estimators (Tables 22-23)
% Simulated data only.
%
% One command:  run_final_extra
% Two small reruns, in one program (about 45-60 minutes on 12 workers; needs cqr_fit_path.m in the same folder):
%   Part A  Appendix C.5, unequal cluster sizes, n = 400, WITH inference (cluster and member-wise multiplier, B = 50); same 500 samples as before.
%   Part B  Table 7 (comparison with Cox and AFT), all three scenarios: coverage of the target of the Cox and Weibull AFT estimators
%           (their pseudo-true value, computed from 50,000 clusters; n = 200 clusters of two members, 35% censoring, 200 samples, 100 bootstrap resamples).
% Output folder <this folder>\final_extra_results ; output files:
%   (Running results are printed on screen and kept in final_extra_log.txt.)
%   unequal_n400_summary.csv , unequal_n400_bands.csv , cox_aft_summary.csv
cd(fileparts(mfilename('fullpath')));
outdir = 'final_extra_results';  if ~exist(outdir, 'dir'), mkdir(outdir); end
diary(fullfile(outdir, 'final_extra_log.txt'));
R = 500;  B = 50;  seed = 1;  jid = 4;  n = 400;  c0 = 0.85;
step = 0.025;  grid = round((0:step:0.7)', 10);  G = numel(grid);  KC = [2 3];  cn = {'D', 'X'};
z = @(tau) -sqrt(2) * erfcinv(2 * tau);
truth = [0.7 * z(grid), 0.5 * ones(G, 1), 0.3 * ones(G, 1)];
win = find(grid >= 0.2 - 1e-9 & grid <= 0.7 + 1e-9);
if isempty(gcp('nocreate')), parpool; end
res = cell(R, 1);  t0 = tic;
fprintf('Part A: unequal cluster sizes, n = %d, %d samples, B = %d draws per scheme.  Running results are printed after every 50 samples.\n', n, R, B);
gT = find(abs(grid - 0.5) < 1e-9, 1);
for c1 = 1:50:R
    idx = c1:min(c1 + 49, R);
    rc = cell(numel(idx), 1);
    parfor ii = 1:numel(idx)
        rc{ii} = onerep_u(n, c0, B, seed, jid, idx(ii), grid, KC, win);
    end
    res(idx) = rc;
    okk = ~cellfun(@isempty, res(1:idx(end)));  rr = [res{1:idx(end)}];  rr = rr(:)';
    fprintf('\n  [%d/%d samples done, %.1f min elapsed, about %.1f min left]   running results at tau = 0.5:\n', idx(end), R, toc(t0) / 60, toc(t0) / idx(end) * (R - idx(end)) / 60);
    fprintf('  %-5s %8s %8s %7s %7s %7s %6s %6s\n', 'coef', 'truth', 'bias', 'ESD', 'ASE_C', 'ASE_M', 'CP_C', 'CP_M');
    for q = 1:numel(KC)
        k = KC(q);  e = arrayfun(@(s_) s_.est(gT, k), rr)';  trk = truth(gT, k);
        sc_ = arrayfun(@(s_) s_.sdC(gT, k), rr)';  sm_ = arrayfun(@(s_) s_.sdM(gT, k), rr)';
        fprintf('  %-5s %8.3f %8.3f %7.3f %7.3f %7.3f %6.3f %6.3f\n', cn{q}, trk, mean(e) - trk, std(e), mean(sc_), mean(sm_), mean(abs(e - trk) <= 1.96 * sc_), mean(abs(e - trk) <= 1.96 * sm_));
    end
end
ok = ~cellfun(@isempty, res);  fails = R - sum(ok);  res = [res{ok}];  nrep = numel(res);
est = cat(3, res.est);
rows = {};  brows = {};
for q = 1:numel(KC)
    k = KC(q);
    for tau = [0.25 0.5 0.7]
        g = find(abs(grid - tau) < 1e-9, 1);
        tr = truth(g, k);  e = squeeze(est(g, k, :));
        bias = mean(e) - tr;  esd = std(e);
        sc = arrayfun(@(s) s.sdC(g, k), res);  sm = arrayfun(@(s) s.sdM(g, k), res);
        rows(end+1, :) = {'unequal_n400', n, tau, cn{q}, tr, nrep, fails, bias, esd, mean(sc) / esd, mean(sm) / esd, ...
            mean(abs(e - tr) <= 1.96 * sc), mean(abs(e - tr) <= 1.96 * sm)};   %#ok<SAGROW>
    end
    cov = zeros(1, 2);  rej = zeros(1, 2);  nm = {'C', 'M'};
    for s = 1:2
        c = 0;  rj = 0;
        for i = 1:nrep
            dv = abs(res(i).est(win, k) - truth(win, k)) ./ res(i).(['sd' nm{s}])(win, k);
            c = c + (max(dv) <= res(i).(['supt' nm{s}])(q));
            rj = rj + (res(i).(['cst' nm{s}])(q, 1) > res(i).(['cst' nm{s}])(q, 2));
        end
        cov(s) = c / nrep;  rej(s) = rj / nrep;
    end
    brows(end+1, :) = {'unequal_n400', n, cn{q}, cov(1), cov(2), rej(1), rej(2)};   %#ok<SAGROW>
end
Tn = cell2table(rows, 'VariableNames', {'config', 'n', 'tau', 'coef', 'truth', 'nrep', 'fails', 'bias', 'ESD', 'ASE_C_over_ESD', 'ASE_M_over_ESD', 'CP_C', 'CP_M'});
Tb = cell2table(brows, 'VariableNames', {'config', 'n', 'coef', 'simCP_C', 'simCP_M', 'reject_C', 'reject_M'});
writetable(Tn, fullfile(outdir, 'unequal_n400_summary.csv'));
writetable(Tb, fullfile(outdir, 'unequal_n400_bands.csv'));
disp(Tn);  disp(Tb);
fprintf('\nPart A done in %.1f min (%d samples kept, %d failed).\n', toc(t0) / 60, nrep, fails);

%% ---------------- Part B: Cox and Weibull AFT, all three scenarios ----------------
% Target of Cox / AFT = the probability limit of the estimator (pseudo-true value), computed from 50,000 clusters.
rowsB = {};
scn = {'null', 'loc', 'cross'};  ab = [0 0; 0.5 0; 0 0.4];
Rb = 200;  nb = 200;  Bc = 100;  rho = 0.6;  cens = 0.35;  seedB = 7;
for sc = 1:3
    t1 = tic;  a_ = ab(sc, 1);  g_ = ab(sc, 2);
    fprintf('\n=== Part B, scenario %s: calibrating censoring and computing the pseudo-true values (about 1-3 minutes) ...\n', scn{sc});
    c0b = calibrate_cmp(a_, g_, rho, cens);
    rng(2024 + sc, 'twister');  [Zb, yb, evb] = gen_cmp(50000, a_, g_, rho, c0b);
    bcox = coxphfit(Zb(:, 2:3), exp(yb), 'Censoring', 1 - evb);   tcox = bcox(1);
    thb = aft_fit(Zb, yb, evb, ones(numel(yb), 1), []);           taft = thb(2);
    fprintf('\n=== %s: pseudo-true Cox %.3f, AFT %.3f ===\n', scn{sc}, tcox, taft);
    CX = nan(Rb, 3);  AF = nan(Rb, 2);
    fprintf('  %d samples, %d bootstrap resamples each; running coverage printed after every 20 samples\n', Rb, Bc);
    for c1 = 1:20:Rb
        idx = c1:min(c1 + 19, Rb);
        cxc = nan(numel(idx), 3);  afc = nan(numel(idx), 2);
        parfor ii = 1:numel(idx)
            [cxr, afr] = cmp_rep(nb, a_, g_, rho, c0b, Bc, seedB, sc, idx(ii));
            cxc(ii, :) = cxr;  afc(ii, :) = afr;
        end
        CX(idx, :) = cxc;  AF(idx, :) = afc;
        o1 = ~isnan(CX(1:idx(end), 1));  o2 = ~isnan(AF(1:idx(end), 1));
        fprintf('  [%s %d/%d, %.1f min]  Cox est %.3f (target %.3f) cover naive %.3f boot %.3f | AFT est %.3f (target %.3f) cover %.3f\n', scn{sc}, idx(end), Rb, toc(t1) / 60, ...
            mean(CX(o1, 1)), tcox, mean(abs(CX(o1,1) - tcox) <= 1.96*CX(o1,2)), mean(abs(CX(o1,1) - tcox) <= 1.96*CX(o1,3)), ...
            mean(AF(o2, 1)), taft, mean(abs(AF(o2,1) - taft) <= 1.96*AF(o2,2)));
    end
    ok = ~isnan(CX(:, 1));
    rowsB(end+1, :) = {scn{sc}, 'Cox naive', sum(ok), tcox, mean(CX(ok,1)), std(CX(ok,1)), mean(CX(ok,2)), mean(abs(CX(ok,1)./CX(ok,2)) > 1.96), mean(abs(CX(ok,1) - tcox) <= 1.96*CX(ok,2))};   %#ok<SAGROW>
    rowsB(end+1, :) = {scn{sc}, 'Cox cluster-boot', sum(ok), tcox, mean(CX(ok,1)), std(CX(ok,1)), mean(CX(ok,3)), mean(abs(CX(ok,1)./CX(ok,3)) > 1.96), mean(abs(CX(ok,1) - tcox) <= 1.96*CX(ok,3))};   %#ok<SAGROW>
    ok = ~isnan(AF(:, 1));
    rowsB(end+1, :) = {scn{sc}, 'AFT cluster-boot', sum(ok), taft, mean(AF(ok,1)), std(AF(ok,1)), mean(AF(ok,2)), mean(abs(AF(ok,1)./AF(ok,2)) > 1.96), mean(abs(AF(ok,1) - taft) <= 1.96*AF(ok,2))};   %#ok<SAGROW>
    fprintf('  scenario %s done in %.1f min\n', scn{sc}, toc(t1) / 60);
end
Ta = cell2table(rowsB, 'VariableNames', {'scenario', 'method', 'nrep', 'target', 'mean_est', 'ESD', 'mean_SE', 'reject_rate', 'coverage_of_target'});
writetable(Ta, fullfile(outdir, 'cox_aft_summary.csv'));  disp(Ta);
fprintf('\nDONE. Send the three csv files in %s\n', fullfile(pwd, outdir));
diary off;

% ---------------------------------------------------------------------------------------------
function r = onerep_u(n, c0, B, seed, jid, rid, grid, KC, win)
rng(mod(seed * 1000003 + jid * 7919 + rid * 13, 2^32 - 2), 'twister');
d = gen_unequal(n, c0);
Z = d.Z;  y = d.y;  ev = d.ev;  cid = d.cid;  m = numel(y);  G = numel(grid);  P = size(Z, 2);
[est, ok] = cqr_fit_path(Z, y, ev, ones(m, 1), grid);
if ok < G, r = []; return; end
r.est = est;
names = {'C', 'M'};
for s = 1:2
    Rm = nan(B, G, P);  nv = 0;
    for b = 1:B
        if s == 1
            wc = -log(rand(n, 1));  w = wc(cid);
        else
            w = -log(rand(m, 1));
        end
        [e2, ok2] = cqr_fit_path(Z, y, ev, w, grid);
        if ok2 == G, nv = nv + 1; Rm(nv, :, :) = reshape(e2, 1, G, P); end
    end
    Rm = Rm(1:nv, :, :);
    sd = reshape(std(Rm, 0, 1), G, P);
    supt = zeros(1, numel(KC));  cst = zeros(numel(KC), 2);
    for q = 1:numel(KC)
        k = KC(q);
        Rk = reshape(Rm(:, win, k), nv, numel(win));
        dev = (Rk - est(win, k)') ./ sd(win, k)';
        supt(q) = qtl(max(abs(dev), [], 2), 0.95);
        ek = est(win, k)';
        stat = max(abs(ek - mean(ek)));
        Rc = Rk - mean(Rk, 2);
        ref = max(abs(Rc - (ek - mean(ek))), [], 2);
        cst(q, :) = [stat, qtl(ref, 0.95)];
    end
    r.(['sd' names{s}]) = sd;  r.(['supt' names{s}]) = supt;  r.(['cst' names{s}]) = cst;
end
end

function d = gen_unequal(n, c0)
s = 1 + sum(rand(n, 1) > cumsum([0.49 0.34 0.12 0.05]), 2);
Jm = 4;  keep = (1:Jm) <= s;
D = double(rand(n, 1) < 0.5);
X = sqrt(0.5) * repmat(randn(n, 1), 1, Jm) + sqrt(0.5) * randn(n, Jm);
eps_ = sqrt(0.6) * repmat(randn(n, 1), 1, Jm) + sqrt(0.4) * randn(n, Jm);
lt = 0.5 * repmat(D, 1, Jm) + 0.3 * X + 0.7 * eps_;
V = sqrt(0.35) * repmat(randn(n, 1), 1, Jm) + sqrt(0.65) * randn(n, Jm);
lc = c0 + 0.15 * repmat(D, 1, Jm) + 0.9 * V;
yy = min(lt, lc);  ee = double(lt <= lc);
Kv = keep.';  Kv = Kv(:);
Zf = [ones(n*Jm, 1), reshape(repmat(D, 1, Jm).', [], 1), reshape(X.', [], 1)];
cidf = repelem((1:n)', Jm);
y = reshape(yy.', [], 1);  ev = reshape(ee.', [], 1);
d.Z = Zf(Kv, :);  d.y = y(Kv);  d.ev = ev(Kv);  d.cid = cidf(Kv);
end

function q = qtl(x, p)
x = sort(x(:));  pos = (numel(x) - 1) * p + 1;  lo = floor(pos);  hi = ceil(pos);
q = x(lo) + (pos - lo) * (x(hi) - x(lo));
end

function tick(R, t0)
persistent k
if isempty(k), k = 0; end
k = k + 1;
if k == 1 || mod(k, max(1, round(R / 10))) == 0 || k == R
    el = toc(t0);
    fprintf('    sample %d/%d  elapsed %.1f min  remaining ~%.1f min\n', k, R, el / 60, el / k * (R - k) / 60);
end
if k == R, k = []; end
end

% ---------------- Part B functions ----------------
function [cx, af] = cmp_rep(n, a, g, rho, c0, Bc, seed, sc, r)
rng(seed*100000 + 1000*sc + r, 'twister');
[Z, y, ev, cid] = gen_cmp(n, a, g, rho, c0);
rng(seed*100000 + 1000*sc + 50000 + r, 'twister');
cx = [NaN NaN NaN];  af = [NaN NaN];
t = exp(y);  Xc = Z(:, 2:3);
try
    [bc, ~, ~, st] = coxphfit(Xc, t, 'Censoring', 1 - ev);
    bb = nan(Bc, 1);
    for b = 1:Bc
        cnt = accumarray(randi(n, n, 1), 1, [n 1]);  fr = cnt(cid);  kp = fr > 0;
        try, bq = coxphfit(Xc(kp, :), t(kp), 'Censoring', 1 - ev(kp), 'Frequency', fr(kp));  bb(b) = bq(1); catch, end
    end
    cx = [bc(1), st.se(1), std(bb, 'omitnan')];
catch
end
try
    th0 = aft_fit(Z, y, ev, ones(2*n, 1), []);
    abv = nan(Bc, 1);
    for b = 1:Bc
        cnt = accumarray(randi(n, n, 1), 1, [n 1]);  fr = cnt(cid);
        tb = aft_fit(Z, y, ev, fr, th0);  abv(b) = tb(2);
    end
    af = [th0(2), std(abv, 'omitnan')];
catch
end
end

function [Z, y, ev, cid] = gen_cmp(n, a, g, rho, c0)
D = double(rand(n, 1) < 0.5);
z = randn(n, 1);  e = sqrt(rho)*z + sqrt(1 - rho)*randn(n, 2);
X = randn(n, 2);
lt = 0.3*X + (0.7 + g*D) .* e + a*D;
v = sqrt(0.35)*randn(n, 1) + sqrt(0.65)*randn(n, 2);
lc = c0 + 0.9*v;
ev1 = lt <= lc;  y1 = min(lt, lc);
y = [y1(:, 1); y1(:, 2)];  ev = double([ev1(:, 1); ev1(:, 2)]);
Z = [ones(2*n, 1), [D; D], [X(:, 1); X(:, 2)]];
cid = [(1:n)'; (1:n)'];
end

function c0 = calibrate_cmp(a, g, rho, target)
n = 40000;  rng(99, 'twister');  st = rng;
f = @(c) cens_at(c, a, g, rho, n, st) - target;
c0 = fzero(f, [-4 6]);
end
function r = cens_at(c0, a, g, rho, n, st)
rng(st);  [~, ~, ev] = gen_cmp(n, a, g, rho, c0);  r = 1 - mean(ev);
end

function th = aft_fit(Z, y, ev, fr, start)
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
