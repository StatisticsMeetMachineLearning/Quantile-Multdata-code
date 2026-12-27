% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: Appendix B
% PRODUCES: Yin-Cai comparison (Tables 24-26), marginal Cox / Weibull AFT comparison (Tables 22-23), sample-size scaling (Table 10), figure data (Figures 6-8), SOLVD-calibrated design (Table 4, Figure 2)
% Simulated data only. Edit nothing: the program changes into its own folder.
%
% One command:  run_remaining
% Re-runs, on the common grid tau = 0, 0.025, ..., (same as the rest of the paper), everything that was still on the old grid 0.05, and adds small samples.
% Needs only cqr_fit_path.m in the same folder (Optimization Toolbox, Parallel Computing Toolbox).  About 10-14 hours on 12 workers (less with more workers: it uses all logical processors) (my estimate; not timed).
% If it stops, start the same command again: finished chunks are kept (folder remaining_results) and skipped.
% Blocks (results are printed while they run and written to remaining_results as csv files):
%   1  yc        Yin-Cai comparison, 7 censoring scenarios, proposed + Yin-Cai pooled + Yin-Cai stratified   -> yc_summary.csv
%   2  compare   Table 7: proposed vs Cox vs Weibull AFT, 3 scenarios                                       -> compare_summary.csv
%   3  scaling   n = 100, 200, 400 (cluster, member-wise, cluster bootstrap) and nested n = 2500            -> scaling_summary.csv
%   4  small     n = 30, 50, 100 clusters with 50% censoring                                                -> small_summary.csv
%   6  coxvary   marginal Cox vs quantile model when the effect varies with tau (gamma = 0, 0.5, 0.8)    -> coxvary_summary.csv
%   7  multi     five covariates (six coefficients)                                                       -> multi_summary.csv
%   8  solvd     trial-like design (rho = 0.3, 0.6, 0.9; alternative and null), grid 0.025                -> solvd_summary.csv
%   5  figdata   per-sample estimates and standard errors for the figures (nested 35%/65% censoring, varying slope) -> figdata.mat
% Output: yc_summary.csv, compare_summary.csv, scaling_summary.csv, small_summary.csv, coxvary_summary.csv, multi_summary.csv, solvd_summary.csv, figdata.mat.
cd(fileparts(mfilename('fullpath')));
outdir = 'remaining_results';  if ~exist(outdir, 'dir'), mkdir(outdir); end
diary(fullfile(outdir, 'remaining_log.txt'));
nlog = double(java.lang.Runtime.getRuntime().availableProcessors());      % logical processors
try, nphys = feature('numcores'); catch, nphys = max(1, round(nlog / 2)); end   % physical cores
memGB = 16;  try, [~, sy] = memory; memGB = sy.PhysicalMemory.Available / 2^30; catch, end   % free memory now (Windows)
GBper = 2.5;                                                                   % memory one worker needs in the heavy blocks (n = 2500 and n = 2569)
nw = max(1, min([round(1.5 * nphys), nlog, 32]));  B = 50;  step = 0.025;   % 1.5 x physical cores (hyper-threads help a little)                             % pool = physical cores; light blocks use all of it
fprintf('This computer: %d logical processors, %d physical cores, %.1f GB free memory.\n', nlog, nphys, memGB);
fprintf('Pool: %d workers (1.5 x physical cores, at most the logical processors).  Light blocks (n = 200) use all of them; heavy blocks (n = 2500, 2569) use at most 0.85*free memory/%.1f GB of them at a time.\n', nw, GBper);
% nw = 12;     % <- remove the first % to force a number of workers
delete(gcp('nocreate'));
pc = parcluster('Processes');  if pc.NumWorkers < nw, pc.NumWorkers = nw; end
parpool(pc, nw);
T0 = tic;
z = @(tau) -sqrt(2) * erfcinv(2 * tau);

%% ================= 1. Yin-Cai and Yu-Xiang-Jeong designs (proposed estimator on the grid 0.025) =================
scens = {'indep', 'xpos', 'xneg', 'dbin', 'dw3', 'xw3', 'xw5'};
ycrows = {};
for s = 1:numel(scens)
    sc = scens{s};  c0 = calibrate_c0(sc, 0.35);
    fprintf('\n=== [1 yc] scenario %s (c0 = %.3f): 500 samples, B = %d ===\n', sc, c0, B);
    res = run_chunks(['yc40k_' sc], 500, @(r) yc_rep(sc, s, r, c0, B, 200, step), outdir, nw, @(rs) yc_show(rs, sc));
    ycrows = [ycrows; yc_summary(res, sc)];   %#ok<AGROW>
    Tyc = cell2table(ycrows, 'VariableNames', {'scenario', 'method', 'tau', 'coef', 'truth', 'nrep', 'bias', 'ESD', 'SE_over_ESD', 'CP'});
    writetable(Tyc, fullfile(outdir, 'yc_summary.csv'));
    fprintf('  elapsed %.1f h\n', toc(T0) / 3600);
end

%% ================= 2. Table 7: quantile regression vs Cox vs Weibull AFT =================
cn = {'null', 'loc', 'cross'};  ab = [0 0; 0.5 0; 0 0.4];
cmprows = {};
for sc = 1:3
    a_ = ab(sc, 1);  g_ = ab(sc, 2);
    fprintf('\n=== [2 compare] scenario %s: calibrating and computing the pseudo-true values of Cox and AFT (1-3 min) ===\n', cn{sc});
    c0 = calibrate_cmp(a_, g_, 0.6, 0.35);
    rng(2024 + sc, 'twister');  [Zb, yb, evb] = gen_cmp(50000, a_, g_, 0.6, c0);
    bcox = coxphfit(Zb(:, 2:3), exp(yb), 'Censoring', 1 - evb);  tcox = bcox(1);
    thb = aft_fit(Zb, yb, evb, ones(numel(yb), 1), []);  taft = thb(2);
    fprintf('  pseudo-true: Cox %.3f, AFT %.3f\n', tcox, taft);
    res = run_chunks(['cmp_' cn{sc}], 200, @(r) cmp_rep(200, a_, g_, 0.6, c0, B, 100, 7, sc, r, step), outdir, nw, @(rs) cmp_show(rs, a_, g_, tcox, taft));
    cmprows = [cmprows; cmp_summary(res, cn{sc}, a_, g_, tcox, taft)];   %#ok<AGROW>
    Tc = cell2table(cmprows, 'VariableNames', {'scenario', 'method', 'nrep', 'target', 'mean_est', 'ESD', 'mean_SE', 'reject_rate', 'coverage'});
    writetable(Tc, fullfile(outdir, 'compare_summary.csv'));
    fprintf('  elapsed %.1f h\n', toc(T0) / 3600);
end

%% ================= 3. Number of clusters: cluster multiplier, member-wise multiplier, cluster bootstrap =================
scrows = {};
cg = calib(@(nn, c) gen_grid(nn, 0.9, 1, c, 0, 0), 0.30);
grid7 = round((0:step:0.7)', 10);  tr7 = [0.7 * z(grid7), 0.5 * ones(size(grid7))];
for n = [100 200 400]
    fprintf('\n=== [3 scaling] two-member design (rho_y, rho_x) = (0.9, 1), n = %d: 500 samples, B = %d for each of C, M, BS ===\n', n, B);
    res = run_chunks(sprintf('scal_n%d', n), 500, @(r) gen_rep(@(nn) gen_grid(nn, 0.9, 1, cg, 0, 0), n, grid7, B, 1, 30 + n, r), outdir, nw, @(rs) scal_show(rs, grid7, tr7, 2));
    scrows = [scrows; scal_summary(res, sprintf('grid_n%d', n), n, grid7, tr7, 2, {'Slope'}, [0.25 0.5])];   %#ok<AGROW>
    if n == 200, res200 = res; end
    writetable(cell2table(scrows, 'VariableNames', scal_names()), fullfile(outdir, 'scaling_summary.csv'));
    fprintf('  elapsed %.1f h\n', toc(T0) / 3600);
end
cn5 = calib(@(nn, c) gen_nested(nn, 0.9, c), 0.5);
trN = truth_nested(grid7, 0.9);
fprintf('\n=== [3 scaling] nested design rho = 0.9, 50%% censoring, n = 2500: 100 samples, B = %d for each of C, M, BS ===\n', B);
res = run_chunks('scal_nested', 100, @(r) gen_rep(@(nn) gen_nested(nn, 0.9, cn5), 2500, grid7, B, 1, 99, r), outdir, nw, @(rs) scal_show(rs, grid7, trN, 4));
scrows = [scrows; scal_summary(res, 'nested_rho0.9_c0.5', 2500, grid7, trN, [2 4], {'Treatment', 'Interaction'}, [0.25 0.5])];
resNest5 = res;
writetable(cell2table(scrows, 'VariableNames', scal_names()), fullfile(outdir, 'scaling_summary.csv'));
fprintf('  elapsed %.1f h\n', toc(T0) / 3600);

%% ================= 4. Small samples with 50% censoring =================
smrows = {};
grid5 = round((0:step:0.5)', 10);  tr5 = [0.7 * z(grid5), 0.5 * ones(size(grid5))];
c05 = calib(@(nn, c) gen_robust(nn, 2, 'indep', c), 0.50);
for n = [30 50 100]
    fprintf('\n=== [4 small] n = %d clusters of two members, 50%% censoring, (rho_y, rho_x) = (0.9, 1): 500 samples, B = %d ===\n', n, B);
    res = run_chunks(sprintf('small_n%d', n), 500, @(r) gen_rep(@(nn) gen_robust(nn, 2, 'indep', c05), n, grid5, B, 0, 500 + n, r), outdir, nw, @(rs) scal_show(rs, grid5, tr5, 2));
    smrows = [smrows; scal_summary(res, sprintf('small_n%d_cens50', n), n, grid5, tr5, 2, {'Slope'}, [0.25 0.5])];   %#ok<AGROW>
    writetable(cell2table(smrows, 'VariableNames', scal_names()), fullfile(outdir, 'small_summary.csv'));
    fprintf('  elapsed %.1f h\n', toc(T0) / 3600);
end

%% ================= 6. Marginal Cox model against the quantile model when the effect of D varies with tau =================
cvrows = {};
for gam = [0 0.5 0.8]
    fprintf('\n=== [6 coxvary] gamma = %g, n = 200, J = 2, 500 samples ===\n', gam);
    c0 = calibrate_cv(gam, 0.35);
    rng(777, 'twister');  [Zb, yb, evb, cidb] = gen_cv(12000, gam, c0);
    bps = cox_fit_cluster(Zb(:, 2:3), yb, evb, cidb);  bps = bps(:)';
    fprintf('  pseudo-true log hazard ratios (D, X): %.3f %.3f\n', bps);
    res = run_chunks(sprintf('coxv2_g%g', gam), 500, @(r) cv_rep(gam, c0, r, step), outdir, nw, @(rs) cv_show(rs, gam, bps));
    cvrows = [cvrows; cv_summary(res, gam, bps)];   %#ok<AGROW>
    writetable(cell2table(cvrows, 'VariableNames', {'gamma', 'item', 'tau_or_coef', 'true_or_pseudotrue', 'mean_est', 'ESD', 'mean_SE', 'CP', 'bias', 'RMSE', 'nrep'}), fullfile(outdir, 'coxvary_summary.csv'));
    fprintf('  elapsed %.1f h\n', toc(T0) / 3600);
end

%% ================= 7. More covariates: D and four member-level covariates (six coefficients) =================
fprintf('\n=== [7 multi] n = 200 clusters of two members, five covariates, 500 samples, B = %d ===\n', B);
cm = calib(@(nn, c) gen_multi(nn, c), 0.30);
trM = [0.7 * z(grid5), repmat([0.5 0.3 0.2 -0.2 0.1], numel(grid5), 1)];
res = run_chunks('multi_grid05', 500, @(r) gen_rep(@(nn) gen_multi(nn, cm), 200, grid5, B, 0, 1100, r), outdir, nw, @(rs) scal_show(rs, grid5, trM, 2));
mrows = scal_summary(res, 'five_covariates_n200', 200, grid5, trM, 2:6, {'D', 'X1', 'X2', 'X3', 'X4'}, [0.25 0.5]);
writetable(cell2table(mrows, 'VariableNames', scal_names()), fullfile(outdir, 'multi_summary.csv'));
fprintf('  elapsed %.1f h\n', toc(T0) / 3600);

%% ================= 8. Trial-like (SOLVD-like) design on the grid 0.025 (simulated data only) =================
sjobs = {0.6, 1, 300; 0.6, 0, 300; 0.3, 1, 200; 0.9, 1, 200};      % {rho, scenario (1 alternative, 0 null), samples}
gridS = round((0:step:0.30)', 10);  sorows = {};
for j = 1:size(sjobs, 1)
    rho = sjobs{j, 1};  scn = sjobs{j, 2};  Rj = sjobs{j, 3};
    fprintf('\n=== [8 solvd] rho = %g, %s scenario, n = 2569, %d samples, B = %d ===\n', rho, ternary(scn == 1, 'alternative', 'null'), Rj, B);
    P = calibrate_solvd(rho, scn);  trS = truth_solvd(gridS, rho, P);
    res = run_chunks(sprintf('solvd_rho%g_s%d', rho, scn), Rj, @(r) gen_rep(@(nn) solvd_pack(nn, rho, P), 2569, gridS, B, 0, 1200 + 10 * j, r), outdir, nw, @(rs) scal_show(rs, gridS, trS, 4));
    sorows = [sorows; solvd_summary(res, rho, scn, gridS, trS)];   %#ok<AGROW>
    writetable(cell2table(sorows, 'VariableNames', {'rho', 'scenario', 'tau', 'coef', 'truth', 'nrep', 'bias', 'ESD', 'ASE_C', 'ASE_M', 'CP_C', 'CP_M', 'reject_C', 'reject_M'}), fullfile(outdir, 'solvd_summary.csv'));
    fprintf('  elapsed %.1f h\n', toc(T0) / 3600);
end

%% ================= 5. Per-sample data for the figures (estimates and standard errors of every sample) =================
% The designs of Section 4.2 again, saved per sample: nested designs with 35%% and 65%% censoring (n = 2500, 100 samples) and the two varying-slope designs (500 samples).
% The two-member design with (0.9, 1) and the nested design with 50%% censoring are taken from block 3.
fd = struct();
fd.grid_ry0_9_rx1 = pack_fd(res200, grid7, tr7);
fd.nested_rho0_9_c0_5 = pack_fd(resNest5, grid7, trN);
for cr = [0.35 0.65]
    fprintf('\n=== [5 figdata] nested design rho = 0.9, %g%% censoring, n = 2500: 100 samples, B = %d ===\n', 100 * cr, B);
    cnn = calib(@(nn, c) gen_nested(nn, 0.9, c), cr);
    res = run_chunks(sprintf('fig_nested_c%g', cr), 100, @(r) gen_rep(@(nn) gen_nested(nn, 0.9, cnn), 2500, grid7, B, 0, 700 + round(100 * cr), r), outdir, nw, @(rs) scal_show(rs, grid7, trN, 4));
    fd.(sprintf('nested_rho0_9_c0_%d', round(100 * cr))) = pack_fd(res, grid7, trN);
    fprintf('  elapsed %.1f h\n', toc(T0) / 3600);
end
trH = [0.7 * z(grid7), 0.3 + 0.4 * z(grid7)];
for ry = [0.6 0.9]
    fprintf('\n=== [5 figdata] varying-slope design, rho_y = %g, n = 200: 500 samples, B = %d ===\n', ry, B);
    ch = calib(@(nn, c) gen_grid(nn, ry, 0.5, c, 1, 0), 0.30);
    res = run_chunks(sprintf('fig_het_ry%g', ry), 500, @(r) gen_rep(@(nn) gen_grid(nn, ry, 0.5, ch, 1, 0), 200, grid7, B, 0, 800 + round(10 * ry), r), outdir, nw, @(rs) scal_show(rs, grid7, trH, 2));
    fd.(sprintf('het_ry0_%d_rx0_5', round(10 * ry))) = pack_fd(res, grid7, trH);
    fprintf('  elapsed %.1f h\n', toc(T0) / 3600);
end
save(fullfile(outdir, 'figdata.mat'), '-struct', 'fd', '-v7');
fprintf('\nALL DONE in %.1f hours. Send all csv files and figdata.mat in %s\n', toc(T0) / 3600, fullfile(pwd, outdir));
diary off;

% =====================================================================================================
%  generic chunked parallel runner (resumes from saved chunks)
% =====================================================================================================
function res = run_chunks(name, R, fn, outdir, nw, showfn)
% Dynamic scheduling: every sample is a separate job, a free worker takes the next one at once, so no worker waits for the others.
% Results are saved every two minutes (resume: just run again); progress, estimated time left and running results are printed.
CK = 48;  nch = ceil(R / CK);  res = cell(R, 1);
for c = 1:nch                                         % results of earlier runs (chunk files)
    rs = (c - 1) * CK + 1 : min(c * CK, R);
    f = fullfile(outdir, sprintf('%s_chunk%03d.mat', name, c));
    if exist(f, 'file'), S = load(f); if numel(S.rc) == numel(rs), res(rs) = S.rc; end, end
end
fx = fullfile(outdir, [name '_extra.mat']);
if exist(fx, 'file'), S = load(fx); ix = find(~cellfun(@isempty, S.res)); res(ix) = S.res(ix); end
todo = find(cellfun(@isempty, res));
if isempty(todo)
    fprintf('  %s: already finished (%d samples)\n', name, R);  if ~isempty(showfn), showfn(res); end
    return;
end
fprintf('  %s: %d of %d samples still to run on %d workers\n', name, numel(todo), R, nw);
fs = @(r) safe_call(fn, r);
pool = gcp;  cc = nw;
heavy = ~isempty(regexp(name, '^(scal_nested|fig_nested|solvd)', 'once'));
if heavy
    memGB = 16;  try, [~, sy] = memory; memGB = sy.PhysicalMemory.Available / 2^30; catch, end
    cc = nw;   % memory is not limited: all workers run
    fprintf('    heavy block: %.1f GB free memory, %d samples at a time\n', memGB, cc);
end
act = parallel.FevalFuture.empty;  aidx = [];  nxt = 1;
cl = onCleanup(@() cancel(act));                       % Ctrl-C stops the running jobs
t0 = tic;  ndone = 0;  tp = tic;  ts = tic;  tshow = tic;  nfail = 0;
while ndone < numel(todo)
    while numel(act) < cc && nxt <= numel(todo)         % keep cc jobs in flight: a free worker gets the next sample at once
        act(end+1) = parfeval(pool, fs, 1, todo(nxt));  aidx(end+1) = nxt;  nxt = nxt + 1;   %#ok<AGROW>
    end
    [k, val] = fetchNext(act, 20);
    if ~isempty(k)
        j = aidx(k);  res{todo(j)} = val;  ndone = ndone + 1;
        act(k) = [];  aidx(k) = [];
        if isstruct(val) && isfield(val, 'err'), nfail = nfail + 1; if nfail <= 3, fprintf('    sample %d failed: %s\n', todo(j), val.err); end, end
    end
    if toc(tp) >= 60 || ndone == numel(todo)
        el = toc(t0);  left = el / max(ndone, 1) * (numel(todo) - ndone);
        fprintf('  %s: %d/%d samples done (%.0f%%), elapsed %.1f min, about %.1f min left   [%s]\n', name, R - numel(todo) + ndone, R, 100 * (R - numel(todo) + ndone) / R, el / 60, left / 60, datestr(now + left / 86400, 'dd mmm HH:MM'));
        tp = tic;
    end
    if toc(ts) >= 120 || ndone == numel(todo), save(fx, 'res', '-v7');  ts = tic; end
    if ~isempty(showfn) && (toc(tshow) >= 600 || ndone == numel(todo))
        showfn(res(~cellfun(@isempty, res)));  tshow = tic;
    end
end
if nfail > 0, fprintf('  %s: %d samples failed and are excluded\n', name, nfail); end
end

function out = safe_call(fn, r)
try
    out = fn(r);
catch ME
    out = struct('ok', false, 'err', ME.message);
end
end

function v = okres(res)
v = res(~cellfun(@isempty, res));
v = v(cellfun(@(s) isstruct(s) && isfield(s, 'ok') && s.ok, v));
if ~isempty(v), v = [v{:}]; v = v(:); end   % struct array, so that v.est etc. work
end

% =====================================================================================================
%  block 1: Yin-Cai comparison
% =====================================================================================================
function out = yc_rep(scen, sid, r, c0, B, n, step)
out = struct('ok', false);
TAUS = [0.25 0.5];
grid = round((0:step:0.5)', 10);  G = numel(grid);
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
out.ok = true;  out.est = cat(3, estQ, estY, estS);  out.se = cat(3, seQ, seY, seS);   % 2 x 3 x 3 (tau, coef, method)
end

function tr = yc_truth(taus)
tr = [0.7 * (-sqrt(2) * erfcinv(2 * taus(:))), 0.5 * ones(numel(taus), 1), 0.3 * ones(numel(taus), 1)];
end

function rows = yc_summary(res, sc)
v = okres(res);  nrep = numel(v);  rows = {};
TAUS = [0.25 0.5];  tr = yc_truth(TAUS);  meth = {'Proposed', 'YinCai', 'YinCai_strat'};  cf = {'Intercept', 'D', 'X'};
E = cat(4, v.est);  S = cat(4, v.se);        % 2 x 3 x 3 x nrep
for k = 1:2
    for p = 1:3
        for q = 1:3
            e = squeeze(E(k, p, q, :));  se = squeeze(S(k, p, q, :));  t = tr(k, p);
            rows(end+1, :) = {sc, meth{q}, TAUS(k), cf{p}, t, nrep, mean(e) - t, std(e), mean(se) / std(e), mean(abs(e - t) <= 1.96 * se)};   %#ok<AGROW>
        end
    end
end
end

function yc_show(res, sc)
v = okres(res);  if isempty(v), return; end
E = cat(4, v.est);  S = cat(4, v.se);  tr = yc_truth(0.5);  pc = [2 3];  cf = {'D', 'X'};
fprintf('    running (%s, %d samples, tau = 0.5):   method      coef   bias    ESD   SE/ESD   CP\n', sc, numel(v));
meth = {'Proposed', 'YinCai', 'YinCai_strat'};
for q = 1:3
    for ii = 1:2
        p = pc(ii);  e = squeeze(E(2, p, q, :));  se = squeeze(S(2, p, q, :));
        fprintf('                                           %-13s %-3s %7.3f %6.3f %6.2f  %.3f\n', meth{q}, cf{ii}, mean(e) - tr(p), std(e), mean(se) / std(e), mean(abs(e - tr(p)) <= 1.96 * se));
    end
end
end

% =====================================================================================================
%  block 2: Table 7
% =====================================================================================================
function out = cmp_rep(n, a, g, rho, c0, Bq, Bc, seed, sc, r, step)
out = struct('ok', false);
TAUS = [0.25 0.5];  grid = round((0:step:0.5)', 10);  G = numel(grid);
idx = arrayfun(@(t) find(abs(grid - t) < 1e-9, 1), TAUS);
rng(seed*100000 + 1000*sc + r, 'twister');
[Z, y, ev, cid] = gen_cmp(n, a, g, rho, c0);
[e0, nok] = cqr_fit_path(Z, y, ev, ones(2*n, 1), grid);
if nok < G, return; end
Q = e0(idx, 2)';
rng(seed*100000 + 1000*sc + 50000 + r, 'twister');
QSE = nan(1, 2, 2);
for s = 1:2
    Rm = nan(Bq, 2);  nv = 0;
    for b = 1:Bq
        if s == 1, wc = -log(rand(n, 1));  w = wc(cid); else, w = -log(rand(2*n, 1)); end
        [e2, nk2] = cqr_fit_path(Z, y, ev, w, grid);
        if nk2 == G, nv = nv + 1;  Rm(nv, :) = e2(idx, 2)'; end
    end
    if nv < 10, return; end
    QSE(1, :, s) = std(Rm(1:nv, :), 0, 1);
end
t = exp(y);  Xc = Z(:, 2:3);  CX = nan(1, 3);  AF = nan(1, 2);
try
    [bc, ~, ~, st] = coxphfit(Xc, t, 'Censoring', 1 - ev);
    bb = nan(Bc, 1);
    for b = 1:Bc
        cnt = accumarray(randi(n, n, 1), 1, [n 1]);  fr = cnt(cid);  kp = fr > 0;
        try, bq = coxphfit(Xc(kp, :), t(kp), 'Censoring', 1 - ev(kp), 'Frequency', fr(kp));  bb(b) = bq(1); catch, end
    end
    CX = [bc(1), st.se(1), std(bb, 'omitnan')];
catch
end
try
    th0 = aft_fit(Z, y, ev, ones(2*n, 1), []);
    abv = nan(Bc, 1);
    for b = 1:Bc
        cnt = accumarray(randi(n, n, 1), 1, [n 1]);  fr = cnt(cid);
        tb = aft_fit(Z, y, ev, fr, th0);  abv(b) = tb(2);
    end
    AF = [th0(2), std(abv, 'omitnan')];
catch
end
out.ok = true;  out.Q = Q;  out.QSE = QSE;  out.CX = CX;  out.AF = AF;
end

function rows = cmp_summary(res, scn, a, g, tcox, taft)
v = okres(res);  nrep = numel(v);  rows = {};  TAUS = [0.25 0.5];
Q = cat(1, v.Q);  QSE = cat(1, v.QSE);  CX = cat(1, v.CX);  AF = cat(1, v.AF);
tq = a + g * (-sqrt(2) * erfcinv(2 * TAUS));
nm = {'cluster', 'member-wise'};
for j = 1:2
    for s = 1:2
        e = Q(:, j);  se = QSE(:, j, s);
        rows(end+1, :) = {scn, sprintf('QR %s tau=%.2f', nm{s}, TAUS(j)), nrep, tq(j), mean(e), std(e), mean(se), mean(abs(e ./ se) > 1.96), mean(abs(e - tq(j)) <= 1.96 * se)};   %#ok<AGROW>
    end
end
ok = ~isnan(CX(:, 1));  e = CX(ok, 1);
rows(end+1, :) = {scn, 'Cox model-based SE', sum(ok), tcox, mean(e), std(e), mean(CX(ok, 2)), mean(abs(e ./ CX(ok, 2)) > 1.96), mean(abs(e - tcox) <= 1.96 * CX(ok, 2))};
rows(end+1, :) = {scn, 'Cox cluster bootstrap SE', sum(ok), tcox, mean(e), std(e), mean(CX(ok, 3)), mean(abs(e ./ CX(ok, 3)) > 1.96), mean(abs(e - tcox) <= 1.96 * CX(ok, 3))};
ok = ~isnan(AF(:, 1));  e = AF(ok, 1);
rows(end+1, :) = {scn, 'Weibull AFT cluster bootstrap SE', sum(ok), taft, mean(e), std(e), mean(AF(ok, 2)), mean(abs(e ./ AF(ok, 2)) > 1.96), mean(abs(e - taft) <= 1.96 * AF(ok, 2))};
end

function cmp_show(res, a, g, tcox, taft)
v = okres(res);  if isempty(v), return; end
Q = cat(1, v.Q);  QSE = cat(1, v.QSE);  CX = cat(1, v.CX);  AF = cat(1, v.AF);
tq = a + g * (-sqrt(2) * erfcinv(2 * [0.25 0.5]));
ok = ~isnan(CX(:, 1));  oa = ~isnan(AF(:, 1));
fprintf('    running (%d samples): QR cluster tau=.25 est %.3f cover %.3f | tau=.5 est %.3f cover %.3f | Cox est %.3f cover model %.3f boot %.3f | AFT est %.3f cover %.3f\n', numel(v), ...
    mean(Q(:, 1)), mean(abs(Q(:, 1) - tq(1)) <= 1.96 * QSE(:, 1, 1)), mean(Q(:, 2)), mean(abs(Q(:, 2) - tq(2)) <= 1.96 * QSE(:, 2, 1)), ...
    mean(CX(ok, 1)), mean(abs(CX(ok, 1) - tcox) <= 1.96 * CX(ok, 2)), mean(abs(CX(ok, 1) - tcox) <= 1.96 * CX(ok, 3)), mean(AF(oa, 1)), mean(abs(AF(oa, 1) - taft) <= 1.96 * AF(oa, 2)));
end

% =====================================================================================================
%  blocks 3 and 4: generic design with cluster multiplier, member-wise multiplier and (optional) cluster bootstrap
% =====================================================================================================
function out = gen_rep(genf, n, grid, B, withBS, jid, r)
out = struct('ok', false);
rng(mod(20261216 * 7 + jid * 7919 + r * 13, 2^32 - 2), 'twister');
d = genf(n);
Z = d.Z;  y = d.y;  ev = d.ev;  cid = d.cid;  m = numel(y);  G = numel(grid);  P = size(Z, 2);
[est, ok] = cqr_fit_path(Z, y, ev, ones(m, 1), grid);
if ok < G, return; end
out.est = est;  out.sd = nan(G, P, 3);
for s = 1:(2 + withBS)
    Rm = nan(B, G, P);  nv = 0;
    for b = 1:B
        switch s
            case 1, wc = -log(rand(n, 1));  w = wc(cid);
            case 2, w = -log(rand(m, 1));
            case 3, wc = accumarray(randi(n, n, 1), 1, [n 1]);  w = wc(cid);
        end
        [e2, ok2] = cqr_fit_path(Z, y, ev, w, grid);
        if ok2 == G, nv = nv + 1;  Rm(nv, :, :) = reshape(e2, 1, G, P); end
    end
    if nv < 10, return; end
    out.sd(:, :, s) = reshape(std(Rm(1:nv, :, :), 0, 1), G, P);
end
out.ok = true;
end

function names = scal_names()
names = {'config', 'n', 'tau', 'coef', 'truth', 'nrep', 'ESD', 'ASE_C', 'ASE_M', 'ASE_BS', 'CP_C', 'CP_M', 'CP_BS', 'bias'};
end

function rows = scal_summary(res, cfg, n, grid, tr, KC, cnames, taus)
v = okres(res);  nrep = numel(v);  rows = {};
E = cat(3, v.est);  S = cat(4, v.sd);        % G x P x nrep ; G x P x 3 x nrep
for q = 1:numel(KC)
    k = KC(q);
    for tau = taus
        g = find(abs(grid - tau) < 1e-9, 1);
        e = squeeze(E(g, k, :));  t = tr(g, k);  esd = std(e);
        sc = squeeze(S(g, k, 1, :));  sm = squeeze(S(g, k, 2, :));  sb = squeeze(S(g, k, 3, :));
        cpb = NaN;  asb = NaN;
        if ~all(isnan(sb)), cpb = mean(abs(e - t) <= 1.96 * sb);  asb = mean(sb) / esd; end
        rows(end+1, :) = {cfg, n, tau, cnames{q}, t, nrep, esd, mean(sc) / esd, mean(sm) / esd, asb, mean(abs(e - t) <= 1.96 * sc), mean(abs(e - t) <= 1.96 * sm), cpb, mean(e) - t};   %#ok<AGROW>
    end
end
end

function scal_show(res, grid, tr, k)
v = okres(res);  if isempty(v), return; end
E = cat(3, v.est);  S = cat(4, v.sd);  ts = 0.5;  if max(grid) < 0.5 - 1e-9, ts = 0.25; end   % tau shown (the trial-like grid stops at 0.30)
g = find(abs(grid - ts) < 1e-9, 1);  if isempty(g), return; end
e = squeeze(E(g, k, :));  t = tr(g, k);  sc = squeeze(S(g, k, 1, :));  sm = squeeze(S(g, k, 2, :));  sb = squeeze(S(g, k, 3, :));
fprintf('    running (%d samples, %d failed paths so far excluded), coef %d at tau = %.2f: bias %.3f ESD %.3f | ASE C %.3f M %.3f BS %.3f | CP C %.3f M %.3f BS %.3f\n', numel(v), numel(res) - numel(v), k, ts, ...
    mean(e) - t, std(e), mean(sc), mean(sm), mean(sb), mean(abs(e - t) <= 1.96 * sc), mean(abs(e - t) <= 1.96 * sm), mean(abs(e - t) <= 1.96 * sb));
end

% =====================================================================================================
%  helpers (copied from the earlier programs)
% =====================================================================================================
function d = pack(Z, y, ev, cid, bw)
d.Z = Z;  d.y = y;  d.ev = ev;  d.cid = cid;  d.bw = bw;
end

function d = gen_grid(n, ry, rx, c0, het, unit)
% two members per cluster; rows interleaved (cluster 1 member 1, cluster 1 member 2, cluster 2 ...)
u = randn(n, 1);  v = randn(n, 2);
X = sqrt(rx) * u + sqrt(1 - rx) * v;
zz = randn(n, 1);  w = randn(n, 2);
e = sqrt(ry) * zz + sqrt(1 - ry) * w;
if het
    X = 0.5 * erfc(-X / sqrt(2));
    lt = 0.3 * X + (0.7 + 0.4 * X) .* e;
else
    lt = 0.5 * X + 0.7 * e;
end
lc = c0 + randn(n, 2);
T = exp(lt);  C = exp(lc);
if unit > 0, T = ceil(T / unit) * unit;  C = ceil(C / unit) * unit; end
ym = log(min(T, C));  evm = double(T <= C);
Z = [ones(2*n, 1), reshape(X.', [], 1)];
d = pack(Z, reshape(ym.', [], 1), reshape(evm.', [], 1), repelem((1:n)', 2), ones(2*n, 1));
end

function d = gen_nested(n, rho, c0)
trt = double(rand(n, 1) < 0.5);
z1 = randn(n, 1);  z2 = randn(n, 1);
e1 = z1;  e2 = rho * z1 + sqrt(1 - rho^2) * z2;
[lt1, lt2] = lt_nested(trt, e1, e2);
lc = c0 + randn(n, 1);
t = [trt; trt];  ty = [zeros(n, 1); ones(n, 1)];
Z = [ones(2*n, 1), t, ty, t .* ty];
y = [min(lt1, lc); min(lt2, lc)];  ev = [double(lt1 <= lc); double(lt2 <= lc)];
d = pack(Z, y, ev, [(1:n)'; (1:n)'], ones(2*n, 1));
end

function [lt1, lt2] = lt_nested(trt, e1, e2)
D = 2.2 + 0.10 * trt + 0.8 * e1;
H = 1.8 + 0.25 * trt + 0.8 * e2;
lt1 = min(D, H);  lt2 = D;
end

function d = gen_robust(n, J, scen, c0)
% rho_y = 0.9, rho_x = 1; slope 0.5; five censoring mechanisms
X = repmat(randn(n, 1), 1, J);                                  % rx = 1: the covariate is shared in the cluster
e = sqrt(0.9) * randn(n, 1) + sqrt(0.1) * randn(n, J);
lt = 0.5 * X + 0.7 * e;
E = randn(n, J);
switch scen
    case 'indep',  xi = E;
    case 'covdep', xi = 0.5 * X + E;
    case 'shared', xi = sqrt(0.5) * randn(n, 1) + sqrt(0.5) * E;
    case 'inf03',  xi = 0.3 * e + sqrt(1 - 0.09) * E;
    case 'inf06',  xi = 0.6 * e + sqrt(1 - 0.36) * E;
end
lc = c0 + xi;
Z = [ones(n*J, 1), reshape(X.', [], 1)];
d = pack(Z, reshape(min(lt, lc).', [], 1), reshape(double(lt <= lc).', [], 1), repelem((1:n)', J), ones(n*J, 1));
end

function c0 = calib(genf, target)
f = @(c) calib_rate(genf, c) - target;
c0 = fzero(f, [-6 10]);
end

function cr = calib_rate(genf, c)
s = rng;  rng(1);
d = genf(30000, c);  rng(s);
cr = 1 - mean(d.ev);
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
    dd = zeros(1, 2);
    for j = 1:2
        a = q{2}(lo, j) + fr * (q{2}(hi, j) - q{2}(lo, j));
        b = q{1}(lo, j) + fr * (q{1}(hi, j) - q{1}(lo, j));
        dd(j) = a - b;
    end
    truth(g, 2) = dd(1);  truth(g, 4) = dd(2) - dd(1);
end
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
f = @(c) cens_at_cmp(c, a, g, rho, n, st) - target;
c0 = fzero(f, [-4 6]);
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

function r = cens_at_cmp(c0, a, g, rho, n, st)
rng(st);  [~, ~, ev] = gen_cmp(n, a, g, rho, c0);  r = 1 - mean(ev);
end


function f = pack_fd(res, grid, tr)
v = okres(res);  S = cat(4, v.sd);
f = struct('grid', grid, 'truth', tr, 'est', cat(3, v.est), 'sdC', squeeze(S(:, :, 1, :)), 'sdM', squeeze(S(:, :, 2, :)));
end

% =====================================================================================================
%  block 6 (Cox against quantile model), block 7 (five covariates), block 8 (trial-like design)
% =====================================================================================================
function [Z, y, ev, cid] = gen_cv(n, gam, c0)
D = double(rand(n, 1) < 0.5);
a = randn(n, 1);  X = sqrt(0.5)*a + sqrt(0.5)*randn(n, 2);
e = sqrt(0.6)*randn(n, 1) + sqrt(0.4)*randn(n, 2);
lt = 0.3*X + 0.5*D + 0.7*(1 + gam*D) .* e;
v = sqrt(0.35)*randn(n, 1) + sqrt(0.65)*randn(n, 2);
lc = c0 + 0.9*v;
evm = lt <= lc;  ym = min(lt, lc);
y = ym(:);  ev = double(evm(:));
Z = [ones(2*n, 1), repmat(D, 2, 1), X(:)];
cid = repmat((1:n)', 2, 1);
end

function c0 = calibrate_cv(gam, target)
st = [];  rng(99, 'twister');  st = rng;
f = @(c) cv_cens(c, gam, st) - target;
c0 = fzero(f, [-6 8]);
end
function r = cv_cens(c0, gam, st)
rng(st);  [~, ~, ev] = gen_cv(20000, gam, c0);  r = 1 - mean(ev);
end

function out = cv_rep(gam, c0, r, step)
out = struct('ok', false);
n = 200;  grid = round((0:step:0.5)', 10);  G = numel(grid);
idx = arrayfun(@(t) find(abs(grid - t) < 1e-9, 1), [0.25 0.5]);
rng(20261214 + 100003 * round(10 * gam + 1) + r, 'twister');
[Z, y, ev, cid] = gen_cv(n, gam, c0);
[e0, nok] = cqr_fit_path(Z, y, ev, ones(numel(y), 1), grid);
if nok < G, return; end
out.qr = e0(idx, 2)';
[b, V, ys, A] = cox_fit_cluster(Z(:, 2:3), y, ev, cid);
ltr = nan(1, 2);  taus = [0.25 0.5];
for i = 1:2
    h = -log(1 - taus(i));
    k0 = find(A >= h, 1);  k1 = find(A >= h * exp(-b(1)), 1);
    if ~isempty(k0) && ~isempty(k1), ltr(i) = ys(k1) - ys(k0); end   % y is log time, so the log time ratio is a difference
end
out.cox = b';  out.coxse = sqrt(diag(V))';  out.ltr = ltr;  out.ok = true;
end

function rows = cv_summary(res, gam, bps)
v = okres(res);  nrep = numel(v);  rows = {};
CX = cat(1, v.cox);  SE = cat(1, v.coxse);  LT = cat(1, v.ltr);  QR = cat(1, v.qr);
cf = {'D', 'X'};
for p = 1:2
    e = CX(:, p);
    rows(end+1, :) = {gam, 'cox_hazard_ratio', cf{p}, bps(p), mean(e), std(e), mean(SE(:, p)), mean(abs(e - bps(p)) <= 1.96 * SE(:, p)), mean(e) - bps(p), sqrt(mean((e - bps(p)).^2)), nrep};   %#ok<AGROW>
end
taus = [0.25 0.5];
for j = 1:2
    t = 0.5 + 0.7 * gam * (-sqrt(2) * erfcinv(2 * taus(j)));
    e = LT(:, j);  ok = ~isnan(e);
    rows(end+1, :) = {gam, 'cox_log_time_ratio', sprintf('tau=%.2f', taus(j)), t, mean(e(ok)), std(e(ok)), NaN, NaN, mean(e(ok)) - t, sqrt(mean((e(ok) - t).^2)), sum(ok)};   %#ok<AGROW>
    e = QR(:, j);
    rows(end+1, :) = {gam, 'quantile_regression', sprintf('tau=%.2f', taus(j)), t, mean(e), std(e), NaN, NaN, mean(e) - t, sqrt(mean((e - t).^2)), nrep};   %#ok<AGROW>
end
end

function cv_show(res, gam, bps)
v = okres(res);  if isempty(v), return; end
CX = cat(1, v.cox);  SE = cat(1, v.coxse);  LT = cat(1, v.ltr);  QR = cat(1, v.qr);
t = 0.5 + 0.7 * gam * (-sqrt(2) * erfcinv(2 * 0.25));
fprintf('    running (%d samples): Cox D est %.3f (pseudo-true %.3f) cover %.3f | tau=.25 true %.3f: Cox log time ratio %.3f, QR %.3f\n', numel(v), mean(CX(:, 1)), bps(1), ...
    mean(abs(CX(:, 1) - bps(1)) <= 1.96 * SE(:, 1)), t, mean(LT(:, 1), 'omitnan'), mean(QR(:, 1)));
end

function d = gen_multi(n, c0)
% D (cluster level) and four member-level covariates, coefficients (0.5, 0.3, 0.2, -0.2, 0.1); errors N(0, 0.7^2) with correlation 0.6 within the cluster
D = double(rand(n, 1) < 0.5);
a = randn(n, 4);  X = zeros(n, 2, 4);
for k = 1:4, X(:, :, k) = sqrt(0.5) * repmat(a(:, k), 1, 2) + sqrt(0.5) * randn(n, 2); end
e = sqrt(0.6) * randn(n, 1) + sqrt(0.4) * randn(n, 2);
beta = [0.3 0.2 -0.2 0.1];
lt = 0.5 * D + 0.7 * e;
for k = 1:4, lt = lt + beta(k) * X(:, :, k); end
v = sqrt(0.35) * randn(n, 1) + sqrt(0.65) * randn(n, 2);
lc = c0 + 0.9 * v;
ym = min(lt, lc);  evm = double(lt <= lc);
Z = [ones(2*n, 1), repmat(D, 2, 1)];
for k = 1:4, xk = X(:, :, k);  Z = [Z, xk(:)]; end   %#ok<AGROW>
d = pack(Z, ym(:), evm(:), repmat((1:n)', 2, 1), ones(2*n, 1));
end

function d = solvd_pack(n, rho, P)
[Z, y, ev] = gen_solvd(n, rho, P);
d = pack(Z, y, ev, [(1:n)'; (1:n)'], ones(2*n, 1));
end

function rows = solvd_summary(res, rho, scn, grid, tr)
v = okres(res);  nrep = numel(v);  rows = {};
E = cat(3, v.est);  S = cat(4, v.sd);  cn = {'Treatment (composite)', 'Death minus composite'};  KC = [2 4];
for q = 1:2
    k = KC(q);
    for tau = [0.10 0.25]
        g = find(abs(grid - tau) < 1e-9, 1);
        e = squeeze(E(g, k, :));  t = tr(g, k);  sc = squeeze(S(g, k, 1, :));  sm = squeeze(S(g, k, 2, :));
        rows(end+1, :) = {rho, ternary(scn == 1, 'alt', 'null'), tau, cn{q}, t, nrep, mean(e) - t, std(e), mean(sc), mean(sm), mean(abs(e - t) <= 1.96 * sc), mean(abs(e - t) <= 1.96 * sm), mean(abs(e) > 1.96 * sc), mean(abs(e) > 1.96 * sm)};   %#ok<AGROW>
    end
end
end

function [beta, V, ys, A] = cox_fit_cluster(Z, y, ev, cid)
% Cox partial likelihood (Breslow, no intercept) with cluster-robust (sandwich) variance.
%   Z (m x p), y time, ev 0/1, cid cluster index 1..n.   Returns beta (p x 1), robust covariance V, the sorted times ys and the
%   Breslow cumulative baseline hazard A at each sorted time (A is nondecreasing).
[ys, o] = sort(y(:));  Zs = Z(o, :);  es = ev(o);  es = es(:);  cs = cid(o);  cs = cs(:);
[m, p] = size(Zs);  beta = zeros(p, 1);
for it = 1:40
    [~, S0, ~, zb, info, grad] = parts(Zs, es, beta);
    step = info \ grad;  beta = beta + step;
    if max(abs(step)) < 1e-9, break; end
end
[r, S0, ~, zb, info] = parts(Zs, es, beta);
a = es ./ S0;  A = cumsum(a);  B = cumsum(a .* zb, 1);
U = es .* (Zs - zb) - r .* (Zs .* A - B);              % score residual of each observation
ncl = max(cs);  Uc = zeros(ncl, p);
for j = 1:p, Uc(:, j) = accumarray(cs, U(:, j), [ncl 1]); end
Ii = inv(info);  V = Ii * (Uc' * Uc) * Ii;
end

function [r, S0, S1, zb, info, grad] = parts(Zs, es, beta)
p = size(Zs, 2);
r = exp(Zs * beta);
S0 = flipud(cumsum(flipud(r)));
S1 = flipud(cumsum(flipud(r .* Zs), 1));
zb = S1 ./ S0;
grad = sum(es .* (Zs - zb), 1)';
info = zeros(p);
for a = 1:p
    for c = a:p
        S2 = flipud(cumsum(flipud(r .* Zs(:, a) .* Zs(:, c))));
        t = sum(es .* (S2 ./ S0 - zb(:, a) .* zb(:, c)));
        info(a, c) = t;  info(c, a) = t;
    end
end
end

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

function r = ternary(c, a, b)
if c, r = a; else, r = b; end
end

