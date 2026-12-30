% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: Appendix B (additional simulations)
% PRODUCES: pseudo-true values, heteroscedastic errors, censoring mechanisms, number and size of clusters, larger clusters, constant-effect test, heavy censoring, Clayton copula, misspecified model, informative cluster size, gamma frailty, unequal sizes (blocks truth/main/robust/common/frailty/hetero/nonnormal)
% Simulated data only.
%
function T = sim_unified(block, R, B, seed, outdir, planOnly)
% One parallel engine for all simulation designs of the paper (Section 4 and Appendix C), tau grid 0, 0.025, 0.05, ...
%
%   T = sim_unified(block, R, B, seed, outdir, planOnly)
%
%   block   'truth'     pseudo-true values from large censored samples (run FIRST, once; about 1 hour; needed by 'common')
%           'main'      Section 4.2: two-member designs (grid, het, disc) and nested designs (n = 2500)
%           'robust'    Appendix C: five censoring mechanisms, number of clusters, cluster size (rho_eps = 0.9, rho_w = 1)
%           'common'    Appendix C: larger clusters, constant-effect test, heavy censoring, Clayton copula,
%                       misspecified model, informative cluster size
%           'frailty'   Appendix C: gamma frailty (two settings) and unequal cluster sizes
%           'hetero'    Appendix C: heteroscedastic errors (point estimation only)
%           'nonnormal' new: extreme-value and logistic errors
%   R       Monte Carlo samples per configuration (default 500; nested designs use min(R, 200))
%   B       multiplier draws per scheme (default 50)
%   seed    integer (default 1); the random numbers of sample r depend only on (seed, configuration, r), not on the number of workers
%   outdir  output folder (default 'unified_results')
%   planOnly  true: only time one fit per configuration and print the estimated run time (default false)
%
% Every configuration is run with the cluster multiplier and the member-wise multiplier (B draws each, the same samples),
% point estimate, pointwise 95% Wald intervals, simultaneous sup-t band and constant-effect test.
% Output: <outdir>/<block>_summary.csv (bias, ESD, ASE/ESD, coverage per tau and coefficient),
%         <outdir>/<block>_bands.csv   (simultaneous coverage and rejection rate of the constant-effect test),
%         <outdir>/<block>_raw.mat     (all replicates), <outdir>/<block>_log.txt.
% Smoke test (a few minutes):  sim_unified('robust', 4, 4, 1, 'test_unified')
% Needs cqr_fit_path.m in the same folder; uses parfor if the Parallel Computing Toolbox is available.
if nargin < 2 || isempty(R), R = 500; end
if nargin < 3 || isempty(B), B = 50; end
if nargin < 4 || isempty(seed), seed = 1; end
if nargin < 5 || isempty(outdir), outdir = 'unified_results'; end
if nargin < 6 || isempty(planOnly), planOnly = false; end
if ~exist(outdir, 'dir'), mkdir(outdir); end
here = fileparts(mfilename('fullpath'));  addpath(here);
if isempty(which('cqr_fit_path'))
    error('cqr_fit_path.m not found; put sim_unified.m in the folder that contains cqr_fit_path.m.');
end
diary(fullfile(outdir, [block '_log.txt']));  cleaner = onCleanup(@() diary('off'));

if strcmp(block, 'truth')
    T = compute_truths(outdir, here);
    return;
end

usePar = license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel'));
nW = 1;
if usePar && ~planOnly
    try
        if isempty(gcp('nocreate')), parpool; end
        pl = gcp;  nW = pl.NumWorkers;
        pctRunOnAll(sprintf('addpath(''%s'')', strrep(here, '''', '''''')));
    catch ME
        fprintf('Could not start the parallel pool (%s); running serially.\n', strtrim(ME.message));
        usePar = false;
    end
end
fprintf('%d worker(s).\n', nW);

jobs = make_jobs(block, B, outdir);
nj = numel(jobs);
fprintf('%d configurations in block %s\n', nj, block);
if planOnly
    tot = 0;
    fprintf('\n%-42s %6s %5s %9s %12s\n', 'configuration', 'n', 'R', 'sec/fit', 'est. minutes');
    for j = 1:nj
        job = jobs(j);  Rj = min(R, job.Rmax);
        rng(1);  d = job.gen(job.n);
        t0 = tic;  cqr_fit_path(d.Z, d.y, d.ev, ones(numel(d.y), 1), job.grid);  tf = toc(t0);
        fits = Rj * (1 + 2 * job.B * (job.B > 0));
        est = fits * tf / 60 / 12;                               % minutes with 12 workers
        tot = tot + est;
        fprintf('%-42s %6d %5d %9.2f %12.1f\n', job.name, job.n, Rj, tf, est);
    end
    fprintf('Estimated total with 12 workers: %.1f hours\n', tot / 60);
    T = [];
    return;
end

allrows = {};  bandrows = {};  raw = cell(nj, 1);
T0 = tic;
for j = 1:nj
    job = jobs(j);  Rj = min(R, job.Rmax);
    fprintf('\n[%d/%d] %s: n = %d, %d samples, %d draws per scheme\n', j, nj, job.name, job.n, Rj, job.B);
    tj = tic;
    res = cell(Rj, 1);
    if usePar
        dq = parallel.pool.DataQueue;  afterEach(dq, @(~) tick(Rj, tj));
        parfor r = 1:Rj
            res{r} = onerep(job, seed, j, r);
            send(dq, 1);
        end
    else
        for r = 1:Rj
            res{r} = onerep(job, seed, j, r);
            tick(Rj, tj);
        end
    end
    ok = ~cellfun(@isempty, res);
    fails = Rj - sum(ok);  res = res(ok);
    raw{j} = struct('job', rmfield(job, {'gen', 'truth'}), 'res', {res}, 'fails', fails);
    [r1, r2] = summarize(job, res, fails);
    allrows = [allrows; r1];  bandrows = [bandrows; r2];   %#ok<AGROW>
    fprintf('  done in %.1f min (%d samples kept, %d failed paths); elapsed %.1f min in total\n', toc(tj) / 60, numel(res), fails, toc(T0) / 60);
    Tn = cell2table(allrows, 'VariableNames', {'config', 'n', 'tau', 'coef', 'truth', 'nrep', 'fails', 'bias', 'ESD', 'ASE_C_over_ESD', 'ASE_M_over_ESD', 'CP_C', 'CP_M'});
    writetable(Tn, fullfile(outdir, [block '_summary.csv']));
    if ~isempty(bandrows)
        Tb = cell2table(bandrows, 'VariableNames', {'config', 'n', 'coef', 'simCP_C', 'simCP_M', 'reject_C', 'reject_M'});
        writetable(Tb, fullfile(outdir, [block '_bands.csv']));
    end
end
save(fullfile(outdir, [block '_raw.mat']), 'raw', '-v7.3');
T = Tn;  disp(Tn);
if exist('Tb', 'var'), disp(Tb); end
fprintf('\nAll done in %.1f hours. Send %s_summary.csv and %s_bands.csv.\n', toc(T0) / 3600, block, block);
end

% =====================================================================================================
%  one Monte Carlo sample
% =====================================================================================================
function r = onerep(job, seed, jid, rid)
rng(mod(seed * 1000003 + jid * 7919 + rid * 13, 2^32 - 2), 'twister');
d = job.gen(job.n);
Z = d.Z;  y = d.y;  ev = d.ev;  cid = d.cid;  m = numel(y);  n = job.n;
bw = d.bw;                                    % base row weights (1 unless a weighted estimator is studied)
grid = job.grid;  G = numel(grid);  P = size(Z, 2);
[est, ok] = cqr_fit_path(Z, y, ev, bw, grid);
if ok < G, r = []; return; end
r.est = est;  r.cens = 1 - mean(ev);
if job.B == 0, return; end
KC = job.KC;  win = job.win;
names = {'C', 'M'};
for s = 1:2
    Rm = nan(job.B, G, P);  nv = 0;
    for b = 1:job.B
        if s == 1
            wc = -log(rand(n, 1));  w = wc(cid);
        else
            w = -log(rand(m, 1));
        end
        [e2, ok2] = cqr_fit_path(Z, y, ev, bw .* w, grid);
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
    r.(['sd' names{s}]) = sd;  r.(['supt' names{s}]) = supt;  r.(['cst' names{s}]) = cst;  r.(['nv' names{s}]) = nv;
end
end

function [rows, brows] = summarize(job, res, fails)
rows = {};  brows = {};
if isempty(res), return; end
res = [res{:}];
nrep = numel(res);
est = cat(3, res.est);                                        % G x P x nrep
inf_ = job.B > 0;
G = numel(job.grid);
for q = 1:numel(job.KC)
    k = job.KC(q);
    for tau = job.rep
        g = find(abs(job.grid - tau) < 1e-9, 1);
        if isempty(g), continue; end
        tr = job.truth(g, k);
        e = squeeze(est(g, k, :));
        bias = mean(e) - tr;  esd = std(e);
        if inf_
            sc = arrayfun(@(s) s.sdC(g, k), res);  sm = arrayfun(@(s) s.sdM(g, k), res);
            ac = mean(sc) / esd;  am = mean(sm) / esd;
            cpc = mean(abs(e - tr) <= 1.96 * sc);  cpm = mean(abs(e - tr) <= 1.96 * sm);
        else
            ac = NaN;  am = NaN;  cpc = NaN;  cpm = NaN;
        end
        rows(end+1, :) = {job.name, job.n, tau, job.cnames{k}, tr, nrep, fails, bias, esd, ac, am, cpc, cpm};   %#ok<AGROW>
    end
    if inf_
        w = job.win;
        cov = zeros(1, 2);  rej = zeros(1, 2);
        for s = 1:2
            nm = {'C', 'M'};  c = 0;  rj = 0;
            for i = 1:nrep
                dv = abs(res(i).est(w, k) - job.truth(w, k)) ./ res(i).(['sd' nm{s}])(w, k);
                c = c + (max(dv) <= res(i).(['supt' nm{s}])(q));
                rj = rj + (res(i).(['cst' nm{s}])(q, 1) > res(i).(['cst' nm{s}])(q, 2));
            end
            cov(s) = c / nrep;  rej(s) = rj / nrep;
        end
        brows(end+1, :) = {job.name, job.n, job.cnames{k}, cov(1), cov(2), rej(1), rej(2)};   %#ok<AGROW>
    end
end
end

% =====================================================================================================
%  configurations
% =====================================================================================================
function jobs = make_jobs(block, B, outdir)
jobs = struct('name', {}, 'n', {}, 'gen', {}, 'grid', {}, 'KC', {}, 'cnames', {}, 'truth', {}, 'rep', {}, 'win', {}, 'B', {}, 'Rmax', {});
step = 0.025;
mk = @(name, n, gen, taumax, KC, cn, truthf, rep, wlo, whi, Bj, Rmax) struct('name', name, 'n', n, 'gen', gen, ...
    'grid', round((0:step:taumax)', 10), 'KC', KC, 'cnames', {cn}, 'truth', truthf(round((0:step:taumax)', 10)), 'rep', rep, ...
    'win', find(round((0:step:taumax)', 10) >= wlo - 1e-9 & round((0:step:taumax)', 10) <= whi + 1e-9), 'B', Bj, 'Rmax', Rmax);
z = @(tau) -sqrt(2) * erfcinv(2 * tau);                       % normal quantile
switch block
    case 'main'
        for ry = [0 0.6 0.9]
            for rx = [0 0.5 1]
                c0 = calib(@(nn, c) gen_grid(nn, ry, rx, c, 0, 0), 0.30);
                jobs(end+1) = mk(sprintf('grid_ry%g_rx%g', ry, rx), 200, @(nn) gen_grid(nn, ry, rx, c0, 0, 0), 0.7, 2, {'Intercept', 'Slope'}, ...
                    @(g) [0.7 * z(g), 0.5 * ones(size(g))], [0.25 0.5], 0.2, 0.7, B, 1e9);   %#ok<AGROW>
            end
        end
        for ry = [0.6 0.9]
            c0 = calib(@(nn, c) gen_grid(nn, ry, 0.5, c, 1, 0), 0.30);
            jobs(end+1) = mk(sprintf('het_ry%g_rx0.5', ry), 200, @(nn) gen_grid(nn, ry, 0.5, c0, 1, 0), 0.7, 2, {'Intercept', 'Slope'}, ...
                @(g) [0.7 * z(g), 0.3 + 0.4 * z(g)], [0.25 0.5], 0.2, 0.7, B, 1e9);   %#ok<AGROW>
            c0 = calib(@(nn, c) gen_grid(nn, ry, 0.5, c, 0, 0.25), 0.30);
            tdisc = disc_truth(ry, 0.5, 0.25, round((0:step:0.7)', 10), outdir);
            jobs(end+1) = mk(sprintf('disc_ry%g_rx0.5', ry), 200, @(nn) gen_grid(nn, ry, 0.5, c0, 0, 0.25), 0.7, 2, {'Intercept', 'Slope'}, ...
                @(g) tdisc, [0.25 0.5], 0.2, 0.7, B, 1e9);   %#ok<AGROW>
        end
        for cfg = [0.9 0.5; 0.9 0.35; 0.9 0.65; 0.6 0.5]'
            rho = cfg(1);  cr = cfg(2);
            c0 = calib(@(nn, c) gen_nested(nn, rho, c), cr);
            jobs(end+1) = mk(sprintf('nested_rho%g_c%g', rho, cr), 2500, @(nn) gen_nested(nn, rho, c0), 0.7, [2 4], ...
                {'Intercept', 'Treatment', 'Type', 'Interaction'}, @(g) truth_nested(g, rho), [0.25 0.5], 0.2, 0.7, B, 200);   %#ok<AGROW>
        end
    case 'robust'
        scen = {'indep', 'covdep', 'shared', 'inf03', 'inf06'};
        for s = 1:numel(scen)
            c0 = calib(@(nn, c) gen_robust(nn, 2, scen{s}, c), 0.30);
            jobs(end+1) = mk(['robust_' scen{s}], 200, @(nn) gen_robust(nn, 2, scen{s}, c0), 0.7, 2, {'Intercept', 'Slope'}, ...
                @(g) [0.7 * z(g), 0.5 * ones(size(g))], [0.25 0.5], 0.2, 0.7, B, 1e9);   %#ok<AGROW>
        end
        c0 = calib(@(nn, c) gen_robust(nn, 2, 'indep', c), 0.30);
        for n = [30 50 100 400]
            jobs(end+1) = mk(sprintf('robust_indep_n%d', n), n, @(nn) gen_robust(nn, 2, 'indep', c0), 0.7, 2, {'Intercept', 'Slope'}, ...
                @(g) [0.7 * z(g), 0.5 * ones(size(g))], [0.25 0.5], 0.2, 0.7, B, 1e9);   %#ok<AGROW>
        end
        for J = [5 10]
            c0J = calib(@(nn, c) gen_robust(nn, J, 'indep', c), 0.30);
            jobs(end+1) = mk(sprintf('robust_indep_n100_J%d', J), 100, @(nn) gen_robust(nn, J, 'indep', c0J), 0.7, 2, {'Intercept', 'Slope'}, ...
                @(g) [0.7 * z(g), 0.5 * ones(size(g))], [0.25 0.5], 0.2, 0.7, B, 1e9);   %#ok<AGROW>
        end
    case 'common'
        tr = @(gam) (@(g) [0.7 * z(g), 0.5 + 0.7 * gam * z(g), 0.3 * ones(size(g))]);
        cn = {'Intercept', 'D', 'X'};
        c0 = calib(@(nn, c) gen_common(nn, 2, 0, c, 'gauss', 0, 0, 0, 0), 0.35);
        for J = [5 10]
            c0J = calib(@(nn, c) gen_common(nn, J, 0, c, 'gauss', 0, 0, 0, 0), 0.35);
            jobs(end+1) = mk(sprintf('common_largeJ%d', J), 100, @(nn) gen_common(nn, J, 0, c0J, 'gauss', 0, 0, 0, 0), 0.5, [2 3], cn, tr(0), [0.25 0.5], 0.1, 0.5, B, 1e9);   %#ok<AGROW>
        end
        for n = [100 200 400]
            for gam = [0 0.25 0.5]
                c0g = calib(@(nn, c) gen_common(nn, 2, gam, c, 'gauss', 0, 0, 0, 0), 0.35);
                jobs(end+1) = mk(sprintf('common_test_n%d_gam%g', n, gam), n, @(nn) gen_common(nn, 2, gam, c0g, 'gauss', 0, 0, 0, 0), 0.5, [2 3], cn, tr(gam), [0.25 0.5], 0.1, 0.5, B, 1e9);   %#ok<AGROW>
            end
        end
        for cr = [0.5 0.7]
            for n = [200 400]
                if cr == 0.5 && n == 400, continue; end
                c0c = calib(@(nn, c) gen_common(nn, 2, 0, c, 'gauss', 0, 0, 0, 0), cr);
                jobs(end+1) = mk(sprintf('common_cens%g_n%d', 100 * cr, n), n, @(nn) gen_common(nn, 2, 0, c0c, 'gauss', 0, 0, 0, 0), 0.6, [2 3], cn, tr(0), [0.25 0.5], 0.1, 0.5, B, 1e9);   %#ok<AGROW>
            end
        end
        for kt = [0.2 0.5 0.8]
            c0k = calib(@(nn, c) gen_common(nn, 2, 0, c, 'clayton', kt, 0, 0, 0), 0.35);
            jobs(end+1) = mk(sprintf('common_clayton_k%g', kt), 200, @(nn) gen_common(nn, 2, 0, c0k, 'clayton', kt, 0, 0, 0), 0.5, [2 3], cn, tr(0), [0.25 0.5], 0.1, 0.5, B, 1e9);   %#ok<AGROW>
        end
        % misspecified model: pseudo-true values from four samples of 50,000 clusters (run sim_unified('truth') first)
        tm = load_truth(outdir, 'truth4_misspec.mat');
        c0m = calib(@(nn, c) gen_common(nn, 2, 0, c, 'gauss', 0, 1, 0, 0), 0.35);
        for n = [200 400]
            jobs(end+1) = mk(sprintf('common_misspec_n%d', n), n, @(nn) gen_common(nn, 2, 0, c0m, 'gauss', 0, 1, 0, 0), 0.5, [2 3], cn, @(g) tm.truth, [0.25 0.5], 0.1, 0.5, B, 1e9);   %#ok<AGROW>
        end
        % informative cluster size: two targets (member-weighted, cluster-weighted), two scenarios
        for sc = [0 0.25]
            c0i = calib(@(nn, c) gen_common(nn, 2, 0, c, 'info', 0, 0, sc, 0), 0.35);
            for wm = [0 1]
                tt = load_truth(outdir, sprintf('truth4_info_s%g_w%d.mat', sc, wm));
                tn = sprintf('common_info_s%g_%s', sc, ternary(wm == 0, 'memberweight', 'invJweight'));
                jobs(end+1) = mk(tn, 200, @(nn) gen_common(nn, 2, 0, c0i, 'info', 0, 0, sc, wm), 0.5, [2 3], cn, @(g) tt.truth, [0.25 0.5], 0.1, 0.5, B, 1e9);   %#ok<AGROW>
            end
        end
    case 'frailty'
        cnF = {'Intercept', 'D', 'X'};
        fz = @(th) (@(g) [(1 / 1.5) * log(((1 - g).^(-th) - 1) / th), 0.4 * ones(size(g)), -0.4 / 1.5 * ones(size(g))]);
        for cfg = [1 1; 2 0]'
            th = cfg(1);  uneq = cfg(2);
            c0 = calib(@(nn, c) gen_frailty(nn, th, uneq, c), 0.30);
            tg = fz(th);
            jobs(end+1) = mk(sprintf('frailty_theta%d_%s', th, ternary(uneq, 'unequal', 'two')), 200, @(nn) gen_frailty(nn, th, uneq, c0), 0.5, [2 3], cnF, ...
                @(g) fix_first(tg(g)), [0.25 0.5], 0.1, 0.5, B, 1e9);   %#ok<AGROW>
        end
        c0 = 0.85;                                              % as in the paper (censoring rate about 28.6%)
        for n = [200 400]
            jobs(end+1) = mk(sprintf('unequal_n%d', n), n, @(nn) gen_unequal(nn, c0), 0.7, [2 3], {'Intercept', 'D', 'X'}, ...
                @(g) [0.7 * z(g), 0.5 * ones(size(g)), 0.3 * ones(size(g))], [0.25 0.5 0.7], 0.2, 0.7, ternary(n == 200, B, 0), 1e9);   %#ok<AGROW>
        end
    case 'hetero'
        for b1 = [0.5 0]
            cu = ternary(b1 == 0.5, 5.2, 7.0);
            for n = [200 400]
                jobs(end+1) = mk(sprintf('hetero_b1_%g_n%d', b1, n), n, @(nn) gen_hetero(nn, b1, cu), 0.7, [2 3], {'Intercept', 'Z1', 'Z2', 'Margin'}, ...
                    @(g) hetero_truth(g, b1), [0.25 0.5 0.7], 0.2, 0.7, 0, 1e9);   %#ok<AGROW>
            end
        end
    case 'nonnormal'
        for law = {'extreme', 'logistic'}
            for cfg = [0 0; 0.9 1]'
                ry = cfg(1);  rx = cfg(2);  lw = law{1};
                c0 = calib(@(nn, c) gen_nonnormal(nn, ry, rx, c, lw), 0.30);
                jobs(end+1) = mk(sprintf('nonnormal_%s_ry%g_rx%g', lw, ry, rx), 200, @(nn) gen_nonnormal(nn, ry, rx, c0, lw), 0.7, 2, {'Intercept', 'Slope'}, ...
                    @(g) [0.7 * qinv(lw, g), 0.5 * ones(size(g))], [0.25 0.5], 0.2, 0.7, B, 1e9);   %#ok<AGROW>
            end
        end
    otherwise
        error('unknown block %s', block);
end
end

function t = fix_first(t), t(1, :) = NaN; end
function v = ternary(c, a, b), if c, v = a; else, v = b; end, end

% =====================================================================================================
%  generators  (each returns Z, y = log observed time, ev, cid = cluster of every row, bw = base row weights)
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
% rho_eps = 0.9, rho_w = 1; slope 0.5; five censoring mechanisms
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

function d = gen_common(n, J, gam, c0, copula, kt, mis, s, wmode)
% common design of Appendix C.6.  copula 'gauss' | 'clayton' (Kendall tau kt) | 'info' (informative cluster size, effect slope s, weight mode wmode)
D = double(rand(n, 1) < 0.5);
if strcmp(copula, 'info')
    xi = randn(n, 1);
    cq = [-0.842 -0.253 0.253 0.842];
    Ji = 2 + sum(xi > cq, 2);                                    % sizes 2..6
    Jm = 6;
    eps_ = sqrt(0.6) * xi + sqrt(0.4) * randn(n, Jm);
    keep = (1:Jm) <= Ji;
    Dm = repmat(D, 1, Jm);
    X = sqrt(0.5) * repmat(randn(n, 1), 1, Jm) + sqrt(0.5) * randn(n, Jm);
    lt = 0.3 * X + (0.5 + s * (Ji - 4)) .* Dm + 0.7 * eps_;
    V = sqrt(0.35) * repmat(randn(n, 1), 1, Jm) + sqrt(0.65) * randn(n, Jm);
    lc = c0 + 0.9 * V;
else
    Jm = J;  Ji = J * ones(n, 1);  keep = true(n, J);
    X = sqrt(0.5) * repmat(randn(n, 1), 1, J) + sqrt(0.5) * randn(n, J);
    if strcmp(copula, 'clayton')
        th = 2 * kt / (1 - kt);
        u1 = rand(n, 1);  w = rand(n, 1);
        u2 = ((w .^ (-th / (1 + th)) - 1) .* u1 .^ (-th) + 1) .^ (-1 / th);
        eps_ = -sqrt(2) * erfcinv(2 * [u1, u2]);
    else
        eps_ = sqrt(0.6) * repmat(randn(n, 1), 1, J) + sqrt(0.4) * randn(n, J);
    end
    Dm = repmat(D, 1, J);
    lt = 0.3 * X + 0.5 * Dm + 0.7 * (1 + gam * Dm) .* eps_;
    if mis, lt = lt + 0.25 * (X .^ 2 - 1); end
    V = sqrt(0.35) * repmat(randn(n, 1), 1, J) + sqrt(0.65) * randn(n, J);
    lc = c0 + 0.9 * V;
end
yy = min(lt, lc);  ee = double(lt <= lc);
K = keep.';                                                       % rows: cluster by cluster
Zfull = [ones(numel(yy), 1), reshape(Dm.', [], 1), reshape(X.', [], 1)];
cidf = repelem((1:n)', Jm);  Kv = K(:);
Z = Zfull(Kv, :);  y = reshape(yy.', [], 1);  y = y(Kv);  ev = reshape(ee.', [], 1);  ev = ev(Kv);  cid = cidf(Kv);
bw = ones(numel(y), 1);
if strcmp(copula, 'info') && wmode == 1
    Jr = Ji(cid);  bw = 1 ./ Jr;  bw = bw / mean(bw);
end
d = pack(Z, y, ev, cid, bw);
end

function d = gen_frailty(n, th, uneq, c0)
k = 1.5;  bD = -0.6;  bX = 0.4;
if uneq
    s = 1 + sum(rand(n, 1) > cumsum([0.49 0.34 0.12 0.05]), 2);   % sizes 1..4
    Jm = 4;
else
    s = 2 * ones(n, 1);  Jm = 2;
end
keep = (1:Jm) <= s;
D = double(rand(n, 1) < 0.5);
X = randn(n, Jm);
if th == 1, U = -log(rand(n, 1)); else, U = randn(n, 1) .^ 2; end   % gamma, mean 1, variance 1 or 2
E = -log(rand(n, Jm));
lt = (1 / k) * (log(E) - log(U) - bD * D - bX * X);
V = sqrt(0.35) * repmat(randn(n, 1), 1, Jm) + sqrt(0.65) * randn(n, Jm);
lc = c0 + 0.9 * V;
yy = min(lt, lc);  ee = double(lt <= lc);
Kv = keep.';  Kv = Kv(:);
Zf = [ones(n*Jm, 1), reshape(repmat(D, 1, Jm).', [], 1), reshape(X.', [], 1)];
cidf = repelem((1:n)', Jm);
y = reshape(yy.', [], 1);  ev = reshape(ee.', [], 1);
d = pack(Zf(Kv, :), y(Kv), ev(Kv), cidf(Kv), ones(sum(Kv), 1));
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
d = pack(Zf(Kv, :), y(Kv), ev(Kv), cidf(Kv), ones(sum(Kv), 1));
end

function d = gen_hetero(n, b1, cu)
b2 = -0.5;  b3 = -0.25;
Z1 = rand(n, 2);  Z2 = double(rand(n, 2) < 0.5);  xi = -log(rand(n, 2));
eps_ = sqrt(0.6) * repmat(randn(n, 1), 1, 2) + sqrt(0.4) * randn(n, 2);
lt = b1 * Z1 + b2 * Z2 .* xi + b3 * [0 1] + eps_;
T = exp(lt);
C = 0.3 * Z2 + (cu - 0.3 * Z2) .* rand(n, 2);                      % Uniform(0.3 I(Z2=1), cu)
ym = log(min(T, C));  evm = double(T <= C);
Z = [ones(2*n, 1), reshape(Z1.', [], 1), reshape(Z2.', [], 1), repmat([0; 1], n, 1)];
d = pack(Z, reshape(ym.', [], 1), reshape(evm.', [], 1), repelem((1:n)', 2), ones(2*n, 1));
end

function d = gen_nonnormal(n, ry, rx, c0, law)
u = randn(n, 1);  v = randn(n, 2);
X = sqrt(rx) * u + sqrt(1 - rx) * v;
e0 = sqrt(ry) * randn(n, 1) + sqrt(1 - ry) * randn(n, 2);          % Gaussian copula
p = 0.5 * erfc(-e0 / sqrt(2));
p = min(max(p, 1e-12), 1 - 1e-12);
e = qinv(law, p);
lt = 0.5 * X + 0.7 * e;
lc = c0 + randn(n, 2);
ym = min(lt, lc);  evm = double(lt <= lc);
d = pack([ones(2*n, 1), reshape(X.', [], 1)], reshape(ym.', [], 1), reshape(evm.', [], 1), repelem((1:n)', 2), ones(2*n, 1));
end

function q = qinv(law, p)
switch law
    case 'extreme',  q = log(-log(1 - p));                         % log of a standard exponential variable (skewed)
    case 'logistic', q = log(p ./ (1 - p));
end
end

% =====================================================================================================
%  truths and calibration
% =====================================================================================================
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

function truth = hetero_truth(grid, b1)
% exact marginal coefficients of the heteroscedastic design at the reported levels (equation heterotruth)
truth = nan(numel(grid), 4);
Fm = @(x) integral(@(t) 0.5 * erfc(-(x + 0.5 * t) / sqrt(2)) .* exp(-t), 0, Inf);   % P(eps - 0.5 xi <= x)
for tau = [0.25 0.5 0.7]
    g = find(abs(grid - tau) < 1e-9, 1);
    if isempty(g), continue; end
    zq = -sqrt(2) * erfcinv(2 * tau);
    fq = fzero(@(x) Fm(x) - tau, zq);
    truth(g, :) = [zq, b1, fq - zq, -0.25];
end
end

function truth = disc_truth(ry, rx, unit, grid, outdir)
% pseudo-true coefficients of the rounded-time model from an uncensored sample of 200,000 clusters (400,000 observations):
% ordinary quantile regression of log(rounded T) on (1, X), minimized over the two coefficients by a simplex search from the exact solution.
fn = fullfile(outdir, sprintf('truth_disc_ry%g_rx%g.mat', ry, rx));
if exist(fn, 'file'), S = load(fn); truth = S.truth; return; end
s0 = rng;  rng(7);
d = gen_grid(200000, ry, rx, 60, 0, unit);                    % c0 = 60: no censoring
rng(s0);
Z = d.Z;  y = d.y;
truth = nan(numel(grid), 2);
opts = optimset('TolX', 1e-7, 'TolFun', 1e-12, 'MaxIter', 4000, 'MaxFunEvals', 8000, 'Display', 'off');
for g = 2:numel(grid)
    tau = grid(g);
    b = [0.7 * (-sqrt(2) * erfcinv(2 * tau)); 0.5];
    f = @(b) mean((tau - (y < Z * b)) .* (y - Z * b));
    for rr = 1:3, b = fminsearch(f, b, opts); end
    truth(g, :) = b';
end
save(fn, 'truth');
end

function S = load_truth(outdir, name)
fn = fullfile(outdir, name);
if ~exist(fn, 'file')
    error('%s not found. Run sim_unified(''truth'', 1, 1, 1, ''%s'') first (same output folder).', name, outdir);
end
S = load(fn);
end

function out = compute_truths(outdir, here)
% pseudo-true coefficients of the misspecified model and of the two weighted estimators under informative cluster size,
% from the estimator itself in large censored samples (average over four samples of 50,000 clusters of two members, or of 25,000 clusters of sizes 2 to 6),
% on the grid 0, 0.025, ..., 0.5.  One job per target, run in parallel.
grid = round((0:0.025:0.5)', 10);
jobsT = {'misspec', 0, 0; 'info', 0, 0; 'info', 0, 1; 'info', 0.25, 0; 'info', 0.25, 1};
nT = size(jobsT, 1);
usePar = license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel'));
if usePar
    try
        if isempty(gcp('nocreate')), parpool; end
        pctRunOnAll(sprintf('addpath(''%s'')', strrep(here, '''', '''''')));
    catch
        usePar = false;
    end
end
res = cell(nT, 1);
if usePar
    parfor j = 1:nT
        res{j} = one_truth(jobsT{j, 1}, jobsT{j, 2}, jobsT{j, 3}, grid);
    end
else
    for j = 1:nT, res{j} = one_truth(jobsT{j, 1}, jobsT{j, 2}, jobsT{j, 3}, grid); end
end
for j = 1:nT
    truth = res{j};
    if strcmp(jobsT{j, 1}, 'misspec')
        save(fullfile(outdir, 'truth4_misspec.mat'), 'truth');
    else
        save(fullfile(outdir, sprintf('truth4_info_s%g_w%d.mat', jobsT{j, 2}, jobsT{j, 3})), 'truth');
    end
end
out = res;
disp(res{1}(grid == 0.25 | grid == 0.5, :));
fprintf('Truth files written to %s.\n', outdir);
end

function truth = one_truth(kind, s, wm, grid)
rng(12345 + 17 * s + wm);
if strcmp(kind, 'misspec')
    nn = 50000;
    c0 = calib(@(n, c) gen_common(n, 2, 0, c, 'gauss', 0, 1, 0, 0), 0.35);
    draw = @() gen_common(nn, 2, 0, c0, 'gauss', 0, 1, 0, 0);
else
    nn = 25000;
    c0 = calib(@(n, c) gen_common(n, 2, 0, c, 'info', 0, 0, s, 0), 0.35);
    draw = @() gen_common(nn, 2, 0, c0, 'info', 0, 0, s, wm);
end
% the pseudo-true value is the average of the estimates in four independent samples
K = 4;  truth = 0;
for k = 1:K
    d = draw();
    [est, ok] = cqr_fit_path(d.Z, d.y, d.ev, d.bw, grid);
    if ok < numel(grid), warning('truth path stopped at index %d (sample %d)', ok, k); end
    truth = truth + est / K;
end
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
