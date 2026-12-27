% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: Appendix B
% PRODUCES: heteroscedastic errors (Table 7) and the first design extended to tau = 0.75
% Simulated data only.
%
function T = sim_new_all(part, R, Bmult, seed, outdir)
% All simulations that still have to be run for the revised manuscript, in one parallel program.
%
%   T = sim_new_all(part, R, Bmult, seed, outdir)
%
%   part   'all' (default), 'first75' or 'hetero'
%   R      Monte Carlo samples per configuration                          (default 500)
%   Bmult  multiplier draws per scheme (cluster and member-wise)          (default 100)
%   seed   integer; sample r of a configuration has its own random stream, so the results do not depend on the number of workers (default 1)
%   outdir output folder                                                  (default 'new_sim_results')
%
% part 'first75'  (Section 4.1 design with the quantile grid extended to 0.75)
%   D_i ~ Bernoulli(0.5);  log T_il = 0.5 D_i + 0.35 I(l=2) + 0.70 eps_il,  corr(eps_i1, eps_i2) = 0.60
%   log C_il = 0.85 + 0.15 D_i + 0.90 V_il,  corr(V_i1, V_i2) = 0.35   (censoring rate about 33%)
%   Z_il = (1, D_i, I(l=2)),  beta0(tau) = (0.70 Phi^{-1}(tau), 0.50, 0.35).   Grid 0, 0.025, ..., 0.75;  tau = 0.25, 0.50, 0.70, 0.75;
%   n = 200 and 400, both with inference.  The random samples are those of sim_first.m (same seed formula).
% part 'hetero'   (Appendix C.1, heteroscedastic errors, now with multiplier SEs and coverage)
%   log T_il = b1 Z1_il + b2 Z2_il xi_il + b3 I(l=2) + eps_il,  Z1 ~ U(0,1), Z2 ~ Bernoulli(0.5), xi ~ Exp(1), b2 = -0.5, b3 = -0.25,
%   corr(eps_i1, eps_i2) = 0.60;  C_il | Z2 ~ Uniform{0.3 I(Z2=1), cu}, cu = 5.2 (b1 = 0.5) or 7.0 (b1 = 0);  b1 in {0.5, 0}, n in {200, 400}.
%   Grid 0, 0.025, ..., 0.70;  tau = 0.25, 0.50, 0.70;  reported coefficients: Z1 and Z2.
%
% Every configuration is run with the cluster multiplier (one exponential weight per cluster) and the member-wise multiplier (one weight per
% member), Bmult draws each, on the same samples.  Wald intervals: estimate +/- 1.96 * multiplier SE.
%
% Output (in outdir): new_sim_summary.csv (bias, SD, mean SE, CP, mean interval length per configuration, tau and coefficient),
%                     new_sim_time.csv, <config>.mat (all replicates), console_log.txt.
% Needs cqr_fit_path.m in the same folder.  Uses parfor if the Parallel Computing Toolbox is available.
% Smoke test (a few minutes):  sim_new_all('all', 4, 4, 1, 'test_new')
% Run time on 8 workers (estimated): first75 about 2.5 hours, hetero about 4.5 hours with Bmult = 100 (half with Bmult = 50).
if nargin < 1 || isempty(part), part = 'all'; end
if nargin < 2 || isempty(R), R = 500; end
if nargin < 3 || isempty(Bmult), Bmult = 100; end
if nargin < 4 || isempty(seed), seed = 1; end
if nargin < 5 || isempty(outdir), outdir = 'new_sim_results'; end
if ~exist(outdir, 'dir'), mkdir(outdir); end
diary(fullfile(outdir, 'console_log.txt'));
cleaner = onCleanup(@() diary('off'));
here = fileparts(mfilename('fullpath'));
addpath(here);
if isempty(which('cqr_fit_path'))
    error('cqr_fit_path.m not found. Put sim_new_all.m into the folder that contains cqr_fit_path.m.');
end
usePar = license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel'));
if usePar
    try
        if isempty(gcp('nocreate')), parpool; end
        pl = gcp;  fprintf('Using %d workers.\n', pl.NumWorkers);
        pctRunOnAll(sprintf('addpath(''%s'')', strrep(here, '''', '''''')));
    catch ME
        fprintf('Could not start the parallel pool (%s).\nRunning serially instead.\n', strtrim(ME.message));
        usePar = false;
    end
end
if ~usePar, fprintf('Serial mode (no parallel pool).\n'); end

cfgs = {};
if any(strcmp(part, {'all', 'first75'}))
    for n = [200 400]
        cfgs{end+1} = make_cfg(sprintf('first75_n%d', n), n, 'first', 0.5, n, round((0:0.025:0.75)', 10), [0.25 0.50 0.70 0.75], ...
            {'Intercept', 'D', 'Member2'}, 1:3);   %#ok<AGROW>
    end
end
if any(strcmp(part, {'all', 'hetero'}))
    for b1 = [0.5 0]
        for n = [200 400]
            cfgs{end+1} = make_cfg(sprintf('hetero_b1_%g_n%d', b1, n), n, 'hetero', b1, 5000000 + n + 100000 * (b1 == 0.5), ...
                round((0:0.025:0.70)', 10), [0.25 0.50 0.70], {'Intercept', 'Z1', 'Z2', 'Member2'}, 2:3);   %#ok<AGROW>
        end
    end
end
if isempty(cfgs), error('part must be ''all'', ''first75'' or ''hetero''.'); end

rows = {};  timeRows = cell(0, 5);
for c = 1:numel(cfgs)
    cfg = cfgs{c};
    fprintf('\n=== %s: n = %d clusters, %d samples, %d multiplier draws per scheme ===\n', cfg.name, cfg.n, R, Bmult);
    t0 = tic;
    res = cell(R, 1);
    if usePar
        dq = parallel.pool.DataQueue;
        afterEach(dq, @(x) tick(x, R, t0));
        parfor r = 1:R
            res{r} = onerep(cfg, Bmult, seed, r);
            send(dq, 1);
        end
    else
        for r = 1:R
            res{r} = onerep(cfg, Bmult, seed, r);
            tick(1, R, t0);
        end
    end
    ok = ~cellfun(@isempty, res);
    fails = R - sum(ok);
    res = res(ok);
    nrep = numel(res);
    tmp = cellfun(@(s) s.est, res, 'UniformOutput', false);        est = cat(3, tmp{:});          % ntau x ncoef x nrep
    tmp = cellfun(@(s) s.se_cluster, res, 'UniformOutput', false); se_cluster = cat(3, tmp{:});
    tmp = cellfun(@(s) s.se_member,  res, 'UniformOutput', false); se_member  = cat(3, tmp{:});
    out = struct('cfg', cfg, 'R', R, 'nrep', nrep, 'fails', fails, 'est', est, 'se_cluster', se_cluster, 'se_member', se_member, ...
        'cens', mean(cellfun(@(s) s.cens, res)), 'tpoint', cellfun(@(s) s.tpoint, res), 'tinf', cellfun(@(s) s.tinf, res), ...
        'nvalid', [cellfun(@(s) s.nvalid(1), res), cellfun(@(s) s.nvalid(2), res)], 'Bmult', Bmult, 'seed', seed); %#ok<NASGU>
    save(fullfile(outdir, [cfg.name '.mat']), '-struct', 'out');
    fprintf('%s: %d of %d samples kept (%d failed paths), censoring rate %.3f, %.1f min\n', cfg.name, nrep, R, fails, out.cens, toc(t0)/60);
    timeRows(end+1, :) = {cfg.name, nrep, mean(out.tpoint), mean(out.tinf), toc(t0)/60};   %#ok<AGROW>
    rows = [rows; summarize(cfg, est, se_cluster, se_member, nrep)];   %#ok<AGROW>
    % write after every configuration so that nothing is lost if the run is interrupted
    T = cell2table(rows, 'VariableNames', {'config', 'n', 'tau', 'coef', 'truth', 'nrep', 'bias', 'SD', 'SE_cluster', 'SE_member', ...
        'CP_cluster', 'CP_member', 'AIL_cluster', 'AIL_member'});
    writetable(T, fullfile(outdir, 'new_sim_summary.csv'));
    Ttime = cell2table(timeRows, 'VariableNames', {'config', 'nrep', 'sec_per_point_fit', 'sec_multiplier_fits_per_sample', 'total_minutes'});
    writetable(Ttime, fullfile(outdir, 'new_sim_time.csv'));
end
disp(Ttime);
disp(T);
fprintf('Results saved in %s\n', outdir);
end

% ----------------------------------------------------------------------------------------------
function cfg = make_cfg(name, n, design, par, seedkey, grid, taus, coefnames, report)
cfg = struct('name', name, 'n', n, 'design', design, 'par', par, 'seedkey', seedkey, 'grid', grid, 'taus', taus, ...
    'coefnames', {coefnames}, 'report', report);
cfg.tidx = arrayfun(@(t) find(abs(grid - t) < 1e-9, 1), taus);
cfg.truth = true_coefs(design, par, taus);            % ntau x ncoef
end

function r = onerep(cfg, Bmult, seed, r_id)
% One Monte Carlo sample: point estimate and multiplier SEs under both schemes.
n = cfg.n;  grid = cfg.grid;  G = numel(grid);  tidx = cfg.tidx;
rng(mod(seed * 1000003 + cfg.seedkey * 7919 + r_id, 2^32 - 2), 'twister');
if strcmp(cfg.design, 'first'), [Z, y, ev] = gen_first(n); else, [Z, y, ev] = gen_hetero(n, cfg.par); end
m = numel(y);  p = size(Z, 2);
tp = tic;
[est, ok] = cqr_fit_path(Z, y, ev, ones(m, 1), grid);
r.tpoint = toc(tp);
if ok < G, r = []; return; end
r.est = est(tidx, :);
r.cens = 1 - mean(ev);
ti = tic;
r.nvalid = zeros(1, 2);
names = {'se_cluster', 'se_member'};
for s = 1:2
    Rm = nan(Bmult, numel(tidx), p);  nv = 0;
    for b = 1:Bmult
        if s == 1
            w = repelem(-log(rand(n, 1)), 2);          % one weight per cluster (rows are cluster by cluster)
        else
            w = -log(rand(m, 1));                       % one weight per row (ignores the clustering)
        end
        [e2, ok2] = cqr_fit_path(Z, y, ev, w, grid);
        if ok2 == G, nv = nv + 1; Rm(nv, :, :) = reshape(e2(tidx, :), 1, numel(tidx), p); end
    end
    r.(names{s}) = reshape(std(Rm(1:nv, :, :), 0, 1), numel(tidx), p);
    r.nvalid(s) = nv;
end
r.tinf = toc(ti);
end

function [Z, y, ev] = gen_first(n)
D = double(rand(n, 1) < 0.5);
e = sqrt(0.6) * randn(n, 1) + sqrt(0.4) * randn(n, 2);       % corr 0.60
V = sqrt(0.35) * randn(n, 1) + sqrt(0.65) * randn(n, 2);     % corr 0.35
lt = 0.5 * D + [0 0.35] + 0.70 * e;
lc = 0.85 + 0.15 * D + 0.90 * V;
y  = reshape(min(lt, lc).', [], 1);                           % rows: cluster 1 member 1, cluster 1 member 2, ...
ev = reshape(double(lt <= lc).', [], 1);
Z  = [ones(2*n, 1), repelem(D, 2), repmat([0; 1], n, 1)];
end

function [Z, y, ev] = gen_hetero(n, b1)
cu = 5.2;  if b1 == 0, cu = 7.0; end
b2 = -0.5;  b3 = -0.25;
Z1 = rand(n, 2);  Z2 = double(rand(n, 2) < 0.5);  xi = -log(rand(n, 2));
eps_ = sqrt(0.6) * repmat(randn(n, 1), 1, 2) + sqrt(0.4) * randn(n, 2);
lt = b1 * Z1 + b2 * Z2 .* xi + b3 * [0 1] + eps_;
T = exp(lt);
C = 0.3 * Z2 + (cu - 0.3 * Z2) .* rand(n, 2);                  % Uniform(0.3 I(Z2=1), cu)
y  = reshape(log(min(T, C)).', [], 1);
ev = reshape(double(T <= C).', [], 1);
Z  = [ones(2*n, 1), reshape(Z1.', [], 1), reshape(Z2.', [], 1), repmat([0; 1], n, 1)];
end

function truth = true_coefs(design, par, taus)
nt = numel(taus);
zq = -sqrt(2) * erfcinv(2 * taus(:));
if strcmp(design, 'first')
    truth = [0.70 * zq, 0.50 * ones(nt, 1), 0.35 * ones(nt, 1)];
else
    Fm = @(x) integral(@(t) 0.5 * erfc(-(x + 0.5 * t) / sqrt(2)) .* exp(-t), 0, Inf);   % P(eps - 0.5 xi <= x)
    truth = zeros(nt, 4);
    for k = 1:nt
        fq = fzero(@(x) Fm(x) - taus(k), zq(k));
        truth(k, :) = [zq(k), par, fq - zq(k), -0.25];
    end
end
end

function rows = summarize(cfg, est, se_c, se_m, nrep)
rows = cell(0, 14);
for t = 1:numel(cfg.taus)
    for k = cfg.report
        e = squeeze(est(t, k, :));  sc = squeeze(se_c(t, k, :));  sm = squeeze(se_m(t, k, :));
        tr = cfg.truth(t, k);
        rows(end+1, :) = {cfg.name, cfg.n, cfg.taus(t), cfg.coefnames{k}, tr, nrep, mean(e) - tr, std(e), mean(sc), mean(sm), ...
            mean(abs(e - tr) <= 1.96 * sc), mean(abs(e - tr) <= 1.96 * sm), mean(2 * 1.96 * sc), mean(2 * 1.96 * sm)};   %#ok<AGROW>
    end
end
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
