% PAPER: Marginal Quantile Regression for Clustered Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 4.1 Accuracy of the estimates and coverage of the intervals
% PRODUCES: Table 1
% NEEDS: cqr_fit_path.m (same folder), Optimization Toolbox, Parallel Computing Toolbox (optional). Simulated data only.
%
function T = sim_first(R, Bmult, seed, outdir, mode)
% First simulation design of the paper (two margins per cluster, binary cluster-level covariate), run in parallel.
%
%   T = sim_first(R, Bmult, seed, outdir)
%
%   R      number of Monte Carlo samples per sample size           (default 500)
%   Bmult  number of multiplier draws per scheme (n = 200 only)    (default 100)
%   seed   integer; sample r of sample size n uses its own stream, so the results do not depend on the number of workers (default 1)
%   outdir output folder                                           (default 'first_design_results')
%   mode   'both' (default: n = 200 with inference, n = 400 point estimation only) or 'n400inf' (n = 400 with inference, same samples as before;
%          use a new outdir, e.g. sim_first(500, 100, 1, 'first_design_n400inf', 'n400inf'))
%
% Design (log failure times, l = 1, 2):
%   D_i ~ Bernoulli(0.5);  log T_il = 0.5 D_i + 0.35 I(l=2) + 0.70 eps_il,  (eps_i1, eps_i2) standard bivariate normal, correlation 0.60
%   log C_il = 0.85 + 0.15 D_i + 0.90 V_il,  (V_i1, V_i2) standard bivariate normal, correlation 0.35   (censoring rate about 33%)
%   Z_il = (1, D_i, I(l=2))',  beta0(tau) = (0.70 Phi^{-1}(tau), 0.50, 0.35)'.
% Grid: tau = 0, 0.025, ..., 0.70 (0.25, 0.50 and 0.70 are grid points).  Results at tau = 0.25, 0.50, 0.70.
% n = 200 : point estimation and inference (cluster multiplier and member-wise multiplier, R samples, Bmult draws each, same samples).
% n = 400 : point estimation only (same R).
% Wald intervals: estimate +/- 1.96 * multiplier standard error.
%
% Output: <outdir>/first_design_n200.mat, first_design_n400.mat (all replicates, with the computing time of every sample), first_design_summary.csv,
%         first_design_time.csv (mean computing time), console_log.txt.
% Needs cqr_fit_path.m in the same folder.  Uses parfor if the Parallel Computing Toolbox is available (start a pool first, e.g. parpool).
%
% Smoke test (a few minutes):  sim_first(4, 4, 1, 'test_first')
if nargin < 1, R = 500; end
if nargin < 2, Bmult = 100; end
if nargin < 3, seed = 1; end
if nargin < 4, outdir = 'first_design_results'; end
if nargin < 5, mode = 'both'; end
if ~exist(outdir, 'dir'), mkdir(outdir); end
diary(fullfile(outdir, 'console_log.txt'));
cleaner = onCleanup(@() diary('off'));

% make cqr_fit_path.m visible to this session and to all parallel workers (it must be in the same folder as sim_first.m)
here = fileparts(mfilename('fullpath'));
addpath(here);
if isempty(which('cqr_fit_path'))
    error('cqr_fit_path.m not found. Copy sim_first.m into the folder that contains cqr_fit_path.m and run it from there.');
end
grid = round((0:0.025:0.70)', 10);
TAUS = [0.25 0.50 0.70];
tidx = arrayfun(@(t) find(abs(grid - t) < 1e-9, 1), TAUS);
usePar = license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel'));
if usePar
    try
        if isempty(gcp('nocreate')), parpool; end
        pl = gcp;  fprintf('Using %d workers.\n', pl.NumWorkers);
        pctRunOnAll(sprintf('addpath(''%s'')', strrep(here, '''', '''''')));      % workers need the same path
    catch ME
        fprintf('Could not start the parallel pool (%s).\nRunning serially instead.\n', strtrim(ME.message));
        usePar = false;
    end
end
if ~usePar
    fprintf('Serial mode (no parallel pool).\n');
end

configs = [200 1; 400 0];                 % [n, do inference]
if strcmpi(mode, 'n400inf'), configs = [400 1]; end
rows = {};  timeRows = cell(0, 6);
for c = 1:size(configs, 1)
    n = configs(c, 1);  doInf = configs(c, 2);
    fprintf('\n=== n = %d clusters, %d samples%s ===\n', n, R, ternary(doInf, sprintf(', %d multiplier draws per scheme', Bmult), ', point estimation only'));
    t0 = tic;
    res = cell(R, 1);
    if usePar
        dq = parallel.pool.DataQueue;
        afterEach(dq, @(x) tick(x, R, t0));
        parfor r = 1:R
            res{r} = onerep(n, doInf, Bmult, grid, tidx, seed, r);
            send(dq, 1);
        end
    else
        for r = 1:R
            res{r} = onerep(n, doInf, Bmult, grid, tidx, seed, r);
            tick(1, R, t0);
        end
    end
    ok = ~cellfun(@isempty, res);
    fails = R - sum(ok);
    res = res(ok);
    nrep = numel(res);
    tmp   = cellfun(@(s) s.est, res, 'UniformOutput', false);
    est   = cat(3, tmp{:});                                                    % (ntau x 3 x nrep)
    cens  = mean(cellfun(@(s) s.cens, res));
    out = struct('n', n, 'R', R, 'nrep', nrep, 'fails', fails, 'est', est, 'cens', cens, 'grid', grid, 'taus', TAUS, 'seed', seed);
    out.tpoint = cellfun(@(s) s.tpoint, res);                                  % seconds per point fit, one value per sample
    out.tinf   = cellfun(@(s) s.tinf,   res);                                  % seconds per sample for the multiplier fits (NaN if none)
    out.total_minutes = toc(t0) / 60;                                          % wall-clock time for this sample size
    if doInf
        tmp = cellfun(@(s) s.se_cluster, res, 'UniformOutput', false);  out.se_cluster = cat(3, tmp{:});
        tmp = cellfun(@(s) s.se_member,  res, 'UniformOutput', false);  out.se_member  = cat(3, tmp{:});
        out.nvalid = [cellfun(@(s) s.nvalid(1), res), cellfun(@(s) s.nvalid(2), res)];
        out.Bmult = Bmult;
    end
    save(fullfile(outdir, sprintf('first_design_n%d.mat', n)), '-struct', 'out');
    fprintf('n = %d: %d of %d samples kept (%d failed paths), censoring rate %.3f, %.1f min\n', n, nrep, R, fails, cens, toc(t0)/60);
    fprintf('  mean time of one point fit: %.3f s', mean(out.tpoint));
    if doInf, fprintf(';  mean time of the %d multiplier fits of one sample (both schemes): %.1f s', 2*Bmult, mean(out.tinf)); end
    fprintf('\n');
    timeRows(end+1, :) = {n, nrep, mean(out.tpoint), mean(out.tinf), 2*Bmult*doInf, out.total_minutes};   %#ok<AGROW>
    rows = [rows; summarize(out, doInf)];   %#ok<AGROW>
end

T = cell2table(rows, 'VariableNames', {'n', 'tau', 'coef', 'truth', 'nrep', 'bias', 'ESD', 'ASE_cluster', 'ASE_member', 'CP_cluster', 'CP_member', 'AIL_cluster', 'AIL_member'});
writetable(T, fullfile(outdir, 'first_design_summary.csv'));
Ttime = cell2table(timeRows, 'VariableNames', {'n', 'nrep', 'sec_per_point_fit', 'sec_multiplier_fits_per_sample', 'n_multiplier_fits', 'total_minutes'});
writetable(Ttime, fullfile(outdir, 'first_design_time.csv'));
disp(Ttime);
disp(T);
fprintf('Results saved in %s\n', outdir);
end

% ----------------------------------------------------------------------------------------------
function r = onerep(n, doInf, Bmult, grid, tidx, seed, r_id)
% One Monte Carlo sample: point estimate and, if doInf, multiplier standard errors under both schemes.
rng(mod(seed * 1000003 + n * 7919 + r_id, 2^32 - 2), 'twister');
[Z, y, ev] = gen_first(n);
m = numel(y);
G = numel(grid);
tp = tic;
[est, ok] = cqr_fit_path(Z, y, ev, ones(m, 1), grid);
r.tpoint = toc(tp);                                  % seconds for one fit of the whole coefficient path
if ok < G, r = []; return; end
r.est = est(tidx, :);
r.cens = 1 - mean(ev);
r.tinf = NaN;
ti = tic;
if doInf
    schemes = {'cluster', 'member'};
    r.nvalid = zeros(1, 2);
    for s = 1:2
        Rm = nan(Bmult, numel(tidx), 3);  nv = 0;
        for b = 1:Bmult
            if s == 1
                w = repelem(-log(rand(n, 1)), 2);        % one weight per cluster (rows are cluster by cluster)
            else
                w = -log(rand(m, 1));                     % one weight per row (ignores the clustering)
            end
            [e2, ok2] = cqr_fit_path(Z, y, ev, w, grid);
            if ok2 == G, nv = nv + 1; Rm(nv, :, :) = reshape(e2(tidx, :), 1, numel(tidx), 3); end
        end
        r.(['se_' schemes{s}]) = reshape(std(Rm(1:nv, :, :), 0, 1), numel(tidx), 3);
        r.nvalid(s) = nv;
    end
    r.tinf = toc(ti);                                % seconds for all multiplier fits of this sample (both schemes)
end
end

function [Z, y, ev] = gen_first(n)
D = double(rand(n, 1) < 0.5);
e = sqrt(0.6) * randn(n, 1) + sqrt(0.4) * randn(n, 2);       % corr 0.60
V = sqrt(0.35) * randn(n, 1) + sqrt(0.65) * randn(n, 2);     % corr 0.35
lt = 0.5 * D + [0 0.35] + 0.70 * e;
lc = 0.85 + 0.15 * D + 0.90 * V;
y  = reshape(min(lt, lc).', [], 1);                           % rows: cluster 1 member 1, cluster 1 member 2, cluster 2 member 1, ...
ev = reshape(double(lt <= lc).', [], 1);
Z  = [ones(2*n, 1), repelem(D, 2), repmat([0; 1], n, 1)];
end

function rows = summarize(out, doInf)
names = {'Intercept', 'Treatment', 'Shift of T2'};
rows = cell(0, 13);
for t = 1:numel(out.taus)
    tau = out.taus(t);
    truth = [0.70 * (-sqrt(2) * erfcinv(2 * tau)), 0.50, 0.35];
    for k = 1:3
        e = squeeze(out.est(t, k, :));
        bias = mean(e) - truth(k);  esd = std(e);
        if doInf
            sc = squeeze(out.se_cluster(t, k, :));  sm = squeeze(out.se_member(t, k, :));
            ase_c = mean(sc);  ase_m = mean(sm);
            cp_c = mean(abs(e - truth(k)) <= 1.96 * sc);  cp_m = mean(abs(e - truth(k)) <= 1.96 * sm);
            ail_c = mean(2 * 1.96 * sc);  ail_m = mean(2 * 1.96 * sm);
        else
            ase_c = NaN; ase_m = NaN; cp_c = NaN; cp_m = NaN; ail_c = NaN; ail_m = NaN;
        end
        rows(end+1, :) = {out.n, tau, names{k}, truth(k), out.nrep, bias, esd, ase_c, ase_m, cp_c, cp_m, ail_c, ail_m};   %#ok<AGROW>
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

function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end
