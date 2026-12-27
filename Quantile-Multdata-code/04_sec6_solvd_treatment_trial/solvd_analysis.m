% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 6 SOLVD Treatment Trial data
% PRODUCES: Table 6, the constant-effect tests and the coefficients behind Figure 5
% DATA: the SOLVD Treatment Trial data (BioLINCC, RMDA request 18202) are NOT distributed with this code and must stay on the approved investigator's computer. Only aggregate output is written.
%
function out = solvd_analysis(dataDir, varargin)
% Marginal quantile regression for clustered (nested) failure times in the SOLVD Treatment Trial.
%   Margin 1 = death or first CHF hospitalization (EPX, EPXTIME)   [composite]
%   Margin 2 = all-cause death, preliminary+final form (EP1, FUTIME) [component, nested in margin 1]
%   Cluster  = participant (two margins per participant).
%
% Usage (run on YOUR computer only; individual-level data must not leave it):
%   solvd_analysis('synthetic')                  % self-test on fake data, no real data needed
%   solvd_analysis('C:\path\to\ClinTrials')      % real data; folder holding sep_lad2 and sef_lad2 (.xpt or .csv)
%   solvd_analysis(dir, 'B',500, 'Bboot',200)         % the settings of the paper (see run_solvd_final)
%
% Only aggregate results are printed/written (coefficients, SEs, p-values, counts).
% results_paths.csv holds the three effect paths for the paper's figure.
% It never prints individual rows. Share only results_*.csv and the console summary.
%
% Needs: cqr_fit_path.m (same folder), Optimization Toolbox (linprog).
% Variable names follow the SOLVD LAD documentation: SEP_LAD2 (ID_SOL, TRTMENT, EP1, FUTIME, EPX, EPXTIME),
% SEF_LAD2 (ID_SOL, TRIAL, SEF_AGE, SEF13Z1). Edit the NAMES block if yours differ.

p = inputParser;
addParameter(p, 'B', 500);                 % multiplier draws per scheme
addParameter(p, 'Bboot', 0);               % cluster-bootstrap resamples (0 = skip)
addParameter(p, 'step', 0.01);             % tau grid step
addParameter(p, 'taumax', 0.30);           % deaths are ~40%, so tau must stay below this
addParameter(p, 'report', [0.10 0.20 0.30]); % tau values reported in the table
addParameter(p, 'win', [0.10 0.30]);       % tau window for simultaneous bands and constancy test
addParameter(p, 'covs', {'age', 'ef'});    % covariates: age and ejection fraction (ef)
addParameter(p, 'parallel', true);         % resample in parallel (needs Parallel Computing Toolbox); false = serial
addParameter(p, 'seed', 2026);
addParameter(p, 'outdir', 'solvd_results');
parse(p, varargin{:});
o = p.Results;
rng(o.seed);
if ~exist(o.outdir, 'dir'), mkdir(o.outdir); end

% ---------------- load -------------------------------------------------------------------
if strcmpi(dataDir, 'synthetic')
    [SEP, SEF] = make_synthetic(2569 + 4228);
    fprintf('SYNTHETIC data (no real data used)\n');
else
    SEP = read_any(dataDir, 'sep_lad2');
    SEF = read_any(dataDir, 'sef_lad2');
end
SEP.Properties.VariableNames = lower(SEP.Properties.VariableNames);
SEF.Properties.VariableNames = lower(SEF.Properties.VariableNames);

% NAMES (lower case)
N.id = 'id_sol';  N.trt = 'trtment';  N.ev1 = 'epx';  N.t1 = 'epxtime';  N.ev2 = 'ep1';  N.t2 = 'futime';
N.trial = 'trial'; N.age = 'sef_age'; N.ef = 'sef13z1';

% keep one row per participant in SEF (eligibility form)
[~, ia] = unique(strtrim(string(SEF.(N.id))), 'stable');
SEF = SEF(ia, :);
sep_id = strtrim(string(SEP.(N.id)));  sef_id = strtrim(string(SEF.(N.id)));
[tf, loc] = ismember(sep_id, sef_id);
fprintf('SEP participants %d (documentation: 6797), matched to SEF %d\n', height(SEP), sum(tf));
if ~strcmpi(dataDir,'synthetic')
    fprintf('Whole-file check vs documentation: EP1=1 %d (1609), EPX=1 %d (2302)\n', sum(SEP.ep1==1), sum(SEP.epx==1));
end

trial = strings(height(SEP), 1);  trial(tf) = strtrim(string(SEF.(N.trial)(loc(tf))));
treat = strtrim(string(SEP.(N.trt)));
fprintf('TRTMENT categories (counts): '); print_counts(treat);
fprintf('TRIAL categories (counts): ');   print_counts(trial);
keep = tf & (trial == "T");
fprintf('Treatment Trial participants kept: %d\n', sum(keep));
if ~strcmpi(dataDir,'synthetic')
    fprintf('Treatment Trial by arm: ENAL %d (documentation: 1285), PLAC %d (1284)\n', sum(keep & treat=="ENAL"), sum(keep & treat=="PLAC"));
end

trt = double(treat(keep) == "ENAL");
ev1 = double(SEP.(N.ev1)(keep));  t1 = double(SEP.(N.t1)(keep));
ev2 = double(SEP.(N.ev2)(keep));  t2 = double(SEP.(N.t2)(keep));
li = loc(keep);

% covariates
X = zeros(sum(keep), 0);  xn = {};
for c = o.covs(:)'
    switch c{1}
        case 'age',  v = double(SEF.(N.age)(li));   X = [X, zs(v)];  xn{end+1} = 'age';  %#ok<AGROW>
        case 'ef',   v = double(SEF.(N.ef)(li));    X = [X, zs(v)];  xn{end+1} = 'ef';   %#ok<AGROW>
    end
end

% complete cases
cc = all(isfinite([trt ev1 t1 ev2 t2 X]), 2);
fprintf('Complete cases: %d of %d (dropped %d)\n', sum(cc), numel(cc), sum(~cc));
trt = trt(cc); ev1 = ev1(cc); t1 = t1(cc); ev2 = ev2(cc); t2 = t2(cc); X = X(cc, :);  n = numel(trt);

% sanity on the nested structure (aggregate counts only)
fprintf('Deaths %d (treated %d, control %d); composite events %d (treated %d, control %d)\n', sum(ev2), sum(ev2 & trt==1), sum(ev2 & trt==0), sum(ev1), sum(ev1 & trt==1), sum(ev1 & trt==0));
fprintf('Check nesting: deaths without composite event: %d ; death time != composite time among deaths: %d ; composite time > follow-up time: %d ; times <= 0: %d\n', ...
    sum(ev2 & ~ev1), sum(ev2 & (t1 ~= t2)), sum(t1 > t2), sum(t1 <= 0 | t2 <= 0));
t1 = max(t1, 1);  t2 = max(t2, 1);          % whole days; a time of 0 is treated as 1 day
% ---------------- design: stacked margins [composite; death] -----------------------------
t  = [trt; trt];  ty = [zeros(n, 1); ones(n, 1)];
Z  = [ones(2*n, 1), t, ty, t .* ty, [X; X]];
y  = log([t1; t2]);  ev = [ev1; ev2];
names = [{'intercept', 'treatment (composite)', 'margin (death)', 'interaction (death - composite)'}, xn];
P = size(Z, 2);  grid = (0:o.step:o.taumax)';  G = numel(grid);
win = find(grid >= o.win(1) - 1e-9 & grid <= o.win(2) + 1e-9);

tPoint = tic;
[est, ok] = cqr_fit_path(Z, y, ev, ones(2*n, 1), grid);
tPoint = toc(tPoint);
fprintf('Point-estimate path (%d tau values, %d rows): %.2f s\n', G, 2*n, tPoint);
if ok < G, error('The point-estimate path failed at tau = %.2f; lower taumax.', grid(ok+1)); end

% ---------------- resampling -------------------------------------------------------------
% The random weights are drawn on the client, in the same order as in the serial version, so the
% results are identical to the serial run with the same seed; only the linear programs run in parallel.
sch = {'cluster', 'member', 'boot'};  nd = [o.B, o.B, o.Bboot];
usePar = o.parallel && license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel'));
nWork = 0;
if usePar
    try
        pl = gcp;                                                % starts the pool if none is open
        nWork = pl.NumWorkers;
        here = fileparts(which('cqr_fit_path'));
        if ~isempty(here), pctRunOnAll(sprintf('addpath(''%s'')', here)); end
        fprintf('Parallel resampling on %d workers\n', nWork);
    catch ME
        fprintf('Could not start the parallel pool (%s).\n', strtrim(ME.message));
        usePar = false;  nWork = 0;
    end
end
if ~usePar

    fprintf('Serial resampling (no Parallel Computing Toolbox, or option parallel=false)\n');
end
SD = struct();  R = struct();  tScheme = nan(1, 3);  tAll = tic;
for s = 1:3
    if nd(s) < 2, continue; end
    Bs = nd(s);
    Wf = zeros(2*n, Bs);                                          % one column of weights per draw
    for b = 1:Bs
        switch s
            case 1, wc = -log(rand(n, 1));  Wf(:, b) = [wc; wc];
            case 2, Wf(:, b) = -log(rand(2*n, 1));
            case 3, wc = accumarray(randi(n, n, 1), 1, [n 1]);  Wf(:, b) = [wc; wc];
        end
    end
    outp = cell(Bs, 1);
    dq = [];
    if usePar
        dq = parallel.pool.DataQueue;  tick(Bs, sch{s}, true);
        afterEach(dq, @(~) tick(Bs, sch{s}, false));
    else
        tick(Bs, sch{s}, true);
    end
    tS = tic;
    parfor (b = 1:Bs, nWork)
        [e2, ok2] = cqr_fit_path(Z, y, ev, Wf(:, b), grid);
        if ok2 == G, outp{b} = e2; end
        if usePar, send(dq, b); end
    end
    valid = find(~cellfun(@isempty, outp));  nv = numel(valid);
    Rm = nan(nv, G, P);
    for q = 1:nv, Rm(q, :, :) = reshape(outp{valid(q)}, 1, G, P); end
    SD.(sch{s}) = reshape(std(Rm, 0, 1), G, P);  R.(sch{s}) = Rm;
    tScheme(s) = toc(tS);
    fprintf('%s: %d valid resamples, %.1f s in total (%.2f s per draw)\n', sch{s}, nv, tScheme(s), tScheme(s)/Bs);
end

% ---------------- tables -----------------------------------------------------------------
rows = {};  key = [2 4];                       % treatment effect on composite, and the interaction
for k = 1:P
    for tau = o.report
        g = find(abs(grid - tau) < 1e-9);
        r = {names{k}, tau, est(g, k)};
        for s = 1:2
            sd = SD.(sch{s})(g, k);  z = est(g, k) / sd;
            r = [r, {sd, z, erfc(abs(z) / sqrt(2))}]; %#ok<AGROW>
        end
        if isfield(SD, 'boot'), r = [r, {SD.boot(g, k)}]; else, r = [r, {NaN}]; end
        rows(end+1, :) = r; %#ok<AGROW>
    end
end
% contrast: treatment effect on the death margin = treatment (composite) + interaction (death - composite)
for tau = o.report
    g = find(abs(grid - tau) < 1e-9);  e = est(g, 2) + est(g, 4);
    r = {'treatment (death) = trt + interaction', tau, e};
    for s = 1:2
        sd = std(R.(sch{s})(:, g, 2) + R.(sch{s})(:, g, 4), 0, 1);  z = e / sd;
        r = [r, {sd, z, erfc(abs(z) / sqrt(2))}]; %#ok<AGROW>
    end
    if isfield(SD, 'boot'), r = [r, {std(R.boot(:, g, 2) + R.boot(:, g, 4), 0, 1)}]; else, r = [r, {NaN}]; end
    rows(end+1, :) = r; %#ok<AGROW>
end
T = cell2table(rows, 'VariableNames', {'coef', 'tau', 'est', 'se_cluster', 'z_cluster', 'p_cluster', 'se_member', 'z_member', 'p_member', 'se_boot'});
writetable(T, fullfile(o.outdir, 'results_coefficients.csv'));
disp(T);

% simultaneous bands and constancy tests
res = struct();
for j = 1:numel(key)
    k = key(j);  nm = matlab.lang.makeValidName(names{k});
    for s = 1:2
        Rk = reshape(R.(sch{s})(:, win, k), [], numel(win));
        sd = SD.(sch{s})(win, k)';  ek = est(win, k)';
        dev = (Rk - ek) ./ sd;
        c = qtl(max(abs(dev), [], 2), 0.95);
        stat = max(abs(ek - mean(ek)));
        Rc = Rk - mean(Rk, 2);
        ref = max(abs(Rc - (ek - mean(ek))), [], 2);
        res.(nm).(sch{s}).supt_c = c;
        res.(nm).(sch{s}).band_excludes_0 = mean(abs(ek) > c * sd);
        res.(nm).(sch{s}).const_stat = stat;
        res.(nm).(sch{s}).const_p = mean(ref >= stat);
        fprintf('%-34s %-8s sup-t c=%.2f, share of tau in window with band excluding 0: %.2f, constant-effect p=%.3f\n', ...
            names{k}, sch{s}, c, res.(nm).(sch{s}).band_excludes_0, res.(nm).(sch{s}).const_p);
    end
end
% ---------------- paths for the paper's figure (aggregates only, no individual data) -----
% Writes results_paths.csv: for the effect on the composite, the effect on death (= trt + interaction) and
% the interaction, at every tau of the window: estimate, standard errors of the three schemes, and the
% sup-t critical values of the cluster and the member-wise scheme.
effn = {'composite', 'death', 'interaction'};
PT = table();
for q = 1:3
    switch q
        case 1, ek = est(:, 2);             pick = @(A) A(:, :, 2);
        case 2, ek = est(:, 2) + est(:, 4); pick = @(A) A(:, :, 2) + A(:, :, 4);
        case 3, ek = est(:, 4);             pick = @(A) A(:, :, 4);
    end
    se = nan(G, 3);  cs = nan(1, 2);
    for s = 1:3
        if ~isfield(R, sch{s}), continue; end
        Rs = pick(R.(sch{s}));                       % draws x G
        se(:, s) = std(Rs, 0, 1)';
        if s <= 2
            dev = (Rs(:, win) - ek(win)') ./ se(win, s)';
            cs(s) = qtl(max(abs(dev), [], 2), 0.95);
        end
    end
    m = numel(win);
    PT = [PT; table(repmat(string(effn{q}), m, 1), grid(win), ek(win), se(win, 1), se(win, 2), se(win, 3), ...
        repmat(cs(1), m, 1), repmat(cs(2), m, 1), ...
        'VariableNames', {'effect', 'tau', 'estimate', 'se_cluster', 'se_member', 'se_boot', 'supt_c_cluster', 'supt_c_member'})]; %#ok<AGROW>
end
writetable(PT, fullfile(o.outdir, 'results_paths.csv'));
fprintf('Wrote %s (aggregate path results for the figure)\n', fullfile(o.outdir, 'results_paths.csv'));
save(fullfile(o.outdir, 'results.mat'), 'est', 'SD', 'grid', 'names', 'res', 'T', 'o');   % aggregates only, no data

out.timing = struct('point_s', tPoint, 'cluster_s', tScheme(1), 'member_s', tScheme(2), 'boot_s', tScheme(3), 'resampling_total_s', toc(tAll));
out.est = est; out.SD = SD; out.names = names; out.T = T; out.res = res; out.n = n;
fprintf('\nDone. Aggregate results are in %s (send only these).\n', o.outdir);
end

% =====================================================================================
function tick(total, label, reset)
persistent k t0
if reset, k = 0;  t0 = tic;  return; end
k = k + 1;
if k == 1 || mod(k, 20) == 0 || k == total
    el = toc(t0);  fprintf('  %s %d/%d  elapsed %.1f s  remaining ~%.1f s\n', label, k, total, el, el/k*(total-k));
end
end

function v = zs(v), v = (v - mean(v, 'omitnan')) ./ std(v, 'omitnan'); end

function q = qtl(x, pr)
x = sort(x(:));  q = x(max(1, ceil(pr * numel(x))));
end

function print_counts(s)
[u, ~, k] = unique(s);  cnt = accumarray(k, 1);
for i = 1:numel(u), fprintf('[%s]=%d ', u(i), cnt(i)); end
fprintf('\n');
end

function T = read_any(d, base)
% prefers the original SAS XPORT (.xpt) if present, else the CSV copy; sas7bdat is not read
f = [dir(fullfile(d, '**', [base '.xpt'])); dir(fullfile(d, '**', [base '.csv']))];
if isempty(f), error('No %s.csv or %s.xpt found under %s', base, base, d); end
fn = fullfile(f(1).folder, f(1).name);
[~, ~, ext] = fileparts(fn);
if strcmpi(ext, '.xpt'), T = xptread(fn); else, T = readtable(fn, 'TextType', 'string'); end
fprintf('read %s (%d rows, %d columns)\n', f(1).name, height(T), width(T));
end

function [SEP, SEF] = make_synthetic(N)
% fake data with the same variable names, for testing the pipeline only
id = "SOL" + string((1:N)');
trial = repmat("P", N, 1);  trial(1:2569) = "T";
trt = repmat("PLAC", N, 1);  trt(rand(N, 1) < 0.5) = "ENAL";
age = round(60 + 10*randn(N, 1));  ef = round(25 + 6*randn(N, 1));  
a = (trt == "ENAL");
lD = 7.0 + 0.2*a + 0.03*(age-60)/10 + 0.1*(ef-25)/6 + 0.9*log(-log(rand(N, 1)));
lH = 6.5 + 0.4*a + 0.03*(age-60)/10 + 0.1*(ef-25)/6 + 0.9*log(-log(rand(N, 1)));
C = ceil(750 + 1100*rand(N, 1));
TD = ceil(exp(lD));  TH = ceil(exp(lH));  T1 = min(TD, TH);
FUTIME = min(TD, C);  EP1 = double(TD <= C);
EPXTIME = min(T1, C);  EPX = double(T1 <= C);
SEP = table(id, trt, EP1, FUTIME, EPX, EPXTIME, 'VariableNames', {'ID_SOL', 'TRTMENT', 'EP1', 'FUTIME', 'EPX', 'EPXTIME'});
SEF = table(id, trial, age, ef, 'VariableNames', {'ID_SOL', 'TRIAL', 'SEF_AGE', 'SEF13Z1'});
end
