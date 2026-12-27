% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 6 SOLVD Treatment Trial data
% PRODUCES: Tables 6 and the coefficients behind Figures 5-7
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
%   solvd_analysis(dir, 'B',500, 'step',0.05, 'covs',{'age','ef','sex','nyha'}, 'center',false)
%
% Only aggregate results are printed/written (coefficients, SEs, p-values, figures, counts).
% results_paths.csv (added 2026-12-15) holds the three effect paths for the paper's figure.
% It never prints individual rows. Share only results_*.csv, figures and console summary.
%
% Needs: cqr_fit_path.m (same folder), Optimization Toolbox (linprog).
% Variable names follow the SOLVD LAD documentation: SEP_LAD2 (ID_SOL, TRTMENT, EP1, FUTIME, EPX, EPXTIME),
% SEF_LAD2 (ID_SOL, TRIAL, SEF_AGE, SEF9, SEF13Z1, SEF31, HOSPCODE). Edit the NAMES block if yours differ.

p = inputParser;
addParameter(p, 'B', 500);                 % multiplier draws per scheme
addParameter(p, 'Bboot', 0);               % cluster-bootstrap resamples (0 = skip)
addParameter(p, 'step', 0.01);             % tau grid step
addParameter(p, 'taumax', 0.30);           % deaths are ~40%, so tau must stay below this
addParameter(p, 'report', [0.10 0.20 0.30]); % tau values reported in the table
addParameter(p, 'win', [0.10 0.30]);       % tau window for simultaneous bands and constancy test
addParameter(p, 'covs', {'age', 'ef'});    % any of age, ef, sex, nyha, na (sodium)
addParameter(p, 'center', false);          % add clinic indicators (sensitivity analysis)
addParameter(p, 'minclinic', 30);          % clinics with fewer participants are pooled into the reference group
addParameter(p, 'margins', 'both');       % 'both' (default) or 'composite' (composite endpoint alone, one row per participant)
addParameter(p, 'sepcov', false);          % true: age, EF (and all covariates) get their own coefficients for each margin
addParameter(p, 'method', 'quantile');     % 'quantile' (default) or 'weibull' (constant-effect Weibull AFT, for comparison)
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
N.trial = 'trial'; N.age = 'sef_age'; N.sex = 'sef9'; N.ef = 'sef13z1'; N.nyha = 'sef31'; N.na = 'sef23'; N.center = 'hospcode';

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
        case 'nyha', v = double(SEF.(N.nyha)(li));  X = [X, zs(v)];  xn{end+1} = 'nyha'; %#ok<AGROW>
        case 'na',   v = double(SEF.(N.na)(li));    X = [X, zs(v)];  xn{end+1} = 'sodium'; %#ok<AGROW>
        case 'sex'
            s = upper(strtrim(string(SEF.(N.sex)(li))));
            fprintf('SEX categories (counts): '); print_counts(s);
            X = [X, double(s == "F" | s == "2")]; xn{end+1} = 'female'; %#ok<AGROW>   % check coding above
    end
end
if o.center
    cen = strtrim(string(SEF.(N.center)(li)));
    [u, ~, k] = unique(cen);  cnt = accumarray(k, 1);
    big = u(cnt >= o.minclinic);              % pool small clinics into the reference group (option 'minclinic')
    fprintf('Clinic indicators: %d groups kept (>= %d participants), the rest pooled as reference\n', numel(big) - 1, o.minclinic);
    for j = 2:numel(big), X = [X, double(cen == big(j))]; xn{end+1} = "clinic" + big(j); end %#ok<AGROW>
    xn = cellstr(string(xn));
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
if strcmpi(o.margins, 'composite')
    out = composite_run(o, trt, X, t1, ev1, xn);
    return;
end
if strcmpi(o.method, 'weibull')
    out = weibull_run(o, trt, X, t1, ev1, t2, ev2, xn);
    return;
end

% ---------------- design: stacked margins [composite; death] -----------------------------
t  = [trt; trt];  ty = [zeros(n, 1); ones(n, 1)];
Z  = [ones(2*n, 1), t, ty, t .* ty, [X; X]];
if o.sepcov, Z = [Z, [zeros(n, size(X, 2)); X]]; end     % covariate-by-margin terms
y  = log([t1; t2]);  ev = [ev1; ev2];
names = [{'intercept', 'treatment (composite)', 'margin (death)', 'interaction (death - composite)'}, xn];
if o.sepcov, names = [names, cellfun(@(v) [v ' x margin'], xn, 'UniformOutput', false)]; end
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

% ---------------- figure -----------------------------------------------------------------
fig = figure('Visible', 'off', 'Position', [100 100 900 360]);
for j = 1:2
    k = key(j);  subplot(1, 2, j);  hold on;
    sdc = SD.cluster(:, k);  sdm = SD.member(:, k);
    cc_ = res.(matlab.lang.makeValidName(names{k})).cluster.supt_c;
    fill([grid(win); flipud(grid(win))], [est(win, k) - cc_ * sdc(win); flipud(est(win, k) + cc_ * sdc(win))], [0.8 0.88 1], 'EdgeColor', 'none');
    plot(grid(win), est(win, k) + 1.96 * sdm(win), ':', 'Color', [0.85 0.33 0.1]);  plot(grid(win), est(win, k) - 1.96 * sdm(win), ':', 'Color', [0.85 0.33 0.1]);
    plot(grid(win), est(win, k), 'b-o', 'LineWidth', 1.5);  yline(0, 'k--');
    xlabel('\tau');  ylabel('coefficient (log time)');  title(names{k});
end
legend({'sup-t band (cluster)', 'member-wise 95% (dotted)'}, 'Location', 'best');
exportgraphics(fig, fullfile(o.outdir, 'fig_solvd_paths.png'), 'Resolution', 200);  close(fig);

out.timing = struct('point_s', tPoint, 'cluster_s', tScheme(1), 'member_s', tScheme(2), 'boot_s', tScheme(3), 'resampling_total_s', toc(tAll));
out.est = est; out.SD = SD; out.names = names; out.T = T; out.res = res; out.n = n;
fprintf('\nDone. Aggregate results are in %s (send only these).\n', o.outdir);
end

% =====================================================================================
function out = composite_run(o, trt, X, t1, ev1, xn)
% Composite endpoint alone: Peng-Huang estimator, one row per participant (the participants are the independent units).
% Writes results_paths_composite.csv (treatment effect path) and results_composite_coefficients.csv.
n = numel(trt);  Zc = [ones(n, 1), trt, X];  yc = log(t1);  P = size(Zc, 2);
names = [{'intercept', 'treatment (composite)'}, xn];
grid = (0:o.step:o.taumax)';  G = numel(grid);
[est, ok] = cqr_fit_path(Zc, yc, ev1, ones(n, 1), grid);
if ok < G
    fprintf('Point-estimate path solved up to tau = %.3f only (requested %.3f); the grid is cut there.\n', grid(max(ok,1)), o.taumax);
    G = ok;  grid = grid(1:G);  est = est(1:G, :);
end
fprintf('Composite endpoint: %d participants, %d events (%.1f%%), tau grid 0 to %.3f (%d points)\n', n, sum(ev1), 100*mean(ev1), grid(end), G);
win = find(grid >= o.win(1) - 1e-9);
usePar = o.parallel && license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel'));
nWork = 0;
if usePar
    try
        pl = gcp;  nWork = pl.NumWorkers;
        here = fileparts(which('cqr_fit_path'));
        if ~isempty(here), pctRunOnAll(sprintf('addpath(''%s'')', here)); end
    catch
        nWork = 0;  usePar = false;
    end
end
B = o.B;  Wf = zeros(n, B);
for b = 1:B, Wf(:, b) = -log(rand(n, 1)); end
outp = cell(B, 1);  gridc = grid;  tS = tic;
parfor (b = 1:B, nWork)
    [e2, ok2] = cqr_fit_path(Zc, yc, ev1, Wf(:, b), gridc);
    if ok2 >= numel(gridc), outp{b} = e2(1:numel(gridc), :); end
end
valid = find(~cellfun(@isempty, outp));  nv = numel(valid);
fprintf('%d of %d resampled paths reach tau = %.3f (%.1f s)\n', nv, B, grid(end), toc(tS));
Rm = nan(nv, G, P);
for q = 1:nv, Rm(q, :, :) = reshape(outp{valid(q)}, 1, G, P); end
SDc = reshape(std(Rm, 0, 1), G, P);
k = 2;                                              % treatment
dev = (reshape(Rm(:, win, k), nv, []) - est(win, k)') ./ SDc(win, k)';
c = sort(max(abs(dev), [], 2));  c = c(max(1, ceil(0.95 * nv)));
Tp = table(repmat("composite", numel(win), 1), grid(win), est(win, k), SDc(win, k), repmat(c, numel(win), 1), ...
    'VariableNames', {'effect', 'tau', 'estimate', 'se_cluster', 'supt_c_cluster'});
writetable(Tp, fullfile(o.outdir, 'results_paths_composite.csv'));
rows = {};
for kk = 1:P
    for tau = [0.10 0.25 0.35 0.45]
        g = find(abs(grid - tau) < 1e-9);  if isempty(g), continue; end
        z = est(g, kk) / SDc(g, kk);
        rows(end+1, :) = {names{kk}, tau, est(g, kk), SDc(g, kk), z, erfc(abs(z) / sqrt(2))}; %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'coef', 'tau', 'est', 'se', 'z', 'p'});
writetable(T, fullfile(o.outdir, 'results_composite_coefficients.csv'));  disp(T);
ek = est(win, k)';  stat = max(abs(ek - mean(ek)));
Rc = reshape(Rm(:, win, k), nv, []);  Rc = Rc - mean(Rc, 2);
pconst = mean(max(abs(Rc - (ek - mean(ek))), [], 2) >= stat);
fprintf('Treatment effect: sup-t c = %.2f over tau in [%.2f, %.2f]; constant-effect test p = %.3f\n', c, grid(win(1)), grid(end), pconst);
out = struct('est', est, 'SD', SDc, 'grid', grid, 'c', c, 'pconst', pconst);
fprintf('\nDone. Send %s and %s (aggregates only).\n', fullfile(o.outdir, 'results_paths_composite.csv'), fullfile(o.outdir, 'results_composite_coefficients.csv'));
end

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
age = round(60 + 10*randn(N, 1));  ef = round(25 + 6*randn(N, 1));  nyha = randi(3, N, 1);
sex = repmat("M", N, 1);  sex(rand(N, 1) < 0.2) = "F";  na = round(139 + 3*randn(N, 1));
a = (trt == "ENAL");
lD = 7.0 + 0.2*a + 0.03*(age-60)/10 + 0.1*(ef-25)/6 + 0.9*log(-log(rand(N, 1)));
lH = 6.5 + 0.4*a + 0.03*(age-60)/10 + 0.1*(ef-25)/6 + 0.9*log(-log(rand(N, 1)));
C = ceil(750 + 1100*rand(N, 1));
TD = ceil(exp(lD));  TH = ceil(exp(lH));  T1 = min(TD, TH);
FUTIME = min(TD, C);  EP1 = double(TD <= C);
EPXTIME = min(T1, C);  EPX = double(T1 <= C);
SEP = table(id, trt, EP1, FUTIME, EPX, EPXTIME, 'VariableNames', {'ID_SOL', 'TRTMENT', 'EP1', 'FUTIME', 'EPX', 'EPXTIME'});
SEF = table(id, trial, age, sex, ef, nyha, na, randi(23, N, 1), 'VariableNames', {'ID_SOL', 'TRIAL', 'SEF_AGE', 'SEF9', 'SEF13Z1', 'SEF31', 'SEF23', 'HOSPCODE'});
end


% =====================================================================================
function out = weibull_run(o, trt, X, t1, ev1, t2, ev2, xn)
% Constant-effect Weibull AFT model for each margin, fitted by maximum likelihood, with the two margins of a
% participant in one cluster.  log T = Z*b + sigma*W (W standard minimum extreme value).  The covariance of the
% two margins comes from the cluster sandwich; the "member-wise" (independent) version drops the cross terms.
% Writes weibull_results.csv (aggregates only).
n = numel(trt);  Z = [ones(n, 1), trt, X];  q = size(Z, 2);  np = q + 1;
Y = [log(t1), log(t2)];  E = [ev1, ev2];
th = zeros(2*np, 1);
for m = 1:2
    ols = Z \ Y(:, m);  th((m-1)*np + (1:np)) = [ols; 0];
    f = @(v) -sum(wll(v, Z, Y(:, m), E(:, m)));
    opt = optimset('TolX', 1e-10, 'TolFun', 1e-12, 'MaxIter', 40000, 'MaxFunEvals', 80000, 'Display', 'off');
    v = th((m-1)*np + (1:np));
    for rr = 1:4, v = fminsearch(f, v, opt); end             % restarts of the simplex
    th((m-1)*np + (1:np)) = v;
end
% cluster scores and Hessian by central differences
S = zeros(n, 2*np);  Hn = zeros(2*np);  h = 1e-5;
for j = 1:2*np
    d = zeros(2*np, 1);  d(j) = h;
    S(:, j) = (cll(th + d, Z, Y, E) - cll(th - d, Z, Y, E)) / (2*h);
end
for j = 1:2*np
    d = zeros(2*np, 1);  d(j) = h;
    Sp = scores(th + d, Z, Y, E, h);  Sm = scores(th - d, Z, Y, E, h);
    Hn(:, j) = (sum(Sp, 1)' - sum(Sm, 1)') / (2*h);
end
Hn = (Hn + Hn') / 2;  Bi = inv(-Hn);
Vc = Bi * (S' * S) * Bi';                                   % cluster sandwich (both margins together)
Mi = blkdiag(S(:, 1:np)' * S(:, 1:np), S(:, np+1:end)' * S(:, np+1:end));
Vi = Bi * Mi * Bi';                                         % margins treated as independent
nm = [{'intercept', 'treatment'}, xn, {'log sigma'}];
rows = {};
for m = 1:2
    for k = 1:np
        i = (m-1)*np + k;  mn = {'composite', 'death'};
        rows(end+1, :) = {mn{m}, nm{k}, th(i), sqrt(Vc(i, i)), sqrt(Vi(i, i))}; %#ok<AGROW>
    end
end
c = zeros(2*np, 1);  c(2) = -1;  c(np + 2) = 1;                % treatment effect on death minus on composite
e = c' * th;  sc = sqrt(c' * Vc * c);  si = sqrt(c' * Vi * c);
rows(end+1, :) = {'contrast', 'treatment death - composite', e, sc, si};
T = cell2table(rows, 'VariableNames', {'margin', 'coef', 'est', 'se_cluster', 'se_member'});
T.z_cluster = T.est ./ T.se_cluster;  T.p_cluster = erfc(abs(T.z_cluster) / sqrt(2));
T.z_member = T.est ./ T.se_member;    T.p_member = erfc(abs(T.z_member) / sqrt(2));
disp(T);
writetable(T, fullfile(o.outdir, 'weibull_results.csv'));
fprintf('Time ratios exp(beta): composite %.2f, death %.2f\n', exp(th(2)), exp(th(np + 2)));
fprintf('Contrast SE ratio member/cluster = %.2f\n', si / sc);
fprintf('Wrote %s (aggregates only)\n', fullfile(o.outdir, 'weibull_results.csv'));
out.T = T;
end

function l = wll(v, Z, y, ev)
% Weibull AFT log-likelihood contributions; v = [b; log sigma]
b = v(1:end-1);  s = exp(v(end));  z = (y - Z * b) / s;
l = ev .* (z - log(s)) - exp(z);
end

function l = cll(th, Z, Y, E)
% cluster log-likelihood: the two margins of a participant added
np = size(Z, 2) + 1;
l = wll(th(1:np), Z, Y(:, 1), E(:, 1)) + wll(th(np+1:end), Z, Y(:, 2), E(:, 2));
end

function S = scores(th, Z, Y, E, h)
S = zeros(numel(Y(:, 1)), numel(th));
for j = 1:numel(th)
    d = zeros(numel(th), 1);  d(j) = h;
    S(:, j) = (cll(th + d, Z, Y, E) - cll(th - d, Z, Y, E)) / (2*h);
end
end
