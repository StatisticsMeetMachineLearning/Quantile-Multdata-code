% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 6 SOLVD Treatment Trial data
% PRODUCES: comparison with the Kaplan-Meier weighted estimator of Yin and Cai (2005)
% DATA: the SOLVD Treatment Trial data (BioLINCC, RMDA request 18202) are NOT distributed with this code and must stay on the approved investigator's computer. Only aggregate output is written.
%
function compare_km_solvd(dataDir)
% Compares the proposed estimator with the Kaplan-Meier weighted estimator of Yin and Cai (2005) on the SOLVD Treatment Trial.
% Same data and same model as solvd_analysis.m:  log T = b0 + b1 trt + b2 margin + b3 trt*margin + b4 age + b5 EF,
% stacked over the composite endpoint (margin 0) and death (margin 1).
%
% Run (on YOUR computer only), in the folder with the .m files (needs cqr_fit_path.m and the Optimization Toolbox):
%     compare_km_solvd('C:\path\to\ClinTrials')
% Same folder as dataDir in run_solvd_final.m.  Takes a few minutes.
%
% Only aggregates are printed (point estimates).  Copy the printed text back; send no individual-level data.
%   proposed        : the estimator of the paper (all weights 1; point estimates are those of working independence)
%   YinCai pooled   : Kaplan-Meier weights from ONE censoring curve of all stacked records (as in Yin and Cai)
%   YinCai by margin: one Kaplan-Meier curve for each margin (composite, death)

SEP = read_any(dataDir, 'sep_lad2');
SEF = read_any(dataDir, 'sef_lad2');
SEP.Properties.VariableNames = lower(SEP.Properties.VariableNames);
SEF.Properties.VariableNames = lower(SEF.Properties.VariableNames);
[~, ia] = unique(strtrim(string(SEF.id_sol)), 'stable');
SEF = SEF(ia, :);
[tf, loc] = ismember(strtrim(string(SEP.id_sol)), strtrim(string(SEF.id_sol)));
trial = strings(height(SEP), 1);  trial(tf) = strtrim(string(SEF.trial(loc(tf))));
treat = strtrim(string(SEP.trtment));
keep = tf & (trial == "T");
trt = double(treat(keep) == "ENAL");
ev1 = double(SEP.epx(keep));  t1 = double(SEP.epxtime(keep));
ev2 = double(SEP.ep1(keep));  t2 = double(SEP.futime(keep));
li  = loc(keep);
X = [zs(double(SEF.sef_age(li))), zs(double(SEF.sef13z1(li)))];
cc = all(isfinite([trt ev1 t1 ev2 t2 X]), 2);
trt = trt(cc); ev1 = ev1(cc); t1 = max(t1(cc), 1); ev2 = ev2(cc); t2 = max(t2(cc), 1); X = X(cc, :);
n = numel(trt);  fprintf('n = %d participants\n', n);

t  = [trt; trt];  ty = [zeros(n, 1); ones(n, 1)];
Z  = [ones(2*n, 1), t, ty, t .* ty, [X; X]];
y  = log([t1; t2]);  ev = [ev1; ev2];
names = {'intercept', 'treatment (composite)', 'margin (death)', 'interaction', 'age', 'EF'};
taus = [0.10 0.25];
grid = (0:0.05:0.30)';

t0 = tic;
[est, ok] = cqr_fit_path(Z, y, ev, ones(2*n, 1), grid);
if ok < numel(grid), error('proposed estimator failed at tau = %.2f', grid(ok+1)); end
fprintf('proposed estimator done (%.0f s)\n', toc(t0));

for k = 1:numel(taus)
    tau = taus(k);
    bP = est(abs(grid - tau) < 1e-9, :)';
    fprintf('\nfitting Yin-Cai at tau = %.2f ...\n', tau);
    bY = yc_fit(Z, y, ev, tau, []);
    bS = yc_fit(Z, y, ev, tau, ty);
    if isempty(bY) || isempty(bS), fprintf('Yin-Cai fit failed at tau = %.2f\n', tau); continue; end
    fprintf('\n===== tau = %.2f: coefficients on the log-time scale =====\n', tau);
    fprintf('%-24s %10s %12s %12s %14s %14s\n', 'coefficient', 'proposed', 'YC pooled', 'YC by margin', 'YC pooled-prop', 'YC margin-prop');
    for j = 1:numel(names)
        fprintf('%-24s %10.4f %12.4f %12.4f %14.4f %14.4f\n', names{j}, bP(j), bY(j), bS(j), bY(j) - bP(j), bS(j) - bP(j));
    end
    effP = [bP(2), bP(2) + bP(4)];  effY = [bY(2), bY(2) + bY(4)];  effS = [bS(2), bS(2) + bS(4)];
    fprintf('treatment effect, composite: %.4f  %.4f  %.4f\n', effP(1), effY(1), effS(1));
    fprintf('treatment effect, death    : %.4f  %.4f  %.4f   (columns: proposed, YC pooled, YC by margin)\n', effP(2), effY(2), effS(2));
end
fprintf('\nTotal time %.1f minutes\n', toc(t0)/60);
end

function z = zs(v)
z = (v - mean(v, 'omitnan')) ./ std(v, 'omitnan');
end

function T = read_any(d, base)
f = [dir(fullfile(d, '**', [base '.xpt'])); dir(fullfile(d, '**', [base '.csv']))];
if isempty(f), error('No %s.csv or %s.xpt found under %s', base, base, d); end
fn = fullfile(f(1).folder, f(1).name);
[~, ~, ext] = fileparts(fn);
if strcmpi(ext, '.xpt'), T = xptread(fn); else, T = readtable(fn, 'TextType', 'string'); end
fprintf('read %s (%d rows, %d columns)\n', f(1).name, height(T), width(T));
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

