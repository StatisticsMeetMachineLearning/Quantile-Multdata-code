% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 6 SOLVD Treatment Trial data
% PRODUCES: comparison with the marginal Cox (WLW) model
% DATA: the SOLVD Treatment Trial data (BioLINCC, RMDA request 18202) are NOT distributed with this code and must stay on the approved investigator's computer. Only aggregate output is written.
%
function out = solvd_cox_compare(dataDir, varargin)
% SOLVD Treatment Trial: marginal Cox (Wei-Lin-Weissfeld, WLW) comparison for the paper.
%   solvd_cox_compare('C:\path\to\ClinTrials')
%   solvd_cox_compare(dir, 'covs', {'age','ef'})       % default
%   solvd_cox_compare(dir, 'covs', {})                 % treatment only
% Same data, margins and covariates as solvd_analysis.m:
%   margin 1 = death or first CHF hospitalization (EPX, EPXTIME)  [composite]
%   margin 2 = all-cause death (EP1, FUTIME)                      [nested in margin 1]
%   cluster  = participant.
% One Cox model per margin (Breslow ties), written from scratch, so no toolbox is needed.
% Standard errors:
%   WLW      : sandwich variance with participant as cluster, includes Cov(beta1, beta2)   <- analogue of the cluster multiplier
%   indep.   : treats the two margins as independent (cov = 0)                             <- analogue of the member-wise scheme
% Reported: log hazard ratio of treatment for each margin, and the contrast
%   (death) - (composite), which is the analogue of the 'interaction' in the quantile model.
% NOTE the sign: a positive quantile coefficient (later event time) corresponds to a NEGATIVE log hazard ratio.
% Only aggregates are printed and written (cox_results.csv). No individual rows leave your computer.
% Needs sep_lad2.csv and sef_lad2.csv in dataDir (the same files solvd_analysis.m reads).

p = inputParser;
addParameter(p, 'covs', {'age', 'ef'});
addParameter(p, 'outfile', 'cox_results.csv');
parse(p, varargin{:});  o = p.Results;

SEP = readtable(fullfile(dataDir, 'sep_lad2.csv'), 'VariableNamingRule', 'preserve');
SEF = readtable(fullfile(dataDir, 'sef_lad2.csv'), 'VariableNamingRule', 'preserve');
SEP.Properties.VariableNames = lower(SEP.Properties.VariableNames);
SEF.Properties.VariableNames = lower(SEF.Properties.VariableNames);
[~, ia] = unique(strtrim(string(SEF.id_sol)), 'stable');  SEF = SEF(ia, :);
[tf, loc] = ismember(strtrim(string(SEP.id_sol)), strtrim(string(SEF.id_sol)));
trial = strings(height(SEP), 1);  trial(tf) = strtrim(string(SEF.trial(loc(tf))));
treat = strtrim(string(SEP.trtment));
keep = tf & (trial == "T");
fprintf('Treatment Trial participants kept: %d (documentation: 2569)\n', sum(keep));
li = loc(keep);
trt = double(treat(keep) == "ENAL");
ev1 = double(SEP.epx(keep));  t1 = double(SEP.epxtime(keep));
ev2 = double(SEP.ep1(keep));  t2 = double(SEP.futime(keep));
X = zeros(sum(keep), 0);  xn = {};
for c = o.covs(:)'
    switch c{1}
        case 'age', X = [X, zs(double(SEF.sef_age(li)))];   xn{end+1} = 'age';  %#ok<AGROW>
        case 'ef',  X = [X, zs(double(SEF.sef13z1(li)))];   xn{end+1} = 'ef';   %#ok<AGROW>
        otherwise, error('covs: only age and ef are supported here');
    end
end
cc = all(isfinite([trt ev1 t1 ev2 t2 X]), 2);
trt = trt(cc); ev1 = ev1(cc); t1 = max(t1(cc), 1); ev2 = ev2(cc); t2 = max(t2(cc), 1); X = X(cc, :);
n = numel(trt);
fprintf('Complete cases %d; deaths %d; composite events %d\n', n, sum(ev2), sum(ev1));

Z = [trt, X];
[b1, V1, L1] = cox_breslow(Z, t1, ev1);
[b2, V2, L2] = cox_breslow(Z, t2, ev2);
C12 = V1 * (L1' * L2) * V2;                       % WLW covariance between the two margins
vr1 = diag(V1 * (L1' * L1) * V1);  vr2 = diag(V2 * (L2' * L2) * V2);   % robust (cluster) variances

d    = b2(1) - b1(1);
seW  = sqrt(vr1(1) + vr2(1) - 2*C12(1,1));        % with the cross-covariance (WLW)
seI  = sqrt(vr1(1) + vr2(1));                      % independence
rho  = C12(1,1) / sqrt(vr1(1) * vr2(1));
pz = @(z) erfc(abs(z) / sqrt(2));

lab = {'treatment, composite (log HR)'; 'treatment, death (log HR)'; 'contrast death - composite'};
est = [b1(1); b2(1); d];
se_w = [sqrt(vr1(1)); sqrt(vr2(1)); seW];
se_i = [sqrt(vr1(1)); sqrt(vr2(1)); seI];
T = table(lab, est, se_w, est./se_w, pz(est./se_w), se_i, est./se_i, pz(est./se_i), ...
    'VariableNames', {'quantity', 'est', 'se_WLW', 'z_WLW', 'p_WLW', 'se_indep', 'z_indep', 'p_indep'});
disp(T);
fprintf('Correlation between the two treatment estimates (WLW): %.3f\n', rho);
fprintf('SE of the contrast: WLW %.4f, independence %.4f (ratio %.2f)\n', seW, seI, seI/seW);
fprintf('Hazard ratios (enalapril vs placebo): composite %.3f, death %.3f\n', exp(b1(1)), exp(b2(1)));
fprintf('Reminder: quantile coefficient > 0 (later event) corresponds to log HR < 0.\n');
writetable(T, o.outfile);
fprintf('Written %s (aggregates only).\n', o.outfile);
out = T;
end

function z = zs(v)
z = (v - mean(v, 'omitnan')) ./ std(v, 'omitnan');
end

function [b, Vinv, L] = cox_breslow(Z, t, d)
% Cox partial likelihood, Breslow ties, Newton-Raphson; returns beta, inverse information and
% the score residuals L (n x p) for the sandwich variance  Vinv * (L'L) * Vinv.
[n, p] = size(Z);  b = zeros(p, 1);
ut = unique(t(d == 1));  K = numel(ut);
[~, ui] = ismember(t(d == 1), ut);                 % event-time index of each event
dk = accumarray(ui, 1, [K 1]);
sd = zeros(K, p);  Ze = Z(d == 1, :);
for j = 1:p, sd(:, j) = accumarray(ui, Ze(:, j), [K 1]); end
[ts, o] = sort(t, 'descend');  Zo = Z(o, :);
idx = zeros(K, 1);                                  % last position (descending order) with t >= ut(k)
for k = 1:K, idx(k) = find(ts >= ut(k), 1, 'last'); end
for it = 1:50
    w = exp(Z * b);  wo = w(o);
    S0 = cumsum(wo);  S1 = cumsum(wo .* Zo, 1);
    S2 = zeros(n, p, p);
    for a = 1:p, for c = 1:p, S2(:, a, c) = cumsum(wo .* Zo(:, a) .* Zo(:, c)); end, end
    s0 = S0(idx);  s1 = S1(idx, :);  s2 = reshape(S2(idx, :, :), K, p, p);
    U = (sd - dk .* s1 ./ s0)' * ones(K, 1);
    I = zeros(p);
    for k = 1:K
        zb = (s1(k, :) / s0(k))';
        I = I + dk(k) * (squeeze(s2(k, :, :)) / s0(k) - zb * zb');
    end
    step = I \ U;  b = b + step;
    if max(abs(step)) < 1e-10, break; end
end
Vinv = inv(I);
w = exp(Z * b);  zbar = s1 ./ s0;
A = cumsum(dk ./ s0);  B = cumsum(dk .* zbar ./ s0, 1);
k = arrayfun(@(x) sum(ut <= x), t);                 % number of event times <= t_i
Ai = zeros(n, 1);  Bi = zeros(n, p);
pos = k > 0;  Ai(pos) = A(k(pos));  Bi(pos, :) = B(k(pos), :);
kk = min(arrayfun(@(x) sum(ut < x) + 1, t), K);     % index of own event time (events only matter)
L = d .* (Z - zbar(kk, :)) - w .* (Z .* Ai - Bi);
end
