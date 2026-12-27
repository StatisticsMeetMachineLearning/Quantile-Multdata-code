% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 6 SOLVD Treatment Trial data
% PRODUCES: censoring diagnostics (adds NYHA class, sodium, sex)
% DATA: the SOLVD Treatment Trial data (BioLINCC, RMDA request 18202) are NOT distributed with this code and must stay on the approved investigator's computer. Only aggregate output is written.
%
function check_solvd_censoring_W(dataDir)
% Checks whether censoring depends on treatment, age, ejection fraction, NYHA class, sodium and sex in the SOLVD Treatment Trial.
% Uses the same data preparation as solvd_analysis.m (SEP_LAD2 and SEF_LAD2, Treatment Trial only).
%
% Run (on YOUR computer only), in the folder with the .m files:
%     check_solvd_censoring_W('C:\path\to\folder_with_sep_lad2_and_sef_lad2')
% Use the same folder as dataDir in run_solvd_final.m.
%
% Only aggregates are printed (counts, coefficients, standard errors, p-values).
% Copy the printed text back; do not send any individual-level data.
% Needs the Statistics and Machine Learning Toolbox (coxphfit).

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
fprintf('Treatment Trial participants kept: %d\n', sum(keep));

trt = double(treat(keep) == "ENAL");
ev1 = double(SEP.epx(keep));    t1 = double(SEP.epxtime(keep));    % composite endpoint
ev2 = double(SEP.ep1(keep));    t2 = double(SEP.futime(keep));     % death
li  = loc(keep);
age = double(SEF.sef_age(li));  ef = double(SEF.sef13z1(li));
nyha = double(SEF.sef31(li)); na = double(SEF.sef23(li));
sx = upper(strtrim(string(SEF.sef9(li)))); female = double(sx == "F" | sx == "2");   % same coding as solvd_analysis.m
X = [trt, zs(age), zs(ef), zs(nyha), zs(na), female];
names = {'treatment', 'age', 'ef', 'nyha', 'sodium', 'female'};
cc = all(isfinite([ev1 t1 ev2 t2 X]), 2);
fprintf('Complete cases: %d of %d\n', sum(cc), numel(cc));
X = X(cc, :); t1 = max(t1(cc), 1); t2 = max(t2(cc), 1); ev1 = ev1(cc); ev2 = ev2(cc);

check_one('death',              t2, ev2, X, names);
check_one('composite endpoint', t1, ev1, X, names);
end

function check_one(label, t, ev, X, names)
t = t(:); ev = ev(:) == 1;
cens = ~ev;                                  % the censoring time C is observed when ev = 0
tmax = max(t);
fprintf('\n===== %s =====\n', label);
fprintf('n = %d, events = %d, censored = %d (%.1f%%)\n', numel(t), sum(ev), sum(cens), 100*mean(cens));
tc = t(cens);
fprintf('censored times (days): min %.0f, quartiles %.0f / %.0f / %.0f, max %.0f\n', ...
        min(tc), prctile(tc,25), prctile(tc,50), prctile(tc,75), max(tc));
late = tc >= 0.9*tmax;
fprintf('censored within the last 10%% of the maximum follow-up (%.0f days): %d of %d\n', tmax, sum(late), numel(tc));

% Cox model for the censoring time: the event is "censored", so the censoring flag of coxphfit is ev
[b, logl, ~, st] = coxphfit(X, t, 'Censoring', ev);
ws = warning('off','all');   % the all-zero column of the null model is intended
[~, logl0]       = coxphfit(zeros(numel(t),1), t, 'Censoring', ev);
warning(ws);
lr  = 2*(logl - logl0);
pLR = 1 - chi2cdf(lr, size(X,2));
fprintf('\nCox model for the censoring time (all censorings)\n');
fprintf('%-10s %9s %9s %9s\n', 'var', 'coef', 'se', 'p');
for j = 1:size(X,2)
    fprintf('%-10s %9.4f %9.4f %9.4f\n', names{j}, b(j), st.se(j), st.p(j));
end
fprintf('joint likelihood-ratio test: chi2 = %.2f on %d df, p = %.4f\n', lr, size(X,2), pLR);

% Same model for censorings before the last 10% of follow-up only
% (later ones are administrative end of follow-up; earlier ones are losses to follow-up)
early = cens & ~(t >= 0.9*tmax);
if sum(early) >= 10
    [b2, logl2, ~, st2] = coxphfit(X, t, 'Censoring', ~early);
    ws = warning('off','all');
    [~, logl02]         = coxphfit(zeros(numel(t),1), t, 'Censoring', ~early);
    warning(ws);
    lr2  = 2*(logl2 - logl02);
    pLR2 = 1 - chi2cdf(lr2, size(X,2));
    fprintf('\nCox model for censoring before the last 10%% of follow-up (%d censorings)\n', sum(early));
    fprintf('%-10s %9s %9s %9s\n', 'var', 'coef', 'se', 'p');
    for j = 1:size(X,2)
        fprintf('%-10s %9.4f %9.4f %9.4f\n', names{j}, b2(j), st2.se(j), st2.p(j));
    end
    fprintf('joint likelihood-ratio test: chi2 = %.2f on %d df, p = %.4f\n', lr2, size(X,2), pLR2);
else
    fprintf('\nFewer than 10 censorings before the last 10%% of follow-up: second model skipped.\n');
end
end

function z = zs(v)
z = (v - mean(v, 'omitnan')) ./ std(v, 'omitnan');
end

function T = read_any(d, base)
% prefers the original SAS XPORT (.xpt) if present, else the CSV copy (same as solvd_analysis.m)
f = [dir(fullfile(d, '**', [base '.xpt'])); dir(fullfile(d, '**', [base '.csv']))];
if isempty(f), error('No %s.csv or %s.xpt found under %s', base, base, d); end
fn = fullfile(f(1).folder, f(1).name);
[~, ~, ext] = fileparts(fn);
if strcmpi(ext, '.xpt'), T = xptread(fn); else, T = readtable(fn, 'TextType', 'string'); end
fprintf('read %s (%d rows, %d columns)\n', f(1).name, height(T), width(T));
end
