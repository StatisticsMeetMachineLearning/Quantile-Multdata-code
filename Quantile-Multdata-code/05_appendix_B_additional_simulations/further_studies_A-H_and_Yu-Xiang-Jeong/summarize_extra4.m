function summarize_extra4(dirs)
% Writes (in the current folder):  extra4_summary.csv, extra4_tests.csv, extra4_pathfail.csv, extra4_cox_hr.csv, extra4_cox_tr.csv, timing_extra4.csv
% dirs: cell array of folders that hold chunk_p*.mat files (several folders = several computers).
DS = extra4_designs();  nd = numel(DS);
tm1 = cell(nd, 1);  tm2 = cell(nd, 1);  tcox = cell(nd, 1);
for d = 1:numel(dirs)
    f = fullfile(dirs{d}, 'truth_extra4.mat');
    if exist(f, 'file')
        L = load(f);
        for i = 1:numel(L.truth_idx)
            k = L.truth_idx(i);
            if isempty(tm1{k}) && ~any(isnan(L.truth_val{i}.m1(:))), tm1{k} = L.truth_val{i}.m1; end
            if isempty(tm2{k}) && ~any(isnan(L.truth_val{i}.m2(:))), tm2{k} = L.truth_val{i}.m2; end
            if isempty(tcox{k}) && ~any(isnan(L.truth_val{i}.cox(:))), tcox{k} = L.truth_val{i}.cox; end
        end
    end
    ft = fullfile(dirs{d}, 'timing_extra4.csv');
    if exist(ft, 'file'), copyfile(ft, 'timing_extra4.csv'); end
end
R = repmat({{}}, nd, 1);  NT = zeros(nd, 1);  NB = zeros(nd, 1);  NE = zeros(nd, 1);  ERRS = {};  NOK = cell(nd, 1);  CENS = cell(nd, 1);
for d = 1:numel(dirs)
    f = dir(fullfile(dirs{d}, 'chunk_p*.mat'));
    for i = 1:numel(f)
        L = load(fullfile(f(i).folder, f(i).name));
        for j = 1:numel(L.res)
            r = L.res{j};  k = r.did;
            NT(k) = NT(k) + 1;  NOK{k}(end+1) = r.nok;  CENS{k}(end+1) = r.cens;
            if strcmp(r.why, 'boot'), NB(k) = NB(k) + 1; end
            if strncmp(r.why, 'error', 5), NE(k) = NE(k) + 1;  ERRS{end+1} = sprintf('%s: %s', DS{k}.name, r.why); end %#ok<AGROW>
            if r.ok, R{k}{end+1} = r; end
        end
    end
end
if ~isempty(ERRS)
    [u, ~, ic] = unique(ERRS);  cnt = accumarray(ic, 1);
    fprintf('ERRORS in jobs (message: number of jobs):\n');  for i = 1:numel(u), fprintf('  %s : %d\n', u{i}, cnt(i)); end
end
cn = {'intercept', 'D', 'X'};
rows = {};  trows = {};  prow = {};  hrrows = {};  trrows = {};
for k = 1:nd
    d = DS{k};  rs = R{k};
    if NT(k) == 0, continue; end
    TAUS = [0.25 0.5];  if d.tmax > 0.5, TAUS = [0.25 0.5 0.6]; end
    gi = round(TAUS/0.05) + 1;
    for t = 1:numel(TAUS)
        prow(end+1, :) = {d.name, d.study, d.n, mean(CENS{k}), TAUS(t), mean(NOK{k} >= gi(t)), NT(k), NT(k) - numel(rs) - NB(k) - NE(k), NB(k), NE(k)}; %#ok<AGROW>
    end
    if isempty(rs), continue; end
    nr = numel(rs);  cens = mean(cellfun(@(r) r.cens, rs));
    if (d.qc ~= 0 || strcmp(d.sizemode, 'info')) && isempty(tm1{k}), warning('no pseudo-true value for %s: skipped', d.name); continue; end
    if d.cox && isempty(tcox{k}), warning('no pseudo-true Cox value for %s: skipped', d.name); continue; end
    nE = size(rs{1}.est, 3);
    c1 = cellfun(@(r) r.est, rs, 'UniformOutput', false);  E = cat(4, c1{:});            % G x 3 x nE x nr
    if d.cox
        % ---- study G: Cox versus quantile ----
        cxc = cellfun(@(r) r.cox, rs, 'UniformOutput', false);  cx = [cxc{:}];
        Bh = cat(1, cx.b);  Sh = cat(1, cx.se);  Lt = cat(1, cx.ltr);
        names = {'D', 'X'};
        for c = 1:2
            tr = tcox{k}(c);
            hrrows(end+1, :) = {d.name, d.gam, names{c}, tr, nr, mean(Bh(:, c)), std(Bh(:, c)), mean(Sh(:, c)), mean(abs(Bh(:, c) - tr) <= 1.96*Sh(:, c))}; %#ok<AGROW>
        end
        for t = 1:2
            z = -sqrt(2)*erfcinv(2*TAUS(t));  trl = 0.5 + 0.7*d.gam*z;
            q = squeeze(E(gi(t), 2, 1, :));  ok = ~isnan(Lt(:, t));  lc = Lt(ok, t);
            trrows(end+1, :) = {d.name, d.gam, TAUS(t), trl, nr, mean(q), mean(q) - trl, sqrt(mean((q - trl).^2)), ...
                sum(ok), mean(lc), mean(lc) - trl, sqrt(mean((lc - trl).^2))}; %#ok<AGROW>
        end
        continue;
    end
    c2 = cellfun(@(r) r.seC, rs, 'UniformOutput', false);  SC = cat(4, c2{:});
    c3 = cellfun(@(r) r.seM, rs, 'UniformOutput', false);  SM = cat(4, c3{:});
    hasM = rs{1}.hasM;
    nfail = NT(k) - nr;
    for t = 1:numel(TAUS)
        z = -sqrt(2)*erfcinv(2*TAUS(t));
        for c = 1:3
            for e = 1:nE
                if nE == 2
                    if e == 1, en = 'weight 1 (members)'; else, en = 'weight 1/size (clusters)'; end
                    tgts = {'member-weighted', tm1{k}; 'cluster-weighted', tm2{k}};
                else
                    en = 'weight 1 (members)';
                    if d.qc ~= 0, tgts = {'pseudo-true', tm1{k}};
                    else, tgts = {'true', [0.7*z, 0.5 + 0.7*d.gam*z, 0.3]}; end
                end
                for g = 1:size(tgts, 1)
                    T = tgts{g, 2};
                    if size(T, 1) == 2, trv = T(find(TAUS(t) == [0.25 0.5], 1), c); else, trv = T(c); end
                    est = squeeze(E(gi(t), c, e, :));
                    for mth = 1:2
                        if mth == 2 && ~hasM, continue; end
                        if mth == 1, se = squeeze(SC(gi(t), c, e, :)); mn = 'cluster'; else, se = squeeze(SM(gi(t), c, e, :)); mn = 'member'; end
                        rows(end+1, :) = {d.name, d.study, d.n, d.J, d.gam, en, tgts{g, 1}, mn, TAUS(t), cn{c}, trv, nr, nfail, cens, ...
                            mean(est) - trv, std(est), mean(se), mean(se)/std(est), mean(abs(est - trv) <= 1.96*se)}; %#ok<AGROW>
                    end
                end
            end
        end
    end
    if strcmp(d.study, 'B')
        c4 = cellfun(@(r) r.rej, rs, 'UniformOutput', false);   rj = cat(1, c4{:});
        c5 = cellfun(@(r) r.band, rs, 'UniformOutput', false);  bd = cat(3, c5{:});
        c6 = cellfun(@(r) r.bcrit, rs, 'UniformOutput', false); bc = cat(3, c6{:});
        for mth = 1:2
            mn = {'cluster', 'member'};
            trows(end+1, :) = {d.name, d.n, d.gam, mn{mth}, nr, mean(rj(:, mth)), mean(bd(mth, 1, :)), mean(bd(mth, 2, :)), mean(bd(mth, 3, :)), ...
                mean(bc(mth, 1, :)), mean(bc(mth, 2, :)), mean(bc(mth, 3, :))}; %#ok<AGROW>
        end
    end
end
if ~isempty(rows)
    T = cell2table(rows, 'VariableNames', {'design', 'study', 'n', 'J', 'gam', 'estimator', 'target', 'method', 'tau', 'coef', 'truth', 'nrep', 'nfail', 'censoring', ...
        'bias', 'ESD', 'meanSE', 'SE_over_ESD', 'coverage95'});
    writetable(T, 'extra4_summary.csv');
    disp(T(:, {'design', 'estimator', 'target', 'method', 'tau', 'coef', 'nrep', 'bias', 'ESD', 'SE_over_ESD', 'coverage95'}));
end
if ~isempty(trows)
    T2 = cell2table(trows, 'VariableNames', {'design', 'n', 'gam', 'method', 'nrep', 'test_rejection', 'band_cov_intercept', 'band_cov_D', 'band_cov_X', ...
        'crit_intercept', 'crit_D', 'crit_X'});
    writetable(T2, 'extra4_tests.csv');  disp(T2);
end
if ~isempty(prow)
    T3 = cell2table(prow, 'VariableNames', {'design', 'study', 'n', 'censoring', 'tau', 'prop_path_computed_to_tau', 'njobs', 'nfail_path_or_other', 'nfail_resampling', 'nfail_error'});
    writetable(T3, 'extra4_pathfail.csv');  disp(T3);
end
if ~isempty(hrrows)
    T4 = cell2table(hrrows, 'VariableNames', {'design', 'gam', 'coef', 'pseudo_true_logHR', 'nrep', 'mean_logHR', 'ESD', 'mean_robust_SE', 'coverage95'});
    writetable(T4, 'extra4_cox_hr.csv');  disp(T4);
    T5 = cell2table(trrows, 'VariableNames', {'design', 'gam', 'tau', 'true_log_time_ratio', 'nrep', 'quantile_mean', 'quantile_bias', 'quantile_rmse', ...
        'ncox_valid', 'cox_mean', 'cox_bias', 'cox_rmse'});
    writetable(T5, 'extra4_cox_tr.csv');  disp(T5);
end
end
