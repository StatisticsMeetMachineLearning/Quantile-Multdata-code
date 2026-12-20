function summarize_extra3(dirs)
% Writes extra3_summary.csv (bias, ESD, SE/ESD, coverage) and extra3_tests.csv (rejection rates of the constant-effect test).
% dirs: cell array of folders that hold chunk_p*.mat files (several folders = several computers).
names = {'A_J5_n100', 'A_J10_n100', 'B_n200_gam0', 'B_n200_gam0.25', 'B_n200_gam0.5', 'B_n400_gam0', 'B_n400_gam0.25', 'B_n400_gam0.5', 'C_n200_quad', 'C_n400_quad'};
stud  = {'A', 'A', 'B', 'B', 'B', 'B', 'B', 'B', 'C', 'C'};
nn    = [100 100 200 200 200 400 400 400 200 400];  JJ = [5 10 2 2 2 2 2 2 2 2];  GAM = [0 0 0 0.25 0.5 0 0.25 0.5 0 0];
TAUS = [0.25 0.5];  cn = {'intercept', 'D', 'X'};
truthC = [];
for d = 1:numel(dirs)
    f = fullfile(dirs{d}, 'truth_extra3.mat');
    if isempty(truthC) && exist(f, 'file'), L = load(f); if ~any(isnan(L.truthC(:))), truthC = L.truthC; end, end
end
R = repmat({{}}, numel(names), 1);
for d = 1:numel(dirs)
    f = dir(fullfile(dirs{d}, 'chunk_p*.mat'));
    for i = 1:numel(f)
        L = load(fullfile(f(i).folder, f(i).name));
        for j = 1:numel(L.res)
            r = L.res{j};
            if r.ok, R{r.did}{end+1} = r; end %#ok<AGROW>
        end
    end
end
rows = {};  trows = {};
for k = 1:numel(names)
    rs = R{k};  if isempty(rs), continue; end
    nr = numel(rs);
    c1 = cellfun(@(r) r.estQ, rs, 'UniformOutput', false);  E = cat(3, c1{:});
    c2 = cellfun(@(r) r.seC, rs, 'UniformOutput', false);   SC = cat(3, c2{:});
    c3 = cellfun(@(r) r.seM, rs, 'UniformOutput', false);   SM = cat(3, c3{:});
    hasM = rs{1}.hasM;
    cens = mean(cellfun(@(r) r.cens, rs));
    for t = 1:2
        z = -sqrt(2)*erfcinv(2*TAUS(t));
        if strcmp(stud{k}, 'C'), tr = truthC(t, :); else, tr = [0.7*z, 0.5 + 0.7*GAM(k)*z, 0.3]; end
        for c = 1:3
            e = squeeze(E(t, c, :));
            for mth = 1:2
                if mth == 2 && ~hasM, continue; end
                if mth == 1, se = squeeze(SC(t, c, :)); mn = 'cluster'; else, se = squeeze(SM(t, c, :)); mn = 'member'; end
                rows(end+1, :) = {names{k}, stud{k}, nn(k), JJ(k), GAM(k), mn, TAUS(t), cn{c}, tr(c), nr, cens, mean(e) - tr(c), std(e), ...
                    mean(se), mean(se)/std(e), mean(abs(e - tr(c)) <= 1.96*se)}; %#ok<AGROW>
            end
        end
    end
    if strcmp(stud{k}, 'B')
        c4 = cellfun(@(r) r.rej, rs, 'UniformOutput', false);  rj = cat(1, c4{:});
        trows(end+1, :) = {names{k}, nn(k), GAM(k), 'cluster', nr, mean(rj(:, 1))}; %#ok<AGROW>
        trows(end+1, :) = {names{k}, nn(k), GAM(k), 'member', nr, mean(rj(:, 2))}; %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'design', 'study', 'n', 'J', 'gam', 'method', 'tau', 'coef', 'truth', 'nrep', 'censoring', 'bias', 'ESD', 'meanSE', 'SE_over_ESD', 'coverage95'});
writetable(T, 'extra3_summary.csv');
if ~isempty(trows)
    T2 = cell2table(trows, 'VariableNames', {'design', 'n', 'gam', 'method', 'nrep', 'rejection'});
    writetable(T2, 'extra3_tests.csv');  disp(T2);
end
disp(T(:, {'design', 'method', 'tau', 'coef', 'nrep', 'bias', 'ESD', 'SE_over_ESD', 'coverage95'}));
end
