function T = summarize_yincai2(dirs, scens)
rows = {};  TAUS = [0.25 0.5];  names = {'intercept', 'D', 'X'};  mths = {'proposed', 'YinCai', 'YinCai_strat'};
for s = 1:numel(scens)
    sc = scens{s};
    EQ = [];  SQ = [];  EY = [];  SY = [];  ES = [];  SS = [];  cens = [];
    for d = 1:numel(dirs)
        f = dir(fullfile(dirs{d}, 'chunk_p*.mat'));
        for i = 1:numel(f)
            L = load(fullfile(f(i).folder, f(i).name));
            for j = 1:numel(L.res)
                r = L.res{j};
                if ~r.ok || ~strcmp(r.scen, sc), continue; end
                EQ = cat(3, EQ, r.estQ);  SQ = cat(3, SQ, r.seQ);  EY = cat(3, EY, r.estY);  SY = cat(3, SY, r.seY);
                ES = cat(3, ES, r.estS);  SS = cat(3, SS, r.seS);  cens(end+1) = r.cens; %#ok<AGROW>
            end
        end
    end
    nr = size(EQ, 3);
    for k = 1:2
        tr = [0.7*(-sqrt(2)*erfcinv(2*TAUS(k))), 0.5, 0.3];
        for c = 1:3
            for mth = 1:3
                switch mth
                    case 1, e = squeeze(EQ(k, c, :));  se = squeeze(SQ(k, c, :));
                    case 2, e = squeeze(EY(k, c, :));  se = squeeze(SY(k, c, :));
                    case 3, e = squeeze(ES(k, c, :));  se = squeeze(SS(k, c, :));
                end
                rows(end+1, :) = {sc, mths{mth}, TAUS(k), names{c}, tr(c), nr, mean(cens), mean(e) - tr(c), std(e), sqrt(mean((e - tr(c)).^2)), ...
                    mean(se), mean(se)/std(e), mean(abs(e - tr(c)) <= 1.96*se)}; %#ok<AGROW>
            end
        end
    end
end
T = cell2table(rows, 'VariableNames', {'scenario', 'method', 'tau', 'coef', 'truth', 'nrep', 'censoring', 'bias', 'ESD', 'RMSE', 'meanSE', 'SE_over_ESD', 'coverage95'});
end
