function T = summarize_yxj(dirs, scens)
rows = {};  TAUS = [0.25 0.5];  names = {'intercept', 'D', 'X'};  mths = {'YXJ_pooled', 'YXJ_strat', 'YXJ_cox'};
for s = 1:numel(scens)
    sc = scens{s};  E = [];  S = [];  cens = [];  ntot = 0;  msgs = {};
    for d = 1:numel(dirs)
        f = dir(fullfile(dirs{d}, 'chunk_p*.mat'));
        for i = 1:numel(f)
            L = load(fullfile(f(i).folder, f(i).name));
            for j = 1:numel(L.res)
                r = L.res{j};
                if ~strcmp(r.scen, sc), continue; end
                ntot = ntot + 1;
                if ~r.ok, if isfield(r, 'why') && ~isempty(r.why), msgs{end+1} = r.why; end, continue; end %#ok<AGROW>
                E = cat(4, E, r.est);  S = cat(4, S, r.se);  cens(end+1) = r.cens; %#ok<AGROW>
            end
        end
    end
    if ~isempty(msgs), fprintf('scenario %s: %d failed jobs, first message: %s\n', sc, numel(msgs), msgs{1}); end
    if isempty(E), continue; end
    nr = size(E, 4);  nfail = ntot - nr;
    for k = 1:2
        tr = [0.7*(-sqrt(2)*erfcinv(2*TAUS(k))), 0.5, 0.3];
        for c = 1:3
            for mth = 1:3
                e = squeeze(E(mth, k, c, :));  se = squeeze(S(mth, k, c, :));
                rows(end+1, :) = {sc, mths{mth}, TAUS(k), names{c}, tr(c), nr, mean(cens), mean(e) - tr(c), std(e), sqrt(mean((e - tr(c)).^2)), ...
                    mean(se), mean(se)/std(e), mean(abs(e - tr(c)) <= 1.96*se), nfail}; %#ok<AGROW>
            end
        end
    end
end
T = cell2table(rows, 'VariableNames', {'scenario', 'method', 'tau', 'coef', 'truth', 'nrep', 'censoring', 'bias', 'ESD', 'RMSE', 'meanSE', 'SE_over_ESD', 'coverage95', 'nfail'});
end
