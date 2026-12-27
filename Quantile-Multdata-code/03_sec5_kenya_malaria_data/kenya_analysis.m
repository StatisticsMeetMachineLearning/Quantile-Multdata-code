% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 5 Kenya malaria data
% PRODUCES: Table 5, Figures 3 and 4
% DATA: kenya_malaria.csv is NOT distributed with this code. Put your own copy in the current folder. Columns used: household, id, lgbpd, bite_tot, exp14, age, sex, censor1, time.
%
function kenya_analysis(task, a, b)
% Kenya parasitemia data: marginal quantile regression with household as cluster (MATLAB port of the Python scripts).
%   kenya_analysis('boot', START, COUNT)   resumable resampling; replicate b uses seed 20261024 + b;
%                                          schemes: cluster multiplier, member-wise multiplier, household bootstrap;
%                                          saves kboot_<scheme>_<b>.mat in ./kenya_results
%   kenya_analysis('summary')              point estimates + SEs at tau = 0.25/0.50/0.75, simultaneous critical values
%                                          (tau in [0.20, 0.85]), constant-effect p-values; writes kenya_quantile_table.csv
% Needs kenya_malaria.csv (columns household, id, lgbpd, bite_tot, exp14, age, sex, censor1, time, ...) in the current folder.
% BITE definition: set the variable BITE_DEF below to 'tot' (BITE_TOT^(1/4), Liu et al. 2022) or 'exp14' (EXP14^(1/4)).
BITE_DEF = 'exp14';
GRID = round((0:0.01:0.85)', 10);
NU = 0.20;  REPORT = [0.25 0.50 0.75];
SEED = 20261024;
A = archive_start('kenya');            % persistent archive folder: resampling replicates, tables, figures, console log
cleanupObj = onCleanup(@archive_stop);

d = readtable('kenya_malaria.csv');
d.Properties.VariableNames = lower(d.Properties.VariableNames);
d = sortrows(d, {'household', 'id'});
if strcmp(BITE_DEF, 'tot'), bite = d.bite_tot .^ 0.25; else, bite = d.exp14 .^ 0.25; end
Z = [ones(height(d), 1), d.lgbpd, bite, d.age, double(d.sex == 2)];
LABELS = {'Intercept', 'LNBPD', 'BITE', 'AGE (years)', 'GENDER (male)'};
y = log(d.time);  ev = double(d.censor1);       % CENSOR 1 or 2 = parasitemia (event), 0 = censored
[~, ~, hh] = unique(d.household);  H = max(hh);  m = height(d);

switch task
    case 'boot'
        T0 = tic;  fprintf('resampling replicates %d..%d (%d in total), 3 schemes each\n', a, a + b - 1, b);
        for bb = a:a + b - 1
            if bb > a, fprintf('  replicate %d/%d  elapsed %.1f s  remaining ~%.0f s\n', bb - a, b, toc(T0), toc(T0)/(bb - a)*(b - (bb - a))); end
            rng(mod(SEED + 7919*bb, 2^32 - 2), 'twister');
            ws.cluster = -log(rand(H, 1));            ws.cluster = ws.cluster(hh);
            ws.margin = -log(rand(m, 1));
            ws.household_boot = accumarray(randi(H, H, 1), 1, [H 1]);  ws.household_boot = ws.household_boot(hh);
            for s = {'cluster', 'margin', 'household_boot'}
                [e, ok] = cqr_fit_path(Z, y, ev, ws.(s{1}), GRID);
                if ok < numel(GRID), e(:) = NaN; end
                save(fullfile(A, sprintf('kboot_%s_%04d.mat', s{1}, bb)), 'e');
            end
        end
        fprintf('done: %d replicates in %.1f s\n', b, toc(T0));
    case 'summary'
        [est, ok] = cqr_fit_path(Z, y, ev, ones(m, 1), GRID);
        assert(ok == numel(GRID), 'point-estimate path incomplete');
        schemes = {'cluster', 'margin', 'household_boot'};  p = size(Z, 2);
        reps = struct();  se = struct();
        for s = schemes
            f = dir(fullfile(A, sprintf('kboot_%s_*.mat', s{1})));
            R = nan(numel(f), numel(GRID), p);
            for i = 1:numel(f), t = load(fullfile(f(i).folder, f(i).name)); R(i, :, :) = reshape(t.e, 1, numel(GRID), p); end
            reps.(s{1}) = R;  se.(s{1}) = reshape(std(R, 0, 1, 'omitnan'), numel(GRID), p);
            fprintf('%s replicates: %d  failed: %d\n', s{1}, numel(f), sum(isnan(R(:, 2, 1))));
        end
        kidx = find(GRID >= NU - 1e-12);
        rows = {};
        for t = REPORT
            i = find(abs(GRID - t) < 1e-9, 1);
            for j = 2:p
                rows(end+1, :) = {t, LABELS{j}, est(i, j), se.cluster(i, j), se.margin(i, j), se.household_boot(i, j), ...
                    est(i, j) - 1.96*se.cluster(i, j), est(i, j) + 1.96*se.cluster(i, j), est(i, j)/se.cluster(i, j), ...
                    se.margin(i, j)/se.cluster(i, j), se.household_boot(i, j)/se.cluster(i, j)};
            end
        end
        T = cell2table(rows, 'VariableNames', {'tau', 'term', 'estimate', 'se_cluster', 'se_margin', 'se_household_boot', ...
            'lo95', 'hi95', 'z', 'ratio_margin_over_cluster', 'ratio_hhboot_over_cluster'});
        writetable(T, fullfile(A, 'kenya_quantile_table.csv'));  disp(T);  show_table(T, 'Kenya: quantile regression table');
        dev = reps.cluster - reshape(est, 1, numel(GRID), p);
        crit = nan(1, p);  pconst = nan(1, p);
        for j = 2:p
            Dj = reshape(dev(:, kidx, j), size(dev, 1), numel(kidx));
            sup = max(abs(Dj ./ se.cluster(kidx, j)'), [], 2, 'omitnan');
            crit(j) = sortq(sup, 0.95);
            obs = max(abs(est(kidx, j) - mean(est(kidx, j))));
            star = max(abs(Dj - mean(Dj, 2)), [], 2, 'omitnan');
            pconst(j) = mean(star >= obs);
            fprintf('%-14s simultaneous 95%% critical value %.2f ; constant-effect p-value %.3f\n', LABELS{j}, crit(j), pconst(j));
        end
        % ---- Figure 1: coefficient paths with pointwise and simultaneous 95% bands (tau in [0.20,0.85]) ----
        f1 = figure('Position', [100 100 900 620]);
        for j = 2:p
            subplot(2, 2, j - 1);  x = GRID(kidx);  bj = est(kidx, j);  sj = se.cluster(kidx, j);
            fill([x; flipud(x)], [bj - crit(j)*sj; flipud(bj + crit(j)*sj)], [0.79 0.84 0.91], 'EdgeColor', 'none');  hold on;
            fill([x; flipud(x)], [bj - 1.96*sj; flipud(bj + 1.96*sj)], [0.50 0.62 0.78], 'EdgeColor', 'none');
            plot(x, bj, 'Color', [0.11 0.23 0.36], 'LineWidth', 1.4);  yline(0, 'k--');
            title(LABELS{j});  xlabel('quantile level \tau');  ylabel('\beta(\tau) for log T');  grid off;
            if j == 2, legend({'95% simultaneous', '95% pointwise', 'estimate'}, 'Location', 'best', 'FontSize', 7); end
        end
        sgtitle('Marginal quantile regression, Kenya malaria data (household = cluster)');
        savefig_png(f1, fullfile(A, 'kenya_coefficient_paths.png'));
        % ---- Figure 2: standard errors under the three resampling schemes ----
        f2 = figure('Position', [100 100 1100 280]);
        for j = 2:p
            subplot(1, 4, j - 1);  hold on;
            plot(GRID(kidx), se.cluster(kidx, j), '-', 'Color', [0.00 0.20 0.55], 'LineWidth', 1.8);
            plot(GRID(kidx), se.margin(kidx, j), '--', 'Color', [0.85 0.15 0.10], 'LineWidth', 1.8);
            plot(GRID(kidx), se.household_boot(kidx, j), '-.', 'Color', [0.18 0.55 0.34], 'LineWidth', 1.8);
            title(LABELS{j});  xlabel('\tau');
            if j == 2, ylabel('standard error'); legend({'cluster multiplier', 'member-wise multiplier', 'household bootstrap'}, 'FontSize', 7); end
        end
        savefig_png(f2, fullfile(A, 'kenya_se_comparison.png'));
        % ---- LaTeX rows for the paper: estimate (SE), cluster multiplier ----
        fid = fopen(fullfile(A, 'kenya_latex_rows.txt'), 'w');
        for j = 2:p
            cells = cell(1, numel(REPORT));
            for q = 1:numel(REPORT)
                i = find(abs(GRID - REPORT(q)) < 1e-9, 1);
                cells{q} = sprintf('$%.3f\\;(%.3f)$', est(i, j), se.cluster(i, j));
            end
            fprintf(fid, '%s & %s \\\\\n', LABELS{j}, strjoin(cells, ' & '));
        end
        fclose(fid);
        disp(fileread(fullfile(A, 'kenya_latex_rows.txt')));
        fprintf('Results archived in %s\n', A);
        if usejava('desktop'), msgbox(sprintf('Finished. Results are archived in:\n%s', fullfile(pwd, A)), 'kenya_analysis'); end
    otherwise
        error('task must be ''boot'' or ''summary''');
end
end

function savefig_png(fh, name)
try
    exportgraphics(fh, name, 'Resolution', 300);
    exportgraphics(fh, strrep(name, '.png', '.pdf'), 'ContentType', 'vector');
catch
    saveas(fh, name);
end
end

function q = sortq(x, p)
x = sort(x(~isnan(x)));  pos = (numel(x) - 1) * p + 1;  lo = floor(pos);  hi = ceil(pos);
q = x(lo) + (pos - lo) * (x(hi) - x(lo));
end
