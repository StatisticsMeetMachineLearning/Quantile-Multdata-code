function A = run_extra_suite(scale)
% Extra Monte Carlo checks requested after the first 17-setting suite; results archived, LaTeX tables and figures written.
%   run_extra_suite('pilot')  quick check of the code (a few minutes)
%   run_extra_suite('final')  article scale (about 9 hours on one core; see the estimate printed at the start)
%
% Part 1  sample-size scaling, worst case (rho_eps = 0.9, rho_w = 1), n = 100, 200, 400:
%         cluster multiplier vs member-wise multiplier vs cluster bootstrap (all three variance estimators).
% Part 2  grid step: same data, step 0.025 vs 0.01, point estimates only, for (rho_eps,rho_w) = (0,0) and (0.9,1).
%         Tells whether the small positive bias of the slope is a Riemann-sum (grid) effect.
% Part 3  nested design (rho = 0.9, 50% censoring, n = 2500) with the cluster bootstrap added.
% Set USE_PAR = true below if you have the Parallel Computing Toolbox (jobs are independent).
if nargin < 1, scale = 'pilot'; end
USE_PAR = false;
SEED = 21;
switch scale
    case 'pilot'
        R_G = 30;  B_G = 30;  R_STEP = 40;  R_N = 20;  B_N = 20;  N_N = 1000;
    case 'final'
        R_G = 500; B_G = 100; R_STEP = 1000; R_N = 100; B_N = 100; N_N = 2500;
    otherwise
        error('scale must be ''pilot'' or ''final''');
end
jobs = {};   % {mode, A, B, n, R, Bmult, Bboot, step}
for n = [100 200 400]
    jobs(end+1, :) = {'grid', 0.9, 1, n, R_G, B_G, B_G, 0.05};
end
for rr = [0 0.9]
    rx = double(rr > 0);
    for st = [0.025 0.01]
        jobs(end+1, :) = {'grid', rr, rx, 200, R_STEP, 0, 0, st};
    end
end
jobs(end+1, :) = {'nested', 0.9, 0.5, N_N, R_N, B_N, B_N, 0.05};

A = archive_start('extra', true);
nj = size(jobs, 1);
fits = cell2mat(jobs(:, 5)) .* (1 + cell2mat(jobs(:, 6)) + cell2mat(jobs(:, 6)) + cell2mat(jobs(:, 7))) .* ...
       (1 + 0.7 ./ cell2mat(jobs(:, 8))) / 15;      % rough work units (fits x grid length), for progress only
fprintf('%d configurations (scale %s)\n', nj, scale);
T0 = tic;
if USE_PAR
    parfor j = 1:nj
        sim_extra(jobs{j, 1}, jobs{j, 2}, jobs{j, 3}, jobs{j, 4}, jobs{j, 5}, jobs{j, 6}, jobs{j, 7}, SEED, jobs{j, 8}, A);
    end
else
    for j = 1:nj
        fprintf('\n[config %d/%d] %s A=%g B=%g n=%d R=%d Bmult=%d Bboot=%d step=%g\n', j, nj, jobs{j, 1:8});
        sim_extra(jobs{j, 1}, jobs{j, 2}, jobs{j, 3}, jobs{j, 4}, jobs{j, 5}, jobs{j, 6}, jobs{j, 7}, SEED, jobs{j, 8}, A);
        el = toc(T0);  done = sum(fits(1:j));
        fprintf('[config %d/%d finished] total elapsed %.1f min, rough remaining %.1f min\n', j, nj, el/60, el/done*(sum(fits)-done)/60);
    end
end
fprintf('\nAll done in %.1f min\n', toc(T0)/60);
T = summarize_extra(fullfile(A, sprintf('*_s%d.mat', SEED)));
writetable(T, fullfile(A, 'extra_summary.csv'));
disp(T);  show_table(T, 'Extra Monte Carlo checks: summary');

% ---------------- LaTeX tables ----------------
tex_variance_table(T, 'grid_ry0.9_rx1_n', 2, fullfile(A, 'tab_scaling.tex'));      % rows n = 100,200,400
tex_variance_table(T, 'nested_rho0.9_c0.5_n', [2 4], fullfile(A, 'tab_nested_boot.tex'));
tex_step_table(T, fullfile(A, 'tab_step.tex'));

% ---------------- figures ----------------
Ts = T(startsWith(T.config, 'grid_ry0.9_rx1_n') & ~isnan(T.ASE_cluster) & T.coef == 2 & T.tau == 0.5 & T.step == 0.05, :);  Ts = sortrows(Ts, 'n');
if height(Ts) > 0
    fh = figure('Position', [100 100 560 380]);  hold on;
    plot(Ts.n, Ts.cov_cluster, '-o', 'LineWidth', 1.5);  plot(Ts.n, Ts.cov_member, '-s', 'LineWidth', 1.5);
    plot(Ts.n, Ts.cov_boot, '-^', 'LineWidth', 1.5);  yline(0.95, 'k--');
    set(gca, 'XScale', 'log', 'XTick', Ts.n);  xlabel('number of clusters n');  ylabel('coverage of 95% Wald interval, \tau = 0.5');
    legend({'cluster multiplier', 'member-wise multiplier', 'cluster bootstrap', 'nominal'}, 'Location', 'best');
    title('\rho_\epsilon = 0.9, \rho_w = 1');  box on;  grid on;
    save_fig(fh, fullfile(A, 'fig_scaling'));
end
Tp = T(T.step > 0 & isnan(T.ASE_cluster), :);
if height(Tp) > 0
    key = regexprep(Tp.config, '_st.*$', '');  cf = unique(key, 'stable');  fh = figure('Position', [100 100 560 380]);  hold on;
    for i = 1:numel(cf)
        r = sortrows(Tp(strcmp(key, cf{i}) & Tp.tau == 0.5, :), 'step', 'descend');   % step 0.025 first, then 0.01
        errorbar(i + 0.12*(0:height(r)-1) - 0.06*(height(r)-1), r.bias, 1.96*r.bias_mcse, 'o', 'LineWidth', 1.2);
    end
    xticks(1:numel(cf));  xticklabels(strrep(cf, '_', '\_'));  xtickangle(30);  yline(0, 'k--');  ylabel('bias of slope at \tau = 0.5 (\pm1.96 MC s.e.)');
    title('Bias by grid step (same data): left point step 0.025, right point step 0.01');  box on;
    save_fig(fh, fullfile(A, 'fig_step'));
end
fprintf('Results archived in %s\n', A);
if usejava('desktop'), msgbox(sprintf('Finished. Results are archived in:\n%s', fullfile(pwd, A)), 'run_extra_suite'); end
archive_stop;
end

function save_fig(fh, base)
try, exportgraphics(fh, [base '.png'], 'Resolution', 170); exportgraphics(fh, [base '.pdf']);
catch, saveas(fh, [base '.png']); end
end

function tex_variance_table(T, prefix, coefs, fn)
fid = fopen(fn, 'w');
fprintf(fid, '%% columns: n | coefficient | ESD | ASE (C, M, BS) | CP at tau=0.25 (C, M, BS) | CP at tau=0.5 (C, M, BS)\n');
cfg = unique(T.config(startsWith(T.config, prefix) & ~isnan(T.ASE_cluster)), 'stable');
ns = cellfun(@(c) T.n(find(strcmp(T.config, c), 1)), cfg);  [~, o] = sort(ns);  cfg = cfg(o);
for i = 1:numel(cfg)
    for k = coefs
        a = T(strcmp(T.config, cfg{i}) & T.coef == k & T.tau == 0.5, :);
        b = T(strcmp(T.config, cfg{i}) & T.coef == k & T.tau == 0.25, :);
        if isempty(a), continue; end
        fprintf(fid, '%d & %d & %.3f & %.3f & %.3f & %.3f & %.2f & %.2f & %.2f & %.2f & %.2f & %.2f \\\\\n', ...
            a.n, k, a.ESD, a.ASE_cluster, a.ASE_member, a.ASE_boot, b.cov_cluster, b.cov_member, b.cov_boot, a.cov_cluster, a.cov_member, a.cov_boot);
    end
end
fclose(fid);
end

function tex_step_table(T, fn)
fid = fopen(fn, 'w');
fprintf(fid, '%% columns: config | step | tau | bias | MC s.e. of bias | ESD\n');
Tp = T(T.step > 0 & isnan(T.ASE_cluster), :);  Tp = sortrows(Tp, {'config', 'step', 'tau'}, {'ascend', 'descend', 'ascend'});
for i = 1:height(Tp)
    fprintf(fid, '%s & %g & %.2f & %.4f & %.4f & %.3f \\\\\n', strrep(Tp.config{i}, '_', '\_'), Tp.step(i), Tp.tau(i), Tp.bias(i), Tp.bias_mcse(i), Tp.ESD(i));
end
fclose(fid);
end
