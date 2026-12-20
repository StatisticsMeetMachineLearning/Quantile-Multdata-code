function A = run_solvd_power(scale)
% SOLVD-like Monte Carlo study / pre-specified power calculation (no SOLVD data are used; calibration targets are published numbers).
%   run_solvd_power('pilot')  a few minutes: checks that the code runs and that the calibration reproduces the published event proportions
%   run_solvd_power('final')  article scale, roughly 10-12 hours on one core (rough guess from earlier timings; the progress lines give the real figure)
% Design (see sim_extra.m, mode 'nested_solvd'): n = 2569 patients, 1:1 treatment, two continuous covariates (age, ejection fraction),
% margin 1 = death or non-fatal event (composite), margin 2 = death (nested), administrative censoring, times in whole days.
% Scenarios:  alt  = published effects (death HR about 0.84, composite HR about 0.74): the interaction coefficient is the difference
%                    between the treatment effect on death and on the composite, and its rejection rate is the POWER of the test
%                    'treatment acts differently on death and on the composite';
%             null = same effect on both latent times: the interaction is zero and its rejection rate is the SIZE of that test.
% Outputs in archive/solvd_<timestamp>/: solvd_summary.csv (coverage, SE/ESD, wald_reject_* = power or size), tab_solvd.tex, fig_solvd_power.
% tau levels reported: 0.10 and 0.25 (death occurs in only about 40% of patients, so higher quantiles cannot be estimated).
if nargin < 1, scale = 'pilot'; end
USE_PAR = false;  SEED = 31;  N = 2569;
switch scale
    case 'pilot', R1 = 20;  R2 = 20;  B = 20;
    case 'final', R1 = 300; R2 = 200; B = 100;
    case 'large', R1 = 600; R2 = 400; B = 100;   % about twice 'final'; use for the article-quality power table
    otherwise, error('scale must be ''pilot'', ''final'' or ''large''');
end
jobs = {0.6, 1, R1; 0.6, 0, R1; 0.3, 1, R2; 0.9, 1, R2};      % {rho, scenario (1 alt / 0 null), R}
A = archive_start('solvd', true);
nj = size(jobs, 1);  T0 = tic;  totR = sum(cell2mat(jobs(:, 3)));  doneR = 0;
fprintf('%d configurations, %d replicates (scale %s)\n', nj, totR, scale);
if USE_PAR
    parfor j = 1:nj
        sim_extra('nested_solvd', jobs{j, 1}, jobs{j, 2}, N, jobs{j, 3}, B, 0, SEED, 0.05, A);
    end
else
    for j = 1:nj
        fprintf('\n[config %d/%d] rho = %g, scenario %d, R = %d\n', j, nj, jobs{j, :});
        sim_extra('nested_solvd', jobs{j, 1}, jobs{j, 2}, N, jobs{j, 3}, B, 0, SEED, 0.05, A);
        doneR = doneR + jobs{j, 3};  el = toc(T0);
        fprintf('[config %d/%d finished] total elapsed %.1f min, estimated remaining %.1f min\n', j, nj, el/60, el/doneR*(totR-doneR)/60);
    end
end
T = summarize_extra(fullfile(A, sprintf('solvd_*_s%d.mat', SEED)));
writetable(T, fullfile(A, 'solvd_summary.csv'));  disp(T);  show_table(T, 'SOLVD-like study: summary');
% LaTeX table: rho, scenario, coefficient, tau, bias, ESD, ASE (C, M), CP (C, M), Wald rejection (C, M)
fid = fopen(fullfile(A, 'tab_solvd.tex'), 'w');
fprintf(fid, '%% rho | scenario | coefficient | tau | ESD | ASE C | ASE M | CP C | CP M | rejection C | rejection M\n');
for i = 1:height(T)
    c = T.config{i};  tk = regexp(c, 'rho([0-9.]+)', 'tokens', 'once');  rho = sscanf(tk{1}, '%f');
    sc = 'alt';  if contains(c, '_null_'), sc = 'null'; end
    cf = 'Treatment (composite)';  if T.coef(i) == 4, cf = 'Death minus composite'; end
    fprintf(fid, '%g & %s & %s & %.2f & %.3f & %.3f & %.3f & %.2f & %.2f & %.2f & %.2f \\\\\n', rho, sc, cf, T.tau(i), T.ESD(i), ...
        T.ASE_cluster(i), T.ASE_member(i), T.cov_cluster(i), T.cov_member(i), T.wald_reject_cluster(i), T.wald_reject_member(i));
end
fclose(fid);
% Figure: power (alt) and size (null) of the interaction test, cluster vs member-wise SE, tau = 0.25
Ti = T(T.coef == 4 & T.tau == 0.25, :);  lab = strrep(strrep(Ti.config, 'solvd_', ''), '_n2569_st0.05_s31', '');
fh = figure('Position', [100 100 640 380]);  bar([Ti.wald_reject_cluster, Ti.wald_reject_member]);
set(gca, 'XTick', 1:height(Ti), 'XTickLabel', lab, 'TickLabelInterpreter', 'none');  xtickangle(30);  yline(0.05, 'k--');
legend({'cluster multiplier', 'member-wise multiplier', 'nominal size'}, 'Location', 'best');
ylabel('rejection rate of H_0: no difference (\tau = 0.25)');  title('Power (alt) and size (null) of the death-vs-composite test');  box on;
try, exportgraphics(fh, fullfile(A, 'fig_solvd_power.png'), 'Resolution', 170); exportgraphics(fh, fullfile(A, 'fig_solvd_power.pdf')); catch, saveas(fh, fullfile(A, 'fig_solvd_power.png')); end
fprintf('Results archived in %s\n', A);
if usejava('desktop'), msgbox(sprintf('Finished. Results are archived in:\n%s', fullfile(pwd, A)), 'run_solvd_power'); end
archive_stop;
end
