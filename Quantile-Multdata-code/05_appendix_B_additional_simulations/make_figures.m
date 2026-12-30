% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 4.2 and Appendix B
% PRODUCES: Figures 1, 2 and 6 to 9 (fig_se_ratio, fig_solvd_power, fig_cov_heat, fig_se_tau, fig_zhist, fig_clusters)
% Plots saved results only; it runs no simulation.
%
%   make_figures(sim42Dir, remainingDir, outDir)
%     sim42Dir      folder with sim42_summary.csv                                (from sim_42_075d, part 'summary')
%     remainingDir  folder with solvd_summary.csv, scaling_summary.csv, figdata.mat   (from run_remaining)
%     outDir        folder for the PDF files (default 'figures')
function make_figures(sim42Dir, remainingDir, outDir)
if nargin < 1, sim42Dir = fullfile('..', '02_sec4.2_two_member_and_nested_designs', 'sim42_results'); end
if nargin < 2, remainingDir = 'remaining_results'; end
if nargin < 3, outDir = 'figures'; end
if ~exist(outDir, 'dir'), mkdir(outDir); end
S = read_csv(fullfile(sim42Dir, 'sim42_summary.csv'));
P = read_csv(fullfile(remainingDir, 'solvd_summary.csv'));
C = read_csv(fullfile(remainingDir, 'scaling_summary.csv'));
F = load(fullfile(remainingDir, 'figdata.mat'));
colC = [0.00 0.35 0.70];  colM = [0.85 0.33 0.10];  colB = [0.18 0.55 0.34];
ry = [0 0.6 0.9];  rx = [0 0.5 1];
nest = [0.3 0.35; 0.3 0.50; 0.3 0.65; 0.6 0.35; 0.6 0.50; 0.6 0.65; 0.9 0.35; 0.9 0.50; 0.9 0.65];

%% Figure 1: ASE / ESD at tau = 0.5
fh = new_fig(1100, 380);
subplot(1, 2, 1);  hold on;  lab = {};  k = 0;
for i = 1:3
    for j = 1:3
        k = k + 1;  tag = sprintf('grid_ry%g_rx%g', ry(i), rx(j));  lab{k} = sprintf('(%g,%g)', ry(i), rx(j));   %#ok<AGROW>
        r = pick(S, tag, 2, 0.5);
        bar_box(k - 0.18, S.ASE_cluster(r) / S.ESD(r), 0.34, colC, false);
        bar_box(k + 0.18, S.ASE_member(r) / S.ESD(r), 0.34, colM, false);
    end
end
finish_ratio(1:9, lab, 'Two-member designs (\rho_\epsilon, \rho_w)');
subplot(1, 2, 2);  hold on;  lab = {};
for k = 1:size(nest, 1)
    tag = sprintf('nested_rho%g_c%g', nest(k, 1), nest(k, 2));  lab{k} = sprintf('(%g,%g)', nest(k, 1), nest(k, 2));   %#ok<AGROW>
    r2 = pick(S, tag, 2, 0.5);  r4 = pick(S, tag, 4, 0.5);
    bar_box(k - 0.30, S.ASE_cluster(r2) / S.ESD(r2), 0.18, colC, false);
    bar_box(k - 0.10, S.ASE_member(r2) / S.ESD(r2), 0.18, colM, false);
    bar_box(k + 0.10, S.ASE_cluster(r4) / S.ESD(r4), 0.18, colC, true);
    bar_box(k + 0.30, S.ASE_member(r4) / S.ESD(r4), 0.18, colM, true);
end
finish_ratio(1:size(nest, 1), lab, 'Nested designs (\rho, censoring rate)');
save_pdf(fh, outDir, 'fig_se_ratio');

%% Figure 2: rejection rates of the interaction test
fh = new_fig(850, 340);  taus = [0.10 0.25];  cases = {'alt', 0.3; 'alt', 0.6; 'alt', 0.9; 'null', 0.6};
for t = 1:2
    subplot(1, 2, t);  hold on;
    for k = 1:4
        r = find(strcmp(P.scenario, cases{k, 1}) & abs(P.rho - cases{k, 2}) < 1e-9 & abs(P.tau - taus(t)) < 1e-9 ...
            & strcmp(P.coef, 'Death minus composite'));
        assert(numel(r) == 1, 'solvd_summary.csv: missing %s rho=%g', cases{k, 1}, cases{k, 2});
        h1 = bar_box(k - 0.18, P.reject_C(r), 0.34, colC, false);
        h2 = bar_box(k + 0.18, P.reject_M(r), 0.34, colM, false);
    end
    plot([0.5 4.5], [0.05 0.05], 'k--');
    set(gca, 'XTick', 1:4, 'XTickLabel', {'alt 0.3', 'alt 0.6', 'alt 0.9', 'null 0.6'});  xlim([0.5 4.5]);  ylim([0 1]);  box on;
    ylabel('rejection rate');  title(sprintf('\\tau = %.2f', taus(t)));
end
legend([h1 h2], {'cluster multiplier', 'member-wise multiplier'}, 'Location', 'northeast');
save_pdf(fh, outDir, 'fig_solvd_power');

%% Figure 6: coverage over the (rho_eps, rho_w) grid
fh = new_fig(800, 320);  fld = {'cov_cluster', 'cov_member'};  ttl = {'Cluster multiplier', 'Member-wise multiplier'};
M = zeros(3, 3, 2);
for s = 1:2
    for i = 1:3
        for j = 1:3
            M(i, j, s) = S.(fld{s})(pick(S, sprintf('grid_ry%g_rx%g', ry(i), rx(j)), 2, 0.5));
        end
    end
end
for s = 1:2
    subplot(1, 2, s);  imagesc(M(:, :, s), [min(0.85, min(M(:))) 1]);  colormap(parula);  colorbar;
    for i = 1:3
        for j = 1:3
            text(j, i, sprintf('%.3f', M(i, j, s)), 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
        end
    end
    set(gca, 'XTick', 1:3, 'XTickLabel', {'0', '0.5', '1'}, 'YTick', 1:3, 'YTickLabel', {'0', '0.6', '0.9'});
    xlabel('\rho_w');  ylabel('\rho_\epsilon');  title(ttl{s});
end
save_pdf(fh, outDir, 'fig_cov_heat');

%% Figure 7: ESD and ASE along tau, nested design rho = 0.9
fh = new_fig(1000, 560);  sets = {'nested_rho0_9_c0_35', 'nested_rho0_9_c0_5', 'nested_rho0_9_c0_65'};
cr = {'35% censoring', '50% censoring', '65% censoring'};  KC = [2 4];  nm = {'Treatment (composite)', 'Interaction'};
for q = 1:2
    for c = 1:3
        d = F.(sets{c});  w = d.grid >= 0.2 - 1e-9 & d.grid <= 0.7 + 1e-9;  k = KC(q);
        subplot(2, 3, (q - 1) * 3 + c);  hold on;
        plot(d.grid(w), std(squeeze(d.est(w, k, :)), 0, 2), 'k-', 'LineWidth', 1.8);
        plot(d.grid(w), mean(squeeze(d.sdC(w, k, :)), 2), '--', 'Color', colC, 'LineWidth', 1.8);
        plot(d.grid(w), mean(squeeze(d.sdM(w, k, :)), 2), '-.', 'Color', colM, 'LineWidth', 1.8);
        xlim([0.2 0.7]);  xlabel('\tau');  title(sprintf('%s, %s', nm{q}, cr{c}));  box on;
    end
end
legend({'ESD', 'ASE, cluster', 'ASE, member-wise'}, 'Location', 'northwest');
save_pdf(fh, outDir, 'fig_se_tau');

%% Figure 8: standardized errors at tau = 0.5
fh = new_fig(1100, 300);
panel = {'nested_rho0_9_c0_5', 4, 'sdC', 'Nested interaction, cluster'; 'nested_rho0_9_c0_5', 4, 'sdM', 'Nested interaction, member-wise'; ...
         'grid_ry0_9_rx1', 2, 'sdC', 'Two-member slope, cluster'; 'grid_ry0_9_rx1', 2, 'sdM', 'Two-member slope, member-wise'};
edges = -5:0.4:5;  x = linspace(-5, 5, 200);
for p = 1:4
    d = F.(panel{p, 1});  g = find(abs(d.grid - 0.5) < 1e-9, 1);  k = panel{p, 2};
    se = d.(panel{p, 3});  z = (squeeze(d.est(g, k, :)) - d.truth(g, k)) ./ squeeze(se(g, k, :));
    n = histc(z, edges);  n = n(1:end-1);
    subplot(1, 4, p);  hold on;
    bar(edges(1:end-1) + 0.2, n / (numel(z) * 0.4), 1, 'FaceColor', [0.75 0.82 0.90]);
    plot(x, exp(-x.^2 / 2) / sqrt(2 * pi), 'k', 'LineWidth', 1.5);
    xlim([-5 5]);  ylim([0 0.6]);  title(panel{p, 4});  xlabel(sprintf('SD = %.2f', std(z)));  box on;
end
save_pdf(fh, outDir, 'fig_zhist');

%% Figure 9: number of clusters
fh = new_fig(900, 360);  ns = [100 200 400];  A = zeros(3);  V = zeros(3);
for i = 1:3
    r = find(strcmp(C.config, sprintf('grid_n%d', ns(i))) & abs(C.tau - 0.5) < 1e-9);
    assert(numel(r) == 1, 'scaling_summary.csv: missing n = %d', ns(i));
    A(i, :) = [C.ASE_C(r) C.ASE_M(r) C.ASE_BS(r)];  V(i, :) = [C.CP_C(r) C.CP_M(r) C.CP_BS(r)];
end
Y = {A, V};  ref = [1 0.95];  yl = {'ASE / ESD', 'coverage'};  ttl = {'(a)', '(b)'};  st = {'o-', 's--', '^-.'};  col = [colC; colM; colB];
for q = 1:2
    subplot(1, 2, q);  hold on;
    for s = 1:3, plot(ns, Y{q}(:, s), st{s}, 'Color', col(s, :), 'LineWidth', 1.8); end
    plot([90 410], ref([q q]), 'k:');
    set(gca, 'XTick', ns);  xlim([90 410]);  xlabel('number of clusters n');  ylabel(yl{q});  title(ttl{q});  box on;
end
legend({'cluster multiplier', 'member-wise multiplier', 'cluster bootstrap'}, 'Location', 'east');
save_pdf(fh, outDir, 'fig_clusters');
fprintf('Six figures written to %s.\n', outDir);
end

% -------------------------------------------------------------------------
function fh = new_fig(w, h)
fh = figure('Visible', 'off', 'Position', [100 100 w h], 'PaperUnits', 'inches', 'PaperSize', [w h] / 100, 'PaperPosition', [0 0 w h] / 100);
end

function save_pdf(fh, outDir, name)
print(fh, fullfile(outDir, [name '.pdf']), '-dpdf');
close(fh);
end

function h = bar_box(x, y, w, col, hatched)
xx = x + w / 2 * [-1 1 1 -1];  yy = [0 0 y y];
if ~hatched
    h = patch(xx, yy, col, 'EdgeColor', col);
else
    h = patch(xx, yy, [1 1 1], 'EdgeColor', col, 'LineWidth', 1);
    for s = 0.04:0.08:y
        plot(x + w / 2 * [-1 1], [max(s - 0.04, 0) min(s + 0.04, y)], '-', 'Color', col);
    end
end
end

function finish_ratio(t, lab, ttl)
plot([0.4 t(end) + 0.6], [1 1], 'k--');
set(gca, 'XTick', t, 'XTickLabel', lab, 'FontSize', 8);  xlim([0.4 t(end) + 0.6]);
ylabel('ASE / ESD');  title(ttl);  box on;
end

function r = pick(S, tag, coef, tau)
r = find(strcmp(S.config, tag) & S.coef == coef & abs(S.tau - tau) < 1e-9);
assert(numel(r) == 1, 'sim42_summary.csv: missing %s, coefficient %d', tag, coef);
end

function T = read_csv(fn)
% small reader for the summary files (works without tables); text columns become cell arrays.
f = fopen(fn, 'r');  assert(f > 0, 'Cannot open %s', fn);
names = strsplit(strtrim(fgetl(f)), ',');  rows = {};
while true
    line = fgetl(f);
    if ~ischar(line), break; end
    if ~isempty(strtrim(line)), rows(end + 1, :) = strsplit(strtrim(line), ','); end   %#ok<AGROW>
end
fclose(f);
for j = 1:numel(names)
    v = str2double(rows(:, j));
    if all(~isnan(v) | strcmpi(rows(:, j), 'NaN')), T.(names{j}) = v; else, T.(names{j}) = rows(:, j); end
end
end
