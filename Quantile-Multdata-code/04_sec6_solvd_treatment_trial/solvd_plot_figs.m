% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 6 SOLVD Treatment Trial data
% PRODUCES: Figures 5-7 redrawn from the aggregate CSV files
%
% Redraw SOLVD figures 5 and 6 in the style of the Kenya figure (aggregate CSVs only).
here = fileparts(mfilename('fullpath'));
P = readtable(fullfile(here, 'solvd_figure', 'results_paths.csv'));
C = readtable(fullfile(here, 'solvd_composite', 'results_paths_composite.csv'));
dk = [0.11 0.23 0.36];  md = [0.50 0.62 0.78];  lt = [0.79 0.84 0.91];

% ---- Figure 5: three effects, tau in [0.10, 0.30]
eff = {'composite', 'death', 'interaction'};
ttl = {'Composite endpoint', 'Death', 'Interaction (death - composite endpoint)'};
f1 = figure('Position', [100 100 900 300]);
for j = 1:3
    s = P(strcmp(P.effect, eff{j}), :);  [~, o] = sort(s.tau);  s = s(o, :);
    x = s.tau;  b = s.estimate;  se = s.se_cluster;  c = s.supt_c_cluster;
    subplot(1, 3, j);
    fill([x; flipud(x)], [b - c.*se; flipud(b + c.*se)], lt, 'EdgeColor', 'none');  hold on;
    fill([x; flipud(x)], [b - 1.96*se; flipud(b + 1.96*se)], md, 'EdgeColor', 'none');
    plot(x, b, 'Color', dk, 'LineWidth', 1.4);  yline(0, 'k--');
    title(ttl{j});  xlabel('quantile level \tau');  xlim([0.10 0.30]);  grid off;
    if j == 1, ylabel('\beta(\tau) for log T'); end
    if j == 1
        yl = ylim;  ylim([yl(1) - 0.45*(yl(2) - yl(1)), yl(2)]);
        legend({'95% simultaneous', '95% pointwise', 'estimate'}, 'Location', 'southwest', 'FontSize', 7, 'Box', 'off');
    end
end
exportgraphics(f1, fullfile(here, 'solvd_figure', 'fig_solvd_paths.pdf'), 'ContentType', 'vector');

% ---- Figure 6: composite endpoint alone, tau in [0.10, 0.45]
s = C;  [~, o] = sort(s.tau);  s = s(o, :);
x = s.tau;  b = s.estimate;  se = s.se_cluster;  c = s.supt_c_cluster;
f2 = figure('Position', [100 100 720 300]);
tt = {'Log-time scale', 'Time ratio'};
for j = 1:2
    subplot(1, 2, j);
    if j == 1, tr = @(v) v;  z = 0; else, tr = @exp;  z = 1; end
    fill([x; flipud(x)], [tr(b - c.*se); flipud(tr(b + c.*se))], lt, 'EdgeColor', 'none');  hold on;
    fill([x; flipud(x)], [tr(b - 1.96*se); flipud(tr(b + 1.96*se))], md, 'EdgeColor', 'none');
    plot(x, tr(b), 'Color', dk, 'LineWidth', 1.4);  yline(z, 'k--');
    title(tt{j});  xlabel('quantile level \tau');  xlim([0.10 0.45]);  grid off;
    if j == 1, ylabel('\beta(\tau) for log T'); else, ylabel('time ratio'); end
    if j == 1
        yl = ylim;  ylim([yl(1) - 0.45*(yl(2) - yl(1)), yl(2)]);
        legend({'95% simultaneous', '95% pointwise', 'estimate'}, 'Location', 'southwest', 'FontSize', 7, 'Box', 'off');
    end
end
exportgraphics(f2, fullfile(here, 'solvd_composite', 'fig_solvd_composite.pdf'), 'ContentType', 'vector');

% ---- Figure 7: SEs of the three effects, tau in [0.10, 0.30] (style of the Kenya SE figure)
f3 = figure('Position', [100 100 900 320]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
cb = [0.12 0.31 0.62];  cr = [0.82 0.22 0.17];  cg = [0.18 0.55 0.34];
for j = 1:3
    s = P(strcmp(P.effect, eff{j}), :);  [~, o] = sort(s.tau);  s = s(o, :);
    nexttile;  hold on;
    h1 = plot(s.tau, s.se_cluster, '-',  'Color', cb, 'LineWidth', 1.6);
    h2 = plot(s.tau, s.se_member,  '--', 'Color', cr, 'LineWidth', 1.6);
    h3 = plot(s.tau, s.se_boot,    '-.', 'Color', cg, 'LineWidth', 1.6);
    v = [s.se_cluster; s.se_member; s.se_boot];  pad = 0.10*(max(v) - min(v));
    ylim([min(v) - pad, max(v) + pad]);  xlim([0.10 0.30]);
    title(ttl{j});  xlabel('quantile level \tau');  grid off;
    if j == 1, ylabel('standard error'); end
end
lg = legend([h1 h2 h3], {'cluster multiplier', 'member-wise multiplier', 'cluster bootstrap'}, 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 8);
lg.Layout.Tile = 'south';
exportgraphics(f3, fullfile(here, 'solvd_figure', 'fig_solvd_se.pdf'), 'ContentType', 'vector');
disp('solvd figures written');
