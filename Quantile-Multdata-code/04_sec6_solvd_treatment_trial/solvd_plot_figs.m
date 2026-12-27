% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 6 SOLVD Treatment Trial data
% PRODUCES: Figure 5, drawn from the aggregate CSV file
%
% Draw the SOLVD treatment-effect figure from solvd_figure/results_paths.csv (aggregates only).
here = fileparts(mfilename('fullpath'));
P = readtable(fullfile(here, 'solvd_figure', 'results_paths.csv'));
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

disp('Figure 5 written');
