% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 6 SOLVD Treatment Trial data
% PRODUCES: main analysis (Table 6 and figures, grid step 0.01)
% DATA: the SOLVD Treatment Trial data (BioLINCC, RMDA request 18202) are NOT distributed with this code and must stay on the approved investigator's computer. Only aggregate output is written.
%
% run_solvd_final.m  --  final SOLVD analysis for the paper (run on YOUR computer only).
% Needs solvd_analysis.m (parallel version of 2026-12-15) and cqr_fit_path.m in the same folder.
%
% Run 1 (step 0.01): tables (tau = 0.10, 0.20, 0.30) and paths for the figure.
% Run 2 (step 0.01): composite endpoint alone.
% Only aggregate results are written. Output files (aggregates only):
%     solvd_figure\results_coefficients.csv (table), solvd_figure\results_paths.csv (figure)
%     solvd_composite\results_paths_composite.csv, solvd_composite\results_composite_coefficients.csv
%        (composite endpoint alone, tau up to 0.45; the run stops at the largest tau that can be computed)
% and the printed times.  Edit dataDir below.

dataDir = 'C:\path\to\ClinTrials';          % <-- folder with sep_lad2 and sef_lad2 (.xpt or .csv)

here = fileparts(mfilename('fullpath'));  addpath(here);
common = {'B', 500, 'Bboot', 200, 'covs', {'age', 'ef'}, 'taumax', 0.30, 'win', [0.10 0.30], 'report', [0.10 0.20 0.30], 'seed', 2026};

t0 = tic;
fprintf('\n===== Run 1: step 0.01 (tables and figures) =====\n');
solvd_analysis(dataDir, common{:}, 'step', 0.01, 'outdir', 'solvd_figure');
fprintf('Run 1 took %.1f minutes\n', toc(t0)/60);

t2 = toc(t0);
fprintf('\n===== Run 2: composite endpoint alone, step 0.01, tau up to 0.45 =====\n');
solvd_analysis(dataDir, 'B', 500, 'covs', {'age', 'ef'}, 'margins', 'composite', 'taumax', 0.45, 'win', [0.10 0.45], ...
    'step', 0.01, 'seed', 2026, 'outdir', 'solvd_composite');
fprintf('Run 2 took %.1f minutes\n', (toc(t0) - t2)/60);

fprintf('\nDone. Send the four csv files listed at the top.\n');
