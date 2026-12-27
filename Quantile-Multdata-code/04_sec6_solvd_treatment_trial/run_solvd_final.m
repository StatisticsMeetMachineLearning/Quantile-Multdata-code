% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 6 SOLVD Treatment Trial data
% PRODUCES: main analysis (Table 6 and Figure 5, grid step 0.01)
% DATA: the SOLVD Treatment Trial data (BioLINCC, RMDA request 18202) are NOT distributed with this code and must stay on the approved investigator's computer. Only aggregate output is written.
%
% run_solvd_final.m  --  final SOLVD analysis for the paper (run on YOUR computer only).
% Needs solvd_analysis.m (parallel version) and cqr_fit_path.m in the same folder.
%
% One run (grid step 0.01): Table 6 (tau = 0.10, 0.20, 0.30), constant-effect tests and the paths of Figure 5.
% Only aggregate results are written. Output files (aggregates only):
%     solvd_figure\results_coefficients.csv (table), solvd_figure\results_paths.csv (figure)
% and the printed times.  Edit dataDir below.

dataDir = 'C:\path\to\ClinTrials';          % <-- folder with sep_lad2 and sef_lad2 (.xpt or .csv)

here = fileparts(mfilename('fullpath'));  addpath(here);
common = {'B', 500, 'Bboot', 200, 'covs', {'age', 'ef'}, 'taumax', 0.30, 'win', [0.10 0.30], 'report', [0.10 0.20 0.30], 'seed', 2026};

t0 = tic;
fprintf('\n===== SOLVD main analysis: grid step 0.01 =====\n');
solvd_analysis(dataDir, common{:}, 'step', 0.01, 'outdir', 'solvd_figure');
fprintf('The run took %.1f minutes\n', toc(t0)/60);

fprintf('\nDone. Send the two csv files listed at the top.\n');
