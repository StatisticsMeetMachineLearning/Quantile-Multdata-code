% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 6 SOLVD Treatment Trial data
% PRODUCES: sensitivity: separate age/EF coefficients per margin; constant-effect Weibull AFT
% DATA: the SOLVD Treatment Trial data (BioLINCC, RMDA request 18202) are NOT distributed with this code and must stay on the approved investigator's computer. Only aggregate output is written.
%
% run_solvd_extra.m  --  two additional SOLVD analyses (run on YOUR computer only; aggregates only).
% Needs the updated solvd_analysis.m and cqr_fit_path.m in the same folder.
%   Run A: age and EF get their own coefficients for each margin (sensitivity of the interaction), step 0.05.
%   Run B: constant-effect Weibull AFT for each margin, with and without the cross-covariance (fast, seconds).
% Output: solvd_sepcov\results_coefficients.csv, solvd_sepcov\results_paths.csv, solvd_weibull\weibull_results.csv,
% and the printed output of Run B.
dataDir = 'C:\path\to\ClinTrials';          % <-- same folder as before
here = fileparts(mfilename('fullpath'));  addpath(here);

fprintf('\n===== Run B: Weibull AFT =====\n');
solvd_analysis(dataDir, 'method', 'weibull', 'covs', {'age','ef'}, 'outdir', 'solvd_weibull');

fprintf('\n===== Run A: covariates x margin, step 0.05 =====\n');
t0 = tic;
solvd_analysis(dataDir, 'B', 500, 'Bboot', 200, 'covs', {'age','ef'}, 'sepcov', true, 'taumax', 0.30, ...
    'win', [0.10 0.30], 'step', 0.05, 'seed', 2026, 'outdir', 'solvd_sepcov');
fprintf('Run A took %.1f minutes\nDone.\n', toc(t0)/60);
