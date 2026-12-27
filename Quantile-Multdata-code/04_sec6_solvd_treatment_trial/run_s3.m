% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 6 SOLVD Treatment Trial data
% PRODUCES: clinic-adjusted analysis (pooling small clinics)
% DATA: the SOLVD Treatment Trial data (BioLINCC, RMDA request 18202) are NOT distributed with this code and must stay on the approved investigator's computer. Only aggregate output is written.
%
function R = run_s3(datadir, varargin)
% RUN_S3  The clinic-adjusted SOLVD analysis (S3), latest version, one command.
%   R = run_s3('C:\path\to\ClinTrials')                      % clinics with < 80 and < 150 participants pooled; about 50 min in total
%   R = run_s3('C:\path\to\ClinTrials', 'thresholds', 80)    % only one threshold (about 26 min)
%   R = run_s3('C:\path\to\ClinTrials', 'B', 50, 'Bboot', 20, 'thresholds', 150)   % quick check
% It first puts THIS folder at the top of the MATLAB path and stops if another copy of solvd_analysis.m or
% run_solvd_study.m would still be used (that is what happened in the last run: an old copy was running).
% Output: solvd_s3_m<threshold>/S3_clinic/results_coefficients.csv (aggregates only), solvd_log_s3.txt.
% Send me solvd_log_s3.txt and the results_coefficients.csv files. In the log, look for the line
%   "Clinic indicators: ... groups kept (>= 80 participants)"  and for the number of valid resamples (should be close to 500 / 500 / 200).
p = inputParser;  addParameter(p, 'thresholds', [80 150]);  addParameter(p, 'B', 500);  addParameter(p, 'Bboot', 200);
parse(p, varargin{:});  o = p.Results;
here = fileparts(mfilename('fullpath'));
addpath(here, '-begin');  rehash;
for f = {'solvd_analysis', 'run_solvd_study', 'cqr_fit_path'}
    w = which(f{1}, '-all');  if ischar(w), w = {w}; end
    assert(~isempty(w), '%s.m not found', f{1});
    if numel(w) > 1 || ~strcmpi(fileparts(w{1}), here)
        fprintf(2, 'Another copy of %s.m is on the path:\n', f{1});  fprintf(2, '   %s\n', w{:});
        error('Rename or delete the old copy, then run run_s3 again.');
    end
end
diary off;  diary('solvd_log_s3.txt');  diary on;
fprintf('run_s3 | %s | MATLAB %s | folder %s\n', datestr(now), version, here);
T0 = tic;  R = struct();
for th = o.thresholds
    fprintf('\n######## S3 with minclinic = %d ########\n', th);
    t1 = tic;
    R.(sprintf('m%d', th)) = run_solvd_study(datadir, 'B', o.B, 'Bboot', o.Bboot, 'only', 3, 'minclinic', th, 'outdir', sprintf('solvd_s3_m%d', th));
    fprintf('>>> minclinic %d finished in %.1f min; total %.1f min\n', th, toc(t1)/60, toc(T0)/60);
end
fprintf('\nAll done in %.1f min. Send solvd_log_s3.txt and solvd_s3_m*\\S3_clinic\\results_coefficients.csv\n', toc(T0)/60);
diary off;
end
