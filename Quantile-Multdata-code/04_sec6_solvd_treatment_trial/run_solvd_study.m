% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 6 SOLVD Treatment Trial data
% PRODUCES: pre-specified set of specifications (main, fuller covariates, clinic indicators, unadjusted, step 0.01, tau max 0.25)
% DATA: the SOLVD Treatment Trial data (BioLINCC, RMDA request 18202) are NOT distributed with this code and must stay on the approved investigator's computer. Only aggregate output is written.
%
function R = run_solvd_study(dataDir, varargin)
% RUN_SOLVD_STUDY  Pre-specified analysis plan for the SOLVD Treatment Trial application.
%   Runs solvd_analysis.m under a fixed set of specifications and keeps ONLY aggregate output.
%   Never prints or saves individual rows. Intended to be run locally by the approved investigator.
%
%   R = run_solvd_study('C:\...\Datasets')        % full plan, B=500
%   R = run_solvd_study('synthetic','B',50)        % pipeline test with fake data (fast)
%
%   Plan (mirrors the SOLVD protocol, Aug 1986: primary = all-cause death, stratify by clinic,
%   adjust for prognostic baseline covariates; composite and CHF hospitalisation are exploratory):
%     S1  MAIN            age + EF, step 0.05, tau in [0,0.30]         <- headline result
%     S2  +sex +NYHA +Na  fuller adjustment (protocol lists sodium as subgroup/prognostic)
%     S3  +clinic         clinic indicators (protocol's primary test is stratified by clinic)
%     S4  unadjusted      treatment only
%     S5  fine grid       step 0.01 (removes grid-step bias seen in simulations)
%     S6  narrower tau    taumax 0.25 (tail stability)
%   Each run writes to <outdir>/<tag>/ ; a summary table across runs is written to
%   <outdir>/summary_across_specs.csv (treatment effect and interaction at the reported taus).
p = inputParser;
addParameter(p, 'B', 500);  addParameter(p, 'Bboot', 0);  addParameter(p, 'seed', 2026);
addParameter(p, 'outdir', 'solvd_study');  addParameter(p, 'minclinic', 80);  addParameter(p, 'only', []);   % e.g. 'only',[1 3]
parse(p, varargin{:});  o = p.Results;
if ~exist(o.outdir, 'dir'), mkdir(o.outdir); end

spec = {
  'S1_main',        {'age','ef'},                         false, 0.05, 0.30
  'S2_fuller',      {'age','ef','sex','nyha','na'},       false, 0.05, 0.30
  'S3_clinic',      {'age','ef'},                         true,  0.05, 0.30
  'S4_unadjusted',  {},                                   false, 0.05, 0.30
  'S5_step001',     {'age','ef'},                         false, 0.01, 0.30
  'S6_taumax025',   {'age','ef'},                         false, 0.05, 0.25 };
idx = 1:size(spec, 1);  if ~isempty(o.only), idx = o.only; end

R = struct();  TT = table();  tStudy = tic;  nTot = numel(idx);  jdone = 0;
for k = idx
    tag = spec{k,1};  d = fullfile(o.outdir, tag);
    fprintf('\n===== %s (%d of %d) =====\n', tag, jdone + 1, nTot);
    tSpec = tic;
    try
        R.(tag) = solvd_analysis(dataDir, 'B', o.B, 'Bboot', o.Bboot, 'covs', spec{k,2}, ...
            'center', spec{k,3}, 'minclinic', o.minclinic, 'step', spec{k,4}, 'taumax', spec{k,5}, 'seed', o.seed, 'outdir', d);
    catch ME
        fprintf('  %s FAILED: %s\n', tag, ME.message);  R.(tag) = ME.message;
    end
    sec = toc(tSpec);  jdone = jdone + 1;  el = toc(tStudy);
    fprintf('>>> %s finished in %.1f s (%.1f min). Study so far %.1f min; estimated remaining %.1f min\n', tag, sec, sec/60, el/60, el/jdone*(nTot-jdone)/60);
    TT = [TT; table(string(tag), sec, 'VariableNames', {'spec', 'seconds'})]; %#ok<AGROW>
end
TT = [TT; table("TOTAL", toc(tStudy), 'VariableNames', {'spec', 'seconds'})];
writetable(TT, fullfile(o.outdir, 'timing.csv'));  disp(TT);
save(fullfile(o.outdir, 'study_results.mat'), 'R');
fprintf('\nDone. Aggregate results are in %s (no individual-level data written).\n', o.outdir);
fprintf('Send me results_coefficients.csv from each S* folder (aggregates only).\n');
end
