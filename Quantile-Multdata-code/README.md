# Quantile Multdata code

**Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times**
Zhiyang Li, Peng Liu, Shiyi Zhang, Yong Zhou

Contact: Peng Liu, Loughborough University, p.liu4@lboro.ac.uk

MATLAB programs for the simulations (Section 4, Appendix B) and the two real-data analyses (Sections 5 and 6). The folders follow the order of the paper.

## Data

* Simulations use simulated data only.
* The Kenya malaria data (`kenyaPengLiu.csv`) are **not** distributed with this code. Put your own copy in the working folder to run `03_sec5_kenya_malaria_data/kenya_analysis.m`.
* The SOLVD Treatment Trial data (BioLINCC) are **not** distributed and must stay with the approved investigator. The programs in `04_sec6_solvd_treatment_trial` read the SAS/CSV files from a folder you name and write aggregate results only (coefficients, standard errors, p-values, counts).

## Requirements

MATLAB R2022a or later, Optimization Toolbox (`linprog`). Parallel Computing Toolbox is used by the large simulations (they also run without it, more slowly). `check_solvd_censoring*.m` and `solvd_cox_compare.m` need the Statistics and Machine Learning Toolbox (`coxphfit`).
Every folder is self-contained: copy the whole folder, open MATLAB in it and call the programs below.
`cqr_fit_path.m` (sequential linear programming on the quantile grid, Section 3.3) is repeated in each folder; the copy in folder 02 is a later, shorter version than the others.

## Contents

| Folder | Programs | Paper |
|---|---|---|
| `01_sec4.1_first_design` | `sim_first.m` | Section 4.1, Table 1 |
| `02_sec4.2_two_member_and_nested_designs` | `sim_42_075d.m` (22 settings, chunked), `sim_42_075.m` (functions used by it) | Section 4.2, Tables 2 and 3, Figure 1 |
| `03_sec5_kenya_malaria_data` | `kenya_analysis.m` | Section 5, Table 5, Figures 3 and 4 |
| `04_sec6_solvd_treatment_trial` | `solvd_analysis.m` (estimation, multiplier and bootstrap inference), `run_solvd_final.m`, `run_solvd_study.m`, `run_solvd_extra.m`, `run_s3.m`, `solvd_cox_compare.m`, `compare_km_solvd.m`, `check_solvd_censoring.m`, `check_solvd_censoring_W.m`, `solvd_plot_figs.m` | Section 6, Table 6, Figure 5 |
| `05_appendix_B_additional_simulations` | `sim_unified.m`, `run_everything.m`, `run_remaining.m`, `run_final_extra.m`, `sim_new_all.m`, `run_extra_suite.m`, `sim_extra.m`, `make_figures.m`, and `further_studies_A-H_and_Yu-Xiang-Jeong/` | Section 4.2 (SOLVD-calibrated design, Table 4, Figure 2) and Appendix B, Tables 4 and 7 to 27 |

### Which program produces which table

| Table / figure | Program |
|---|---|
| Table 1 | `sim_first` |
| Tables 2, 3; Figure 1 | `sim_42_075d` (settings 1 to 13 two-member, 14 to 22 nested); `make_figures` |
| Table 4, Figure 2 (SOLVD-calibrated design) | `run_remaining` (block `solvd`); `make_figures` |
| Table 5, Figures 3 and 4 | `kenya_analysis` |
| Table 6, Figure 5 | `solvd_analysis`, `run_solvd_final`, `solvd_plot_figs` |
| Table 7 (heteroscedastic errors) | `sim_new_all` (part `hetero`) |
| Table 8 (varying slope, rounded times) | `sim_42_075d` |
| Figures 6 to 9 (diagnostics, number of clusters) | `run_remaining` (blocks `figdata`, `scaling`); `make_figures` |
| Tables 9, 12, 13 (censoring mechanism, number and size of clusters) | `sim_unified` (block `robust`) |
| Table 10 (sample size) | `run_remaining` (block `scaling`) |
| Table 11 (grid step) | `run_extra_suite` (part 2) with `sim_extra` |
| Tables 14, 15 (frailty, unequal sizes) | `sim_unified` (block `frailty`); `run_final_extra` (part A) for n = 400 |
| Tables 16 to 21 (larger clusters, constant-effect test, heavy censoring, Clayton copula, misspecified model, informative size) | `sim_unified` (block `common`) |
| Tables 22, 23 (marginal Cox model) | `run_remaining` (block `coxvary`) |
| Tables 24, 25 (Yin and Cai) | `run_remaining` (block `yc`) |
| Table 26 (second comparison with Yin and Cai) | `run_yincai2` |
| Table 27 (Yu, Xiang and Jeong) | `run_yxj` |

## How to run

* Smoke test of a simulation: see the first comment lines of each program (they give the call and a small test).
* Large simulations are restartable: finished chunks are kept and skipped when you start the same command again.
* Nested designs of Table 3 can be split into chunks of replicates, one MATLAB process per chunk (arguments `cfgIdx`, `r0`, `r1` of `sim_42_075d`). Concatenate the chunk files of a setting before you summarize.
* SOLVD: `solvd_analysis('C:\path\to\ClinTrials')`, with the folder that holds `sep_lad2` and `sef_lad2`. `solvd_analysis('synthetic')` tests the pipeline on fake data.
* Kenya: `kenya_analysis('boot', 0, 200)` then `kenya_analysis('summary')`.
* Figures 1, 2 and 6 to 9: after the simulations, `make_figures(sim42Dir, remainingDir)` (see the top of the file).

## Note on reproducing the paper

The programs were aligned with the settings stated in the paper (grids, calibration sample sizes, pseudo-true values). The tables affected by these changes (Tables 1, 6, 11, 20, 21, 24 to 27 and the study with several covariates) have to be rerun and compared with the paper.
