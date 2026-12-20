@echo off
rem Config 4/4 (rho = 0.9, alternative) of the SOLVD-like power study: 10 MATLAB processes x 40 replicates = 400.
rem Put this file in the same folder as sim_extra.m (this package), then double-click it.
cd /d %~dp0
if not exist archive\solvd_rho09_par mkdir archive\solvd_rho09_par
for /L %%k in (1,1,10) do start "rho09 %%k" /min matlab -batch "maxNumCompThreads(1); diary('archive\solvd_rho09_par\log_%%k.txt'); sim_extra('nested_solvd',0.9,1,2569,40,100,0,40+%%k,0.05,'archive\solvd_rho09_par'); diary off"
echo Started 10 MATLAB processes (40 replicates each). Logs: archive\solvd_rho09_par\log_1.txt ... log_10.txt
echo When all 10 have finished, in MATLAB run:  merge_extra   and solvd_summary_large.csv holds the results
