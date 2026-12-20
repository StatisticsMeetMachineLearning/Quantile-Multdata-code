@echo off
rem Starts N MATLAB processes, each doing every N-th job of run_robust('final'). Double-click, or run from a Windows command prompt.
rem Each process uses one CPU thread. Start with N=2 to check that your MATLAB licence allows several sessions, then raise N.
cd /d %~dp0
set N=8
for /L %%k in (1,1,%N%) do start "robust %%k" /min matlab -batch "maxNumCompThreads(1); run_robust('extra','part',%%k,'of',%N%)"
echo Started %N% MATLAB processes. Progress: robust\log_extra_part1.txt ... When all are finished, in MATLAB: run_robust('extra','summarize',true)
