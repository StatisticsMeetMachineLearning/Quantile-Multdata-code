ALL simulation studies in one package (simulated data only; no real data are used).  Needs MATLAB with the Optimization Toolbox and Parallel Computing Toolbox.
Put all files in ONE new folder, open MATLAB in it, and run:
  one computer:   run_overnight(20)                 about 5-9 hours (my estimate, not timed)
  two computers:  computer 1: run_overnight(20, 1, 2)      computer 2: run_overnight(20, 2, 2)       about 3-5 hours each
Set the power plan to "never sleep" and keep MATLAB open.  If it stops, start the same command again: finished chunks are kept.
It first runs two short tests (kept in archive_tests and archive), then the Yu-Xiang-Jeong comparison (run_yxj), then all further studies (run_extra4):
  A larger clusters, B constant-effect test and band coverage, C misspecified model, D informative cluster size, E heavy censoring,
  F Clayton copula, G marginal Cox model vs quantile model, H computing time.  An error in one step is written to overnight_log.txt and the next step goes on.
With one computer the program writes results_for_claude.zip at the end.  With two computers: after both have finished, copy the folder 'archive' of computer 2
to computer 1, rename it 'archive_pc2', and on computer 1 run   merge_overnight('archive_pc2')   which writes results_for_claude.zip.
Send me results_for_claude.zip (one file).
Other commands: run_yxj and run_extra4 can still be run alone (see the comments at the top of each file).
