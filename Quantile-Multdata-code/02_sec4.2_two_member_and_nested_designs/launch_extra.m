% PAPER: Cluster-Robust Inference on the Quantile Regression Process for Multivariate Failure Times (Li, Liu, Zhang, Zhou)
% SECTION: 4.2 (nested design, Table 3)
% PRODUCES: launches the chunks of settings 18-22 (nested rho 0.3 x {35,50,65}% and rho 0.6 x {35,65}%) of sim_42_075d.m
% Merge the chunk .mat files per setting (concatenate the replicates) before summarizing.
%
% launch_extra.m  --  the five missing nested settings (18-22 of sim_42_075d), 200 samples each, split over two computers.
%   launch_extra('A')  on the first computer  : processes  1-16  (45 samples each)
%   launch_extra('B')  on the second computer : processes 17-28  (23-24 samples each)
% Put sim_42_075d.m, cqr_fit_path.m and this file in ONE folder on each computer.  Results (.mat, simulated data only) and logs go to
% the subfolder sim42_extra of that folder.  Afterwards copy all .mat files of both computers into one folder.
% One MATLAB process (one core) per row group; a process runs its rows one after another.  Safe to rerun: a finished chunk is skipped.
function launch_extra(machine)
if nargin < 1, error('Use launch_extra(''A'') or launch_extra(''B'').'); end
here = fileparts(mfilename('fullpath'));
outdir = fullfile(here, 'sim42_extra');
if ~exist(outdir, 'dir'), mkdir(outdir); end
% columns: process, setting, first sample, last sample
J = [
    1 18 1 45;
    2 18 46 90;
    3 18 91 135;
    4 18 136 180;
    5 18 181 200;
    5 19 1 25;
    6 19 26 70;
    7 19 71 115;
    8 19 116 160;
    9 19 161 200;
    9 20 1 5;
    10 20 6 50;
    11 20 51 95;
    12 20 96 140;
    13 20 141 185;
    14 20 186 200;
    14 21 1 30;
    15 21 31 75;
    16 21 76 120;
    17 21 121 143;
    18 21 144 166;
    19 21 167 189;
    20 21 190 200;
    20 22 1 12;
    21 22 13 35;
    22 22 36 58;
    23 22 59 81;
    24 22 82 104;
    25 22 105 128;
    26 22 129 152;
    27 22 153 176;
    28 22 177 200;
];
if strcmpi(machine, 'A'), procs = 1:16; else, procs = 17:28; end
fprintf('This computer reports %d cores; starting %d MATLAB processes.\n', feature('numcores'), numel(procs));
exe = fullfile(matlabroot, 'bin', 'matlab.exe');
for p = procs
    r = J(J(:, 1) == p, :);
    calls = '';
    for q = 1:size(r, 1)
        calls = [calls sprintf('sim_42_075d(''all'', 500, 200, 50, 11, ''%s'', %d, %d, %d); ', outdir, r(q, 2), r(q, 3), r(q, 4))]; %#ok<AGROW>
    end
    cmd = sprintf('maxNumCompThreads(1); cd(''%s''); addpath(''%s''); diary(''%s''); %sdiary off;', ...
        here, here, fullfile(outdir, sprintf('log_x%d.txt', p)), calls);
    system(sprintf('start "x42_%d" /min "%s" -batch "%s"', p, exe, cmd));
end
disp('Started.');
end
