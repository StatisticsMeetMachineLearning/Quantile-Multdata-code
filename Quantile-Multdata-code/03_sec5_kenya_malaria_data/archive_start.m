function A = archive_start(name, stamp)
% Create an archive folder archive/<name> (or archive/<name>_<timestamp> if stamp is true), start recording
% everything printed in the command window to <folder>/console_log.txt, and return the folder name.
% Use archive_stop to end the recording.
if nargin < 2, stamp = false; end
if stamp
    A = fullfile('archive', [name '_' datestr(now, 'yyyymmdd_HHMMSS')]);
else
    A = fullfile('archive', name);
end
if ~exist(A, 'dir'), mkdir(A); end
diary off;  diary(fullfile(A, 'console_log.txt'));  diary on;
fprintf('==== %s | %s | MATLAB %s ====\n', name, datestr(now), version);
end
