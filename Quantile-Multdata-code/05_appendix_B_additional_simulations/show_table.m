function show_table(T, name)
% Show a results table in its own pop-up window (in addition to the command-window printout and the files saved
% to disk). Does nothing when MATLAB runs without a desktop (e.g. batch mode). Set SHOW_DIALOG = false in
% the base workspace ( SHOW_DIALOG = false ) to switch the windows off.
if ~usejava('desktop'), return; end
if evalin('base', 'exist(''SHOW_DIALOG'', ''var'') && ~SHOW_DIALOG'), return; end
vn = T.Properties.VariableNames;
C = cell(height(T), numel(vn));
for j = 1:numel(vn)
    col = T.(vn{j});
    for i = 1:height(T)
        if iscell(col), v = col{i}; else, v = col(i); end
        if isnumeric(v), v = sprintf('%.4g', v); end
        C{i, j} = char(string(v));
    end
end
f = figure('Name', name, 'NumberTitle', 'off', 'Position', [80 80 1250 520]);
uitable('Parent', f, 'Data', C, 'ColumnName', vn, 'Units', 'normalized', 'Position', [0 0 1 1], ...
    'ColumnWidth', 'auto', 'FontSize', 11);
drawnow;
end
