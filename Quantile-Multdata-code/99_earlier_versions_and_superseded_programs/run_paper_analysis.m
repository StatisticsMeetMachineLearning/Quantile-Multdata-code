function run_paper_analysis(scale)
% One command that runs every analysis and produces the article-ready results in ./paper_results :
%   run_paper_analysis('pilot')   quick end-to-end check (minutes to a couple of hours)
%   run_paper_analysis('final')   article scale (many hours; see the time estimate printed first)
% Needs kenyaPengLiu.csv in the current folder. Output: paper_results/paper_results.tex (+ tab_*.tex, figures, README).
if nargin < 1, scale = 'pilot'; end
switch scale
    case 'pilot', ru = 100;  nbootU = 49;  nInfer = 100;  nbootK = 100;
    case 'final', ru = 1000; nbootU = 99;  nInfer = 500;  nbootK = 1000;
    otherwise, error('scale must be ''pilot'' or ''final''');
end
% --- time estimate from one timed fit per design (the whole run is mostly LP fits) ---
fprintf('Timing one fit of each design to estimate the total run time ...\n');
tg = timeit_fit('grid', 200);  tn = timeit_fit('nested', 2500 * strcmp(scale, 'final') + 1000 * strcmp(scale, 'pilot'));
if strcmp(scale, 'final')
    est_h = (13 * 500 * 201 * tg + 4 * 200 * 201 * tn) / 3600;
else
    est_h = (13 * 40 * 81 * tg + 4 * 30 * 61 * tn) / 3600;
end
fprintf('Rough estimate for the simulation suite alone: %.1f hours on one core (unequal-size and Kenya parts add more).\n', est_h);
if usejava('desktop')
    a = questdlg(sprintf('Estimated simulation time about %.1f hours. Continue?', est_h), 'run_paper_analysis', 'Continue', 'Stop', 'Continue');
    if ~strcmp(a, 'Continue'), return; end
end
suiteDir = run_all_suite(scale);
diary off;
sim_unequal('point', 200, ru);
sim_unequal('point', 400, ru);
sim_unequal('infer', 0, nInfer, nbootU);
kenya_analysis('boot', 0, nbootK);
kenya_analysis('summary');
diary off;
make_paper_tables(suiteDir, fullfile('archive', 'unequal'), fullfile('archive', 'kenya'), 'paper_results');
fid = fopen(fullfile('paper_results', 'README.txt'), 'w');
fprintf(fid, 'Scale: %s\nGenerated: %s\nSimulation suite archive: %s\n', scale, datestr(now), suiteDir);
fprintf(fid, 'Include in the paper with \\input{paper_results/paper_results.tex} (booktabs, graphicx, amsmath).\n');
fclose(fid);
fprintf('Done. Open paper_results/paper_results.tex\n');
end

function t = timeit_fit(mode, n)
% time per LP path fit: run a 1-replicate, 2-draw simulation (5 fits) quietly in the temp folder
hadVar = evalin('base', 'exist(''SHOW_DIALOG'', ''var'')');
assignin('base', 'SHOW_DIALOG', false);
if strcmp(mode, 'grid'), out = sim_suite('grid', 0.6, 0.5, n, 1, 2, 99, 0.05, 0.25, tempdir);
else, out = sim_suite('nested', 0.9, 0.5, n, 1, 2, 99, 0.05, 0.25, tempdir); end
if ~hadVar, evalin('base', 'clear SHOW_DIALOG'); end
t = out.secs / 5;
end
