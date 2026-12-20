function run_kenya_only(nboot)
% Run ONLY the Kenya data analysis and write the article-ready Kenya results to ./paper_results_kenya :
%   run_kenya_only(200)    % 200 resampling replicates (the Python run took about 10 min per 200 on the cloud machine)
%   run_kenya_only(1000)   % 1000 replicates, about five times longer
% Needs kenyaPengLiu.csv in the current folder. Output: tab_kenya.tex, kenya_coefficient_paths.pdf/png,
% kenya_se_comparison.pdf/png, paper_results.tex in paper_results_kenya/; everything is also archived in archive/kenya/.
% BITE definition is set at the top of kenya_analysis.m (BITE_DEF = 'tot' or 'exp14').
if nargin < 1, nboot = 200; end
t0 = tic;
kenya_analysis('boot', 0, nboot);
kenya_analysis('summary');
make_paper_tables('', '', fullfile('archive', 'kenya'), 'paper_results_kenya');
fprintf('Kenya analysis finished in %.1f min. Results: paper_results_kenya/\n', toc(t0) / 60);
end
