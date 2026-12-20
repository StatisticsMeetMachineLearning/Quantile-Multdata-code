function make_paper_tables(suiteDir, unequalDir, kenyaDir, outDir)
% Build the article-ready results from the archived analyses: LaTeX tables (booktabs), figures (PDF/PNG) and
% paper_results.tex that \input's everything. Every caption states the number of Monte Carlo replicates actually used.
%   make_paper_tables(suiteDir, unequalDir, kenyaDir, outDir)   e.g. make_paper_tables('archive/suite_...','archive/unequal','archive/kenya','paper_results')
% LaTeX packages needed: booktabs, graphicx, amsmath.
if ~exist(outDir, 'dir'), mkdir(outDir); end
f3 = @(x) sprintf('%.3f', x);  f2 = @(x) sprintf('%.2f', x);
inputs = {};

%% Table 1: rho_y x rho_x grid (same-margin slope, tau = 0.5)
hasSuite = ~isempty(suiteDir) && exist(fullfile(suiteDir, 'suite_summary.csv'), 'file');
if hasSuite, T = readtable(fullfile(suiteDir, 'suite_summary.csv')); end
if hasSuite
rows = {};  nrep = [];
for ry = [0 0.6 0.9]
    for rx = [0 0.5 1]
        r = T(strcmp(T.config, sprintf('grid_ry%g_rx%g', ry, rx)) & T.tau == 0.5 & T.coef == 2, :);
        if isempty(r), continue; end
        nrep(end+1) = r.n_rep;  %#ok<AGROW>
        rows(end+1, :) = {sprintf('%g', ry), sprintf('%g', rx), f3(r.ESD), f3(r.ASE_cluster), f3(r.ASE_member), ...
            f2(r.cov_cluster), f2(r.cov_member), f2(r.supt_cov_cluster), f2(r.supt_cov_member), f2(r.const_reject_cluster)};  %#ok<AGROW>
end, end
if ~isempty(rows)
    tex_table(fullfile(outDir, 'tab_grid.tex'), ...
        sprintf(['Same-margin covariate effect at $\\tau=0.5$: empirical SD (ESD), mean multiplier standard errors (ASE) for the cluster and ' ...
        'member-wise (ignoring dependence) schemes, 95\\%% Wald coverage, simultaneous (sup-$t$) band coverage over $[0.2,0.7]$, and rejection rate ' ...
        'of the constant-effect test (nominal 0.05). %d Monte Carlo replicates per row.'], min(nrep)), 'tab:grid', ...
        {'$\rho_y$', '$\rho_x$', 'ESD', 'ASE$_{\rm cl}$', 'ASE$_{\rm mw}$', 'Cov$_{\rm cl}$', 'Cov$_{\rm mw}$', 'Band$_{\rm cl}$', 'Band$_{\rm mw}$', 'Size'}, ...
        rows, 'cc cccc cccc', false);
    inputs{end+1} = 'tab_grid';
end

%% Table 2: SOLVD-like nested design (main effect and treatment x type interaction)
rows = {};  nrep = [];
for cfg = {[0.9 0.35], [0.9 0.5], [0.9 0.65], [0.6 0.5]}
    c = cfg{1};
    for tau = [0.25 0.5]
        base = strcmp(T.config, sprintf('nested_rho%g_c%g', c(1), c(2))) & T.tau == tau;
        a = T(base & T.coef == 2, :);  b = T(base & T.coef == 4, :);
        if isempty(a) || isempty(b), continue; end
        nrep(end+1) = a.n_rep;  %#ok<AGROW>
        rows(end+1, :) = {sprintf('%g', c(1)), sprintf('%g', c(2)), sprintf('%g', tau), ...
            f3(a.ESD), f3(a.ASE_cluster), f3(a.ASE_member), f2(a.cov_cluster), f2(a.cov_member), ...
            f3(b.ESD), f3(b.ASE_cluster), f3(b.ASE_member), f2(b.cov_cluster), f2(b.cov_member)};  %#ok<AGROW>
    end
end
if ~isempty(rows)
    tex_table(fullfile(outDir, 'tab_nested.tex'), ...
        sprintf(['SOLVD-type design with nested endpoints and shared censoring: treatment effect on the composite endpoint (left block) and ' ...
        'treatment$\\times$type interaction, a cross-margin contrast (right block). ESD, mean multiplier standard errors and 95\\%% coverage ' ...
        'for the cluster scheme (cl) and the member-wise scheme (mw). %d Monte Carlo replicates per row.'], min(nrep)), 'tab:nested', ...
        {'$\rho$', 'Cens.', '$\tau$', 'ESD', 'ASE$_{\rm cl}$', 'ASE$_{\rm mw}$', 'Cov$_{\rm cl}$', 'Cov$_{\rm mw}$', ...
        'ESD', 'ASE$_{\rm cl}$', 'ASE$_{\rm mw}$', 'Cov$_{\rm cl}$', 'Cov$_{\rm mw}$'}, rows, 'ccc ccccc ccccc', true);
    inputs{end+1} = 'tab_nested';
end

%% Table 3: varying effect (power of the constant-effect test) and discrete times
rows = {};  nrep = [];
for mode = {'het', 'disc'}
    for ry = [0.6 0.9]
        r = T(strcmp(T.config, sprintf('%s_ry%g_rx0.5', mode{1}, ry)) & T.tau == 0.5 & T.coef == 2, :);
        if isempty(r), continue; end
        nrep(end+1) = r.n_rep;  %#ok<AGROW>
        rows(end+1, :) = {mode{1}, sprintf('%g', ry), f3(r.bias), f3(r.ESD), f3(r.ASE_cluster), f3(r.ASE_member), ...
            f2(r.cov_cluster), f2(r.cov_member), f2(r.supt_cov_cluster), f2(r.const_reject_cluster), f2(r.const_reject_member)};  %#ok<AGROW>
    end
end
if ~isempty(rows)
    tex_table(fullfile(outDir, 'tab_het_disc.tex'), ...
        sprintf(['Varying covariate effect (het: slope $0.3+0.4\\,\\Phi^{-1}(\\tau)$) and discretised failure times (disc: times rounded up to a grid; ' ...
        'reference value is the pseudo-true slope of the rounded model) at $\\tau=0.5$. Last two columns: rejection rate of the constant-effect test ' ...
        '(power under het, size under disc). %d Monte Carlo replicates per row.'], min(nrep)), 'tab:hetdisc', ...
        {'Design', '$\rho_y$', 'Bias', 'ESD', 'ASE$_{\rm cl}$', 'ASE$_{\rm mw}$', 'Cov$_{\rm cl}$', 'Cov$_{\rm mw}$', 'Band$_{\rm cl}$', 'Rej$_{\rm cl}$', 'Rej$_{\rm mw}$'}, ...
        rows, 'lc ccccc cccc', true);
    inputs{end+1} = 'tab_het_disc';
end

end   % hasSuite

%% Table 4: unequal cluster sizes
fu = fullfile(unequalDir, 'unequal_infer_summary.csv');
if ~isempty(unequalDir) && exist(fu, 'file')
    U = readtable(fu);  rows = {};
    for i = 1:height(U)
        rows(end+1, :) = {sprintf('%g', U.tau(i)), U.coef{i}, f3(U.truth(i)), f3(U.mean_est(i)), f3(U.ESD(i)), f3(U.ASE_cluster(i)), ...
            f3(U.ASE_member(i)), f2(U.cov_cluster(i)), f2(U.cov_member(i))};  %#ok<AGROW>
    end
    tex_table(fullfile(outDir, 'tab_unequal.tex'), ...
        sprintf(['Unequal cluster sizes (1--4 members): truth, mean estimate, ESD, mean multiplier standard errors and 95\\%% coverage, ' ...
        'cluster versus member-wise scheme. %d simulated data sets.'], max(U.n_datasets)), 'tab:unequal', ...
        {'$\tau$', 'Coefficient', 'Truth', 'Mean est.', 'ESD', 'ASE$_{\rm cl}$', 'ASE$_{\rm mw}$', 'Cov$_{\rm cl}$', 'Cov$_{\rm mw}$'}, rows, 'cl ccccccc', true);
    inputs{end+1} = 'tab_unequal';
end

%% Table 5 and figures: Kenya data
fk = fullfile(kenyaDir, 'kenya_quantile_table.csv');
if exist(fk, 'file')
    K = readtable(fk);  rows = {};
    for i = 1:height(K)
        rows(end+1, :) = {sprintf('%g', K.tau(i)), K.term{i}, f3(K.estimate(i)), f3(K.se_cluster(i)), f3(K.se_margin(i)), ...
            f3(K.se_household_boot(i)), sprintf('[%s, %s]', f3(K.lo95(i)), f3(K.hi95(i)))};  %#ok<AGROW>
    end
    tex_table(fullfile(outDir, 'tab_kenya.tex'), ...
        ['Kenya parasitemia data (household = cluster): marginal quantile regression coefficients for $\log T$, standard errors from the ' ...
        'cluster multiplier (cl), the member-wise multiplier (mw) and the household bootstrap (hb), and 95\% confidence interval based on the cluster multiplier.'], ...
        'tab:kenya', {'$\tau$', 'Covariate', 'Estimate', 'SE$_{\rm cl}$', 'SE$_{\rm mw}$', 'SE$_{\rm hb}$', '95\% CI'}, rows, 'cl ccccc', false);
    inputs{end+1} = 'tab_kenya';
    for nm = {'kenya_coefficient_paths', 'kenya_se_comparison'}
        for ext = {'.pdf', '.png'}
            if exist(fullfile(kenyaDir, [nm{1} ext{1}]), 'file'), copyfile(fullfile(kenyaDir, [nm{1} ext{1}]), outDir); end
        end
    end
end
for ext = {'.pdf', '.png'}
    sf = fullfile(suiteDir, ['suite_se_comparison' ext{1}]);
    if exist(sf, 'file'), copyfile(sf, outDir); end
end

%% Master file
fid = fopen(fullfile(outDir, 'paper_results.tex'), 'w');
fprintf(fid, '%% Generated by make_paper_tables.m on %s. Needs: booktabs, graphicx, amsmath.\n', datestr(now));
for i = 1:numel(inputs), fprintf(fid, '\\input{%s}\n', inputs{i}); end
if exist(fullfile(outDir, 'kenya_coefficient_paths.pdf'), 'file') || exist(fullfile(outDir, 'kenya_coefficient_paths.png'), 'file')
    fprintf(fid, ['\\begin{figure}[htbp]\\centering\\includegraphics[width=0.9\\textwidth]{kenya_coefficient_paths}\n' ...
        '\\caption{Kenya data: estimated coefficient paths with pointwise and simultaneous 95\\%% bands, $\\tau\\in[0.20,0.80]$.}\\label{fig:kenya}\\end{figure}\n']);
end
fclose(fid);
fprintf('Paper-ready files written to %s: %s\n', outDir, strjoin([inputs, {'paper_results'}], ', '));
end

function tex_table(file, caption, label, header, rows, colspec, small)
colspec = strrep(colspec(:)', ' ', '');
fid = fopen(file, 'w');
fprintf(fid, '\\begin{table}[htbp]\n\\centering\n');
if small, fprintf(fid, '\\small\n'); end
fprintf(fid, '\\caption{%s}\\label{%s}\n', caption, label);
fprintf(fid, '\\resizebox{\\textwidth}{!}{%%\n\\begin{tabular}{%s}\n\\toprule\n', colspec);
fprintf(fid, '%s \\\\\n\\midrule\n', strjoin(header, ' & '));
for i = 1:size(rows, 1), fprintf(fid, '%s \\\\\n', strjoin(rows(i, :), ' & ')); end
fprintf(fid, '\\bottomrule\n\\end{tabular}}\n\\end{table}\n');
fclose(fid);
end
