function DS = extra4_designs()
% Design table of run_extra4 (SIMULATED DATA ONLY).  Designs 1-10 (studies A, B, C) are identical to run_extra3 and keep the same order,
% so that their seeds (20261214 + 100003*design + replicate) and their data are the same.
mk = @(name, study, n, J, gam, qc, member) struct('name', name, 'study', study, 'n', n, 'J', J, 'gam', gam, 'qc', qc, 'member', member, ...
    'cens', 0.35, 'kind', 'normal', 'theta', 0, 'sizemode', 'fixed', 'szeff', 0, 'tmax', 0.5, 'resample', true, 'cox', false);
DS = {};
% A: larger clusters
DS{end+1} = mk('A_J5_n100',  'A', 100, 5,  0, 0, true);
DS{end+1} = mk('A_J10_n100', 'A', 100, 10, 0, 0, true);
% B: constant-effect test and simultaneous (sup-t) band coverage, n = 200 and 400 (then 100 below)
for n = [200 400]
    for g = [0 0.25 0.5]
        DS{end+1} = mk(sprintf('B_n%d_gam%g', n, g), 'B', n, 2, g, 0, true); %#ok<AGROW>
    end
end
% C: misspecified model (quadratic term in X omitted from the fitted model)
for n = [200 400]
    DS{end+1} = mk(sprintf('C_n%d_quad', n), 'C', n, 2, 0, 0.25, false); %#ok<AGROW>
end
% ---- new designs ----
for g = [0 0.25 0.5]                                  % B with n = 100
    DS{end+1} = mk(sprintf('B_n100_gam%g', g), 'B', 100, 2, g, 0, true); %#ok<AGROW>
end
% D: informative cluster size (sizes 2..6 in equal proportions, driven by the cluster error term)
d = mk('D_size_n200', 'D', 200, 0, 0, 0, false);     d.sizemode = 'info';  d.szeff = 0;     DS{end+1} = d;   % size informative for the time only
d = mk('D_sizeeff_n200', 'D', 200, 0, 0, 0, false);  d.sizemode = 'info';  d.szeff = 0.25;  DS{end+1} = d;   % and the effect of D depends on the size
% E: heavy censoring, grid up to tau = 0.6
for cc = [0.5 0.7]
    for n = [200 400]
        if cc == 0.5 && n == 400, continue; end
        d = mk(sprintf('E_c%d_n%d', round(100*cc), n), 'E', n, 2, 0, 0, false);  d.cens = cc;  d.tmax = 0.6;  DS{end+1} = d; %#ok<AGROW>
    end
end
% F: Clayton copula for the errors (Kendall's tau 0.2, 0.5, 0.8), two members, normal margins
for kt = [0.2 0.5 0.8]
    d = mk(sprintf('F_clayton_k%g', kt), 'F', 200, 2, 0, 0, true);  d.kind = 'clayton';  d.theta = 2*kt/(1 - kt);  DS{end+1} = d; %#ok<AGROW>
end
% G: marginal Cox model (hazard ratio, cluster-robust) against the quantile model when the effect varies with tau
for g = [0 0.5 0.8]
    d = mk(sprintf('G_cox_gam%g', g), 'G', 200, 2, g, 0, false);  d.resample = false;  d.cox = true;  DS{end+1} = d; %#ok<AGROW>
end
end
