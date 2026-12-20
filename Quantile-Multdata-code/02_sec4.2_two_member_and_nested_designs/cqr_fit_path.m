function [est, nok] = cqr_fit_path(Z, y, ev, w, grid)
% Sequential LP solver for the clustered censored quantile estimator
% (MATLAB port of cqr.fit_path in Python; needs Optimization Toolbox: linprog).
%   Z    (m x p) design,  y (m x 1) log observed time,  ev (m x 1) 0/1 event,
%   w    (m x 1) nonnegative row weights,  grid (G x 1) increasing quantile grid, grid(1)=0.
% Returns est (G x p; row 1 is NaN) and nok = last valid grid index (1-based).
% A complete path has nok == numel(grid).
grid = grid(:);  y = y(:);  ev = ev(:);  w = w(:);
[m, p] = size(Z);
evi = (ev == 1);
Zev = Z(evi, :);  yev = y(evi);  wev = w(evi);
k = numel(yev);
A  = [sparse(Zev), -speye(k)];
lb = [-inf(p, 1); zeros(k, 1)];
try
    opts = optimoptions('linprog', 'Algorithm', 'dual-simplex-highs', 'Display', 'off', ...
        'OptimalityTolerance', 1e-8, 'ConstraintTolerance', 1e-8);
catch
    opts = optimoptions('linprog', 'Algorithm', 'dual-simplex', 'Display', 'off', ...
        'OptimalityTolerance', 1e-8, 'ConstraintTolerance', 1e-8);
end
est  = nan(numel(grid), p);
risk = zeros(m, 1);
prev = -inf(m, 1);
h    = -log1p(-grid);
nok  = 1;
for g = 2:numel(grid)
    risk = risk + double(y >= prev) * (h(g) - h(g-1));
    c = [-(Z' * (w .* risk)); wev];
    try
        [x, ~, flag] = linprog(c, A, yev, [], [], lb, [], opts);
    catch
        flag = -9;     % an internal solver error counts as a failed path, like a non-optimal exit
    end
    if flag <= 0, break; end
    est(g, :) = x(1:p)';
    prev = Z * x(1:p);
    nok = g;
end
end
