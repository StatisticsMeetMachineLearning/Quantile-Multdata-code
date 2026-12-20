function [est, nok] = cqr_fit_path(Z, y, ev, w, grid)
% Sequential LP solver for the clustered censored quantile estimator
% (MATLAB port of cqr.fit_path in Python; uses linprog if the Optimization Toolbox is present, otherwise a built-in interior-point solver).
%   Z    (m x p) design,  y (m x 1) log observed time,  ev (m x 1) 0/1 event,
%   w    (m x 1) nonnegative row weights,  grid (G x 1) increasing quantile grid, grid(1)=0.
% Returns est (G x p; row 1 is NaN) and nok = last valid grid index (1-based).
% A complete path has nok == numel(grid).
warning('off', 'MATLAB:nearlySingularMatrix');  warning('off', 'MATLAB:singularMatrix');
grid = grid(:);  y = y(:);  ev = ev(:);  w = w(:);
[m, p] = size(Z);
evi = (ev == 1);
Zev = Z(evi, :);  yev = y(evi);  wev = w(evi);
k = numel(yev);
useLP = (exist('linprog', 'file') == 2) && license('test', 'Optimization_Toolbox');   % else: built-in interior-point fallback
if useLP
    A  = [sparse(Zev), -speye(k)];
    lb = [-inf(p, 1); zeros(k, 1)];
    try
        opts = optimoptions('linprog', 'Algorithm', 'dual-simplex-highs', 'Display', 'off', ...
            'OptimalityTolerance', 1e-8, 'ConstraintTolerance', 1e-8);
    catch
        opts = optimoptions('linprog', 'Algorithm', 'dual-simplex', 'Display', 'off', ...
            'OptimalityTolerance', 1e-8, 'ConstraintTolerance', 1e-8);
    end
end
est  = nan(numel(grid), p);
risk = zeros(m, 1);
prev = -inf(m, 1);
h    = -log1p(-grid);
nok  = 1;
for g = 2:numel(grid)
    risk = risk + double(y >= prev - 1e-7) * (h(g) - h(g-1));
    if useLP
        c = [-(Z' * (w .* risk)); wev];
        [x, ~, flag] = linprog(c, A, yev, [], [], lb, [], opts);
        if flag <= 0, break; end
        bg = x(1:p);
    else
        [bg, flag] = ipm_dual(Zev', yev, wev, Z' * (w .* risk));
        if flag <= 0, break; end
    end
    est(g, :) = bg';
    prev = Z * bg;
    nok = g;
end
end

function [b, flag] = ipm_dual(A, c, u, q)
% Wrapper: retries the interior-point solver with other centring parameters / starting points if it fails to converge.
variants = [0.1 1; 0.3 1; 0.5 0.1; 0.05 10; 0.2 0.01];
for i = 1:size(variants, 1)
    [b, flag] = ipm_core(A, c, u, q, variants(i, 1), variants(i, 2));
    if flag > 0 && all(isfinite(b)), return; end
end
flag = 0;
end

function [b, flag] = ipm_core(A, c, u, q, sg0, zi)
% Toolbox-free solver. Dual of the sequential LP:  min c'x  s.t.  A x = q,  0 <= x <= u   (A is p x k).
% The regression coefficient vector is the multiplier y of the equality constraints. Primal-dual interior point,
% infeasible start, fixed centring parameter 0.1; each iteration solves one p x p system.
% Safeguards: rows with (numerically) zero weight are dropped (their x is exactly 0); convergence is judged on RELATIVE
% residuals and gap; the best iterate is kept; the loop stops on NaN/Inf or when no progress is made for 15 iterations.
[p, k0] = size(A);
keep = u > 1e-10 * max(mean(u), realmin);
A = A(:, keep);  c = c(keep);  u = u(keep);  k = numel(u);
x = u/2;  s = u - x;  y = zeros(p, 1);  z = zi*ones(k, 1);  v = zi*ones(k, 1);
sq = 1 + max(abs(q));  sc = 1 + max(abs(c));  su = 1 + max(abs(u));
bestM = inf;  bestY = nan(p, 1);  stall = 0;  flag = 0;
for it = 1:150
    rb = q - A*x;  rc = c - A'*y - z + v;  ru = u - x - s;
    gap = (z'*x + v'*s) / (1 + abs(c'*x));
    M0 = max([max(abs(rb))/sq, max(abs(rc))/sc, max(abs(ru))/su, gap]);
    if isfinite(M0) && M0 < bestM
        if M0 < 0.9*bestM, stall = 0; else, stall = stall + 1; end
        bestM = M0;  bestY = y;
    else
        stall = stall + 1;
    end
    if bestM < 1e-9, flag = 1; break; end
    if stall >= 15 || ~isfinite(M0), break; end
    mu = (z'*x + v'*s) / (2*k);  sg = sg0*mu;
    rz = sg - z.*x;  rv = sg - v.*s;
    D = 1 ./ (z./x + v./s);
    rt = rc - rz./x + (rv - v.*ru)./s;
    AD = A .* D';
    M = AD * A';
    M = M + 1e-14 * trace(M)/p * eye(p);
    dy = M \ (rb + AD*rt);
    dx = D .* (A'*dy - rt);
    dz = (rz - z.*dx) ./ x;  ds = ru - dx;  dv = (rv - v.*ds) ./ s;
    if ~all(isfinite([dy; dx; dz; dv])), break; end
    ap = min(stp(x, dx), stp(s, ds));  ad = min(stp(z, dz), stp(v, dv));
    x = x + ap*dx;  s = s + ap*ds;  y = y + ad*dy;  z = z + ad*dz;  v = v + ad*dv;
end
if flag == 0 && bestM < 1e-6, flag = 1; end
b = bestY;
end
function a = stp(x, dx)
m = dx < 0;
if any(m), a = min(1, 0.99*min(-x(m) ./ dx(m))); else, a = 1; end
end
