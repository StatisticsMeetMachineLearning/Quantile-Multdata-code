function [beta, V, ys, A] = cox_fit_cluster(Z, y, ev, cid)
% Cox partial likelihood (Breslow, no intercept) with cluster-robust (sandwich) variance.
%   Z (m x p), y time, ev 0/1, cid cluster index 1..n.   Returns beta (p x 1), robust covariance V, the sorted times ys and the
%   Breslow cumulative baseline hazard A at each sorted time (A is nondecreasing).
[ys, o] = sort(y(:));  Zs = Z(o, :);  es = ev(o);  es = es(:);  cs = cid(o);  cs = cs(:);
[m, p] = size(Zs);  beta = zeros(p, 1);
for it = 1:40
    [~, S0, ~, zb, info, grad] = parts(Zs, es, beta);
    step = info \ grad;  beta = beta + step;
    if max(abs(step)) < 1e-9, break; end
end
[r, S0, ~, zb, info] = parts(Zs, es, beta);
a = es ./ S0;  A = cumsum(a);  B = cumsum(a .* zb, 1);
U = es .* (Zs - zb) - r .* (Zs .* A - B);              % score residual of each observation
ncl = max(cs);  Uc = zeros(ncl, p);
for j = 1:p, Uc(:, j) = accumarray(cs, U(:, j), [ncl 1]); end
Ii = inv(info);  V = Ii * (Uc' * Uc) * Ii;
end

function [r, S0, S1, zb, info, grad] = parts(Zs, es, beta)
p = size(Zs, 2);
r = exp(Zs * beta);
S0 = flipud(cumsum(flipud(r)));
S1 = flipud(cumsum(flipud(r .* Zs), 1));
zb = S1 ./ S0;
grad = sum(es .* (Zs - zb), 1)';
info = zeros(p);
for a = 1:p
    for c = a:p
        S2 = flipud(cumsum(flipud(r .* Zs(:, a) .* Zs(:, c))));
        t = sum(es .* (S2 ./ S0 - zb(:, a) .* zb(:, c)));
        info(a, c) = t;  info(c, a) = t;
    end
end
end
