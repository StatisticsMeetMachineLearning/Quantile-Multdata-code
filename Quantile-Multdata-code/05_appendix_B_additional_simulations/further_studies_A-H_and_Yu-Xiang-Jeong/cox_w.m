function [beta, Aorig] = cox_w(Z, y, ev, wt)
% Weighted Cox partial likelihood (Breslow).  Returns the coefficients and the cumulative baseline hazard at the own time of each observation.
y = y(:);  ev = ev(:);  wt = wt(:);
[~, o] = sort(y);  Zs = Z(o, :);  es = ev(o);  ws = wt(o);  p = size(Zs, 2);  beta = zeros(p, 1);
for it = 1:40
    r = ws .* exp(Zs * beta);
    S0 = flipud(cumsum(flipud(r)));
    S1 = flipud(cumsum(flipud(r .* Zs), 1));
    zb = S1 ./ S0;
    we = ws .* es;
    grad = sum(we .* (Zs - zb), 1)';
    info = zeros(p);
    for a = 1:p
        for c = a:p
            S2 = flipud(cumsum(flipud(r .* Zs(:, a) .* Zs(:, c))));
            t = sum(we .* (S2 ./ S0 - zb(:, a) .* zb(:, c)));
            info(a, c) = t;  info(c, a) = t;
        end
    end
    step = info \ grad;
    if ~all(isfinite(step)), break; end
    step = max(min(step, 2), -2);
    beta = beta + step;
    if max(abs(step)) < 1e-9, break; end
end
r = ws .* exp(Zs * beta);
S0 = flipud(cumsum(flipud(r)));
A = cumsum(ws .* es ./ S0);
Aorig = zeros(size(y));  Aorig(o) = A;
end
