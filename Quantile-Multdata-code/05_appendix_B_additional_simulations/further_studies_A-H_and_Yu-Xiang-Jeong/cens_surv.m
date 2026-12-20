function G = cens_surv(type, y, ev, gam, strat, covZ)
% Estimate of the censoring survival function at the observed time of each observation, with multipliers gam (perturbed estimator).
%   'pooled' : one Kaplan-Meier curve of the censoring times (the estimator of Yu, Xiang and Jeong)
%   'strat'  : one Kaplan-Meier curve for each value of strat
%   'cox'    : Cox model for the censoring time with covariates covZ, G(t | z) = exp(-A0(t) exp(z' g)) (their suggestion in the Discussion)
y = y(:);  ev = ev(:);  gam = gam(:);  m = numel(y);
switch type
    case 'pooled'
        G = km_w(y, ev, gam);
    case 'strat'
        G = ones(m, 1);  lab = unique(strat);
        for q = 1:numel(lab)
            ix = find(strat == lab(q));  G(ix) = km_w(y(ix), ev(ix), gam(ix));
        end
    case 'cox'
        [g, A] = cox_w(covZ, y, 1 - ev, gam);
        G = exp(-A .* exp(covZ * g));
    otherwise
        error('unknown type');
end
end

function G = km_w(y, ev, gam)
[ys, o] = sort(y);  gs = gam(o);  cs = (1 - ev(o)) .* gs;
atrisk = flipud(cumsum(flipud(gs)));
f = 1 - cs ./ atrisk;  f(~isfinite(f)) = 1;
Gs = cumprod(f);
G = zeros(size(y));  G(o) = Gs;
end
