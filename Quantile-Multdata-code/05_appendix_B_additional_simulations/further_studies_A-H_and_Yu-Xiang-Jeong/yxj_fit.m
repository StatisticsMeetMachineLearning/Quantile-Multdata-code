function b = yxj_fit(Z, y, ev, tau, gam, Gw)
% Estimator of Yu, Xiang and Jeong (Statistica Sinica, to appear), equation (2.6) with t0 = 0 (the quantile of log T itself):
%   sum_ij X_ij [ Delta_ij I{Y_ij <= exp(X_ij' a)} / Ghat(Y_ij) - tau ] = 0,   Ghat = estimate of the censoring survival function,
% solved as the linear program (2.7) (written here in an equivalent form).  gam: multipliers (ones for the point estimate);
% Gw: Ghat at the observed time of each observation (m x 1).  Returns [] on failure.
evi = ev == 1;
w = gam(evi) ./ max(Gw(evi), 1e-3);
q = tau * (Z' * gam);
b = lp_core(Z(evi, :), y(evi), w, q);
end
