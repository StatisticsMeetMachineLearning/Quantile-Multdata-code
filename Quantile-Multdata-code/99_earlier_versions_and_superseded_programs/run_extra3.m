function run_extra3(nw, R, B, tag, part, nparts)
% Three further simulation studies (SIMULATED DATA ONLY). Parallel over all (design, sample) jobs, can be split over two computers.
%   Study A  larger clusters:     J = 5 and 10 members per cluster, n = 100 clusters.  Cluster multiplier vs member-wise multiplier.
%   Study B  constant-effect test: size and power of the sup-type test that the coefficient of D is constant over tau in [0.1, 0.5]
%                                  (cluster multiplier and member-wise multiplier), n = 200 and 400 clusters of two members.
%   Study C  misspecified model:   the true quantile function has a quadratic term in X that the fitted linear model leaves out;
%                                  coverage of the interval for the pseudo-true value (limit of the estimator), n = 200 and 400.
%
%   run_extra3(2, 4, 10, 'test')                 % quick test (a few minutes)
%   run_extra3(20)                                % one computer, 20 workers, 300 samples per design, B = 100
%   run_extra3(20, 300, 100, 'final3', 1, 2)      % computer 1 of 2
%   run_extra3(20, 300, 100, 'final3', 2, 2)      % computer 2 of 2;  then copy archive\yincai... see README, and run merge_extra3
%
% Data (all studies): n clusters of J members.  D_i ~ Bernoulli(0.5) (cluster level); X_ij = sqrt(.5) a_i + sqrt(.5) b_ij (correlation 0.5);
%   log T_ij = 0.3 X_ij + 0.5 D_i + qc (X_ij^2 - 1) + 0.7 (1 + gam D_i) eps_ij,   eps exchangeable N(0,1) with correlation 0.6;
%   log C_ij = c0 + 0.9 V_ij, V exchangeable N(0,1) with correlation 0.35, c0 chosen for 35% censoring (noninformative).
%   Studies A, B have qc = 0.  The true quantile coefficients are 0.7 Phi^{-1}(tau) (intercept), 0.5 + 0.7 gam Phi^{-1}(tau) (D), 0.3 (X).
%   Study B uses gam = 0 (null), 0.25, 0.5.  Study C uses qc = 0.25, gam = 0.
if nargin < 1 || isempty(nw), nw = 12; end
if nargin < 2 || isempty(R),  R  = 300; end
if nargin < 3 || isempty(B),  B  = 100; end
if nargin < 4 || isempty(tag), tag = 'final3'; end
if nargin < 5 || isempty(part), part = 1; end
if nargin < 6 || isempty(nparts), nparts = 1; end
DS = make_designs();  nd = numel(DS);
outdir = fullfile('archive', ['extra3_' tag]);
if ~exist(outdir, 'dir'), mkdir(outdir); end
c0s = zeros(1, nd);
for k = 1:nd, c0s(k) = calibrate_c0(DS{k}, 0.35);  fprintf('design %s: c0 = %.3f\n', DS{k}.name, c0s(k)); end
% pseudo-true value of the linear fit under the quadratic design (study C): one large sample, two members per cluster
truthC = nan(2, 3);
if any(cellfun(@(d) d.qc ~= 0, DS))
    kc = find(cellfun(@(d) d.qc ~= 0, DS), 1);  dC = DS{kc};  dC.n = 6000;
    rng(777, 'twister');
    [Z, y, ev, ~] = gen_data(dC, dC.n, c0s(kc));
    grid = round((0:0.05:0.5)', 10);
    [e0, nok] = cqr_fit_path(Z, y, ev, ones(numel(y), 1), grid);
    if nok < numel(grid), error('large-sample fit for the pseudo-true value failed'); end
    truthC = e0([6 11], :);   % tau = 0.25, 0.5
    fprintf('pseudo-true (study C), tau = 0.25 and 0.5:\n'); disp(truthC);
end
save(fullfile(outdir, 'truth_extra3.mat'), 'truthC');
J = zeros(0, 2);
for r = 1:R, for k = 1:nd, J(end+1, :) = [k r]; end, end %#ok<AGROW>
idx = (1:size(J, 1))';  J = J(mod(idx - 1, nparts) == part - 1, :);
delete(gcp('nocreate'));
pc = parcluster('Processes');  if pc.NumWorkers < nw, pc.NumWorkers = nw; end
parpool(pc, nw);
diary(fullfile(outdir, sprintf('log_part%d.txt', part)));
CK = 3*nw;  nch = ceil(size(J, 1)/CK);  t0 = tic;
for c = 1:nch
    f = fullfile(outdir, sprintf('chunk_p%d_%04d.mat', part, c));
    if exist(f, 'file'), continue; end
    jj = (c-1)*CK+1 : min(c*CK, size(J, 1));
    res = cell(numel(jj), 1);  Jc = J(jj, :);
    parfor k = 1:numel(jj)
        res{k} = one_job(DS{Jc(k, 1)}, Jc(k, 1), Jc(k, 2), c0s(Jc(k, 1)), B);
    end
    save(f, 'res', 'Jc');
    fprintf('  chunk %d of %d done, %.1f min elapsed\n', c, nch, toc(t0)/60);
end
if nparts == 1
    summarize_extra3({outdir});
    fprintf('Total %.1f min.\nWritten extra3_summary.csv and extra3_tests.csv (simulated data only). Send them back.\n', toc(t0)/60);
else
    fprintf('Total %.1f min. Part %d of %d finished. Chunk files are in %s\n', toc(t0)/60, part, nparts, outdir);
end
diary off;
end

% ---------------------------------------------------------------------------------------------------------------------
function DS = make_designs()
DS = {};
mk = @(name, study, n, J, gam, qc, member) struct('name', name, 'study', study, 'n', n, 'J', J, 'gam', gam, 'qc', qc, 'member', member);
DS{end+1} = mk('A_J5_n100',  'A', 100, 5,  0, 0, true);
DS{end+1} = mk('A_J10_n100', 'A', 100, 10, 0, 0, true);
for n = [200 400]
    for g = [0 0.25 0.5]
        DS{end+1} = mk(sprintf('B_n%d_gam%g', n, g), 'B', n, 2, g, 0, true); %#ok<AGROW>
    end
end
for n = [200 400]
    DS{end+1} = mk(sprintf('C_n%d_quad', n), 'C', n, 2, 0, 0.25, false); %#ok<AGROW>
end
end

function out = one_job(d, did, r, c0, B)
out = struct('ok', false, 'did', did, 'r', r);
n = d.n;  Jm = d.J;
grid = round((0:0.05:0.5)', 10);  G = numel(grid);
gidx = [6 11];  win = find(grid >= 0.1 - 1e-9);
rng(20261214 + 100003*did + r, 'twister');
[Z, y, ev, cid] = gen_data(d, n, c0);
m = numel(y);
[e0, nok] = cqr_fit_path(Z, y, ev, ones(m, 1), grid);
if nok < G, return; end
estQ = e0(gidx, :);
rng(20261214 + 100003*did + 50000 + r, 'twister');
nsch = 1 + double(d.member);
SE = nan(2, 3, 2);  rej = nan(1, 2);  stat = nan;
for s = 1:nsch
    Rm = nan(B, G, 3);  nv = 0;
    for b = 1:B
        if s == 1, wc = -log(rand(n, 1));  w = wc(cid); else, w = -log(rand(m, 1)); end
        [e2, ok2] = cqr_fit_path(Z, y, ev, w, grid);
        if ok2 == G, nv = nv + 1;  Rm(nv, :, :) = reshape(e2, 1, G, 3); end
    end
    if nv < 10, return; end
    Rm = Rm(1:nv, :, :);
    SE(:, :, s) = reshape(std(Rm(:, gidx, :), 0, 1), 2, 3);
    if strcmp(d.study, 'B')
        ek = e0(win, 2)';  Rk = reshape(Rm(:, win, 2), nv, numel(win));
        st = max(abs(ek - mean(ek)));
        Rc = Rk - mean(Rk, 2);
        ref = max(abs(Rc - (ek - mean(ek))), [], 2);
        rej(s) = double(st > qtl(ref, 0.95));
        if s == 1, stat = st; end
    end
end
out.ok = true;  out.estQ = estQ;  out.seC = SE(:, :, 1);  out.seM = SE(:, :, nsch);  out.hasM = d.member;
out.rej = rej;  out.stat = stat;  out.cens = 1 - mean(ev);
end

function [Z, y, ev, cid] = gen_data(d, n, c0)
Jm = d.J;
D = double(rand(n, 1) < 0.5);
a = randn(n, 1);  X = sqrt(0.5)*a + sqrt(0.5)*randn(n, Jm);
e = sqrt(0.6)*randn(n, 1) + sqrt(0.4)*randn(n, Jm);
sc = 0.7*(1 + d.gam*D);
lt = 0.3*X + 0.5*D + d.qc*(X.^2 - 1) + sc .* e;
v = sqrt(0.35)*randn(n, 1) + sqrt(0.65)*randn(n, Jm);
lc = c0 + 0.9*v;
evm = lt <= lc;  ym = min(lt, lc);
y = ym(:);  ev = double(evm(:));
Z = [ones(n*Jm, 1), repmat(D, Jm, 1), X(:)];
cid = repmat((1:n)', Jm, 1);
end

function c0 = calibrate_c0(d, target)
nn = 20000;  rng(99, 'twister');  st = rng;
f = @(c) cens_at(c, d, nn, st) - target;
c0 = fzero(f, [-4 6]);
end
function r = cens_at(c0, d, nn, st)
rng(st);  [~, ~, ev] = gen_data(d, nn, c0);  r = 1 - mean(ev);
end

function q = qtl(x, p)
x = sort(x(:));  pos = (numel(x) - 1) * p + 1;  lo = floor(pos);  hi = ceil(pos);
q = x(lo) + (pos - lo) * (x(hi) - x(lo));
end
