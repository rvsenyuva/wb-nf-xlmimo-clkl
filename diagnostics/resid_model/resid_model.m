function resid_model(stage)
%RESID_MODEL  A model of the compressed residual Gamma(W) for two configurations.
%
%  Usage, from the root of the repository, this folder on the path:
%     resid_model('SMOKE')   every gate and its planted error, two small cells; seconds
%     resid_model('RUN')     the gates, then the cells L4_A and L4_B; minutes
%
%  What is modeled. Gamma(W) = 10*log10 of a ratio of two Cramer-Rao bounds of
%  range: all K_s subcarriers at the carrier, over each at its own frequency. One
%  path, seen through a combiner W with N_RF columns and independent uniform
%  phases; the angle, the path power and the noise power are unknown. Range
%  information: one over such a bound.
%
%  The model. Let u be the element index divided by M, in [-1/2, 1/2], and phi_q
%  the orthonormal polynomial of degree q in u. The combiner is replaced by its
%  effect on the vectors phi_q .* a (a the steering vector at the carrier): the
%  compressed vectors z_q are drawn as independent complex normal vectors with
%  N_RF entries of unit variance. There is no array and no combiner in this file.
%  At subcarrier k the phase of a changes by s_k*u - c_k*u^2 (beam squint and the
%  curvature of the wavefront). This maps the z_q by the matrix with the entries
%  C_pq = integral of phi_p*phi_q*exp(j*(s_k*u - c_k*u^2)) du, and the information
%  matrix of the subcarrier follows from its rows p = 0, 1, 2.
%
%  It needs: M, N_RF, angle, bandwidth, carrier frequency, range over Rayleigh
%  distance, SNR and K_s. Factors built from 1 - N_RF/M account for the finite
%  aperture; they enter the SD and the mean, not the correlation (loc_values).
%
%  It leaves out: that the entries of W have constant modulus (the column space of
%  W is taken as isotropic), more than one path, and every estimator. It is a
%  model of the spread of Gamma over W. It is not a bound.
%
%  Output, in results/paperC_MODL (SMOKE: results/paperC_MODL_smoke): console,
%  one row of sums per batch, one summary row per cell, one row per gate.
%  Base product only. 7-bit ASCII.
% =========================================================================

if nargin < 1 || isempty(stage), stage = ''; end
assert(any(strcmp(stage, {'SMOKE','RUN'})), ...
    'resid_model: stage must be SMOKE or RUN.');
assert(exist(fullfile(pwd,'diagnostics','resid_model','resid_model.m'), 'file') == 2, ...
    'resid_model: start in the root of the repository.');
is_smoke = strcmp(stage, 'SMOKE');
if is_smoke
    OUT_DIR = fullfile('results','paperC_MODL_smoke');
else
    OUT_DIR = fullfile('results','paperC_MODL');
end
if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end
ts = datestr(now, 'yyyymmdd_HHMMSS');
diary(fullfile(OUT_DIR, sprintf('modl_console_%s.txt', ts)));
diary_off = onCleanup(@() diary('off'));
t0 = tic;

fprintf('RESID_MODEL stage %s, tag %s\n', stage, ts);
fprintf('version %s | computer %s | folder %s\n', version, computer, pwd);

% ---- gates --------------------------------------------------------------
GATES = loc_gate_row('', '', 0, 0, 0, 0, '');
GATES = GATES([]);
GATES = loc_all_gates(GATES, is_smoke);
gates_file = fullfile(OUT_DIR, sprintf('modl_gates_%s.csv', ts));
n_bad = sum(strcmp({GATES.verdict}, 'FAIL'));
if n_bad > 0
    loc_write(gates_file, GATES);
    fprintf('RESID_MODEL %s: HALTED AT THE GATES (%d of %d failed)\n', stage, n_bad, numel(GATES));
    error('resid_model: %d gates failed. No cell was computed.', n_bad);
end
fprintf('RESID_MODEL GATES: PASS (%d of %d)\n', numel(GATES), numel(GATES));

% ---- cells --------------------------------------------------------------
CELLS = loc_cells(stage);
SUMM  = [];
SUMS  = cell(1, numel(CELLS));
V     = zeros(3, numel(CELLS));
for ic = 1:numel(CELLS)
    [row, SUMS{ic}, v] = loc_run_cell(CELLS(ic));
    V(:,ic) = v;
    if isempty(SUMM), SUMM = row; else, SUMM(end+1) = row; end %#ok<AGROW>
end

% ---- files and verdicts --------------------------------------------------
loc_write_sums(fullfile(OUT_DIR, sprintf('modl_batches_%s.csv', ts)), CELLS, SUMS);
loc_write(fullfile(OUT_DIR, sprintf('modl_summary_%s.csv', ts)), SUMM);
if ~is_smoke
    [names, reg, tol] = loc_registered();
    ok = loc_agrees(V(:), reg, tol);
    for j = 1:numel(ok)
        GATES(end+1) = loc_gate_row('G-AGREE', names{j}, abs(V(j) - reg(j)), tol(j), 0, 0, ...
            loc_pick(ok(j), 'PASS', 'FAIL')); %#ok<AGROW>
    end
end
loc_write(gates_file, GATES);
fprintf('files: %s, tag %s\n', OUT_DIR, ts);
fprintf('RESID_MODEL %s: COMPLETE | gates %d | cells %d | batches %d | %.1f s\n', ...
    stage, numel(GATES), numel(CELLS), sum([CELLS.batches]), toc(t0));
if ~is_smoke
    for j = 1:numel(ok)
        fprintf('G-AGREE %-10s %s\n', names{j}, loc_pick(ok(j), 'PASS', 'FAIL'));
    end
    fprintf('%s\n', loc_verdict(sum(ok)));
end
end


% =========================================================================
%  CELLS AND ARGUMENTS
% =========================================================================
function C = loc_cells(stage)
if strcmp(stage, 'RUN')
    C    = loc_cell('L4_A', 448, 23, 60, 175e6, 3112310001, 400, 4000);
    C(2) = loc_cell('L4_B', 576,  7, 20, 580e6, 3112310002, 400, 4000);
else
    C    = loc_cell('S1', 64, 8, 40, 400e6, 3112310091, 3, 200);
    C(2) = loc_cell('S2', 32, 3, 60, 800e6, 3112310092, 3, 200);
end
end

function c = loc_cell(name, M, N_RF, theta_deg, B_hz, seed, batches, draws)
% draws: per batch. Common to all cells: f_c = 28 GHz, K_s = 16, SNR 10 dB,
% range 0.125 of the Rayleigh distance.
c = struct('name', name, 'M', M, 'N_RF', N_RF, 'theta_deg', theta_deg, 'B_hz', B_hz, ...
    'f_c', 28e9, 'K_s', 16, 'SNR_dB', 10, 'r_over_rRD', 0.125, 'seed', seed, ...
    'batches', batches, 'draws', draws);
end

function a = loc_args(c)
% The arguments of the model, from the configuration.
theta    = c.theta_deg*pi/180;
lambda_c = 3e8/c.f_c;
r_RD     = 2*((c.M - 1)*lambda_c/2)^2/lambda_c;
r        = c.r_over_rRD*r_RD;
frac     = c.B_hz/c.f_c;
psi      = pi*c.M*cos(theta)*frac;                              % omega*M*B/f_c
curv     = pi*lambda_c/4*sin(theta)^2/r*c.M^2*frac;             % kappa*M^2*B/f_c
tilt     = cos(theta)*lambda_c*c.M/(2*r*sqrt(15));
a        = loc_point(c.N_RF, c.SNR_dB, psi, c.K_s, curv, frac, tilt);
a.M      = c.M;
a.r      = r;
a.fm     = 1 - c.N_RF/c.M;                                      % finite aperture
a.thr    = -a.ref_dB/sqrt(a.fm);                                % used by G-ARG only
end

function a = loc_point(N_RF, SNR_dB, psi, K_s, curv, frac, tilt)
% psi, curv: phase of the squint and of its curvature part over the aperture,
% band edge to band edge [rad]. tilt: weight of the angle in the range gradient,
% in units of phi_1 and phi_2. Columns 1..K_s: the grid of alpha_k in the paper;
% columns K_s+1..2*K_s: the same grid moved to be centered at the carrier.
a = struct('N_RF', N_RF, 'SNR_dB', SNR_dB, 'snr', 10^(SNR_dB/10), 'psi', psi, ...
    'K_s', K_s, 'curv', curv, 'frac', frac, 'tilt', tilt);
off      = [(0:K_s-1) - K_s/2, (1:K_s) - (K_s + 1)/2];
a.s      = psi*off/K_s;
a.c      = curv*off/K_s;
a.alpha  = 1 + frac*off/K_s;
a.ref_dB     = 10*log10(mean(a.alpha(1:K_s).^2));               % Gamma of the full array
a.ref_cen_dB = 10*log10(mean(a.alpha(K_s+1:2*K_s).^2));
end


% =========================================================================
%  THE MODEL
% =========================================================================
function g = loc_squint(a, cut)
% Rows p = 0, 1, 2 of the squint matrices, one page per column of a.s. Degrees
% above P are left out: P is the smallest degree, 4 or more, above which no entry
% up to degree 64 reaches cut.
QMAX = 64;
[u, w, phi] = loc_legendre(240, QMAX);
E = exp(1j*(u*a.s - u.^2*a.c));                                 % 240 x 2*K_s
C = zeros(3, QMAX + 1, 2*a.K_s);
for k = 1:2*a.K_s
    for p = 1:3
        C(p,:,k) = (w.*phi(:,p).*E(:,k)).'*phi;                 % 1 x 65
    end
end
big = max(max(abs(C), [], 3), [], 1);                           % 1 x 65
P = 4;
while P < QMAX && max(big(P+2:QMAX+1)) >= cut
    P = P + 1;
end
g = struct('P', P, 'C', C(:,1:P+1,:));
end

function [u, w, phi] = loc_legendre(NQ, Q)
% Gauss-Legendre nodes u on [-1/2, 1/2], weights w with sum 1, and the
% orthonormal polynomials of degree 0..Q at the nodes, one column each.
y = cos(pi*((1:NQ).' - 0.25)/(NQ + 0.5));
for it = 1:10
    [pn, dp] = loc_legendre_top(y, NQ);
    y = y - pn./dp;
end
[~, dp] = loc_legendre_top(y, NQ);
u   = y/2;
w   = 1./((1 - y.^2).*dp.^2);
phi = zeros(NQ, Q + 1);
phi(:,1) = 1;
phi(:,2) = y;
for q = 2:Q
    phi(:,q+1) = ((2*q - 1)*y.*phi(:,q) - (q - 1)*phi(:,q-1))/q;
end
for q = 0:Q
    phi(:,q+1) = sqrt(2*q + 1)*phi(:,q+1);
end
end

function [pn, dp] = loc_legendre_top(y, NQ)
% Legendre polynomial of degree NQ at y, and its derivative.
pm = ones(size(y));
pn = y;
for q = 2:NQ
    pq = ((2*q - 1)*y.*pn - (q - 1)*pm)/q;
    pm = pn;
    pn = pq;
end
dp = NQ*(y.*pn - pm)./(y.^2 - 1);
end

function [Gp, Gc, Lc] = loc_residual(Z, g, a)
% Z: (N_RF*nb) x (P+1). Column q+1 holds z_q; the rows hold the N_RF entries of
% draw 1, then of draw 2, and so on. Each output is 1 x nb, in dB:
%   Gp  residual on the grid of the paper, less that of the full array
%   Gc  the same on the centered grid, from the same vectors
%   Lc  range bound at the carrier, up to a constant that is the same for all draws
nb = size(Z, 1)/a.N_RF;
I0 = 1./loc_quad(loc_info(Z(:,1:3), 1, a), a.tilt);
Sp = zeros(10, nb);
Sc = zeros(10, nb);
for k = 1:2*a.K_s
    U = Z*g.C(:,:,k).';                                         % plain transpose
    J = loc_info(U, a.alpha(k), a)/a.K_s;
    if k <= a.K_s
        Sp = Sp + J;
    else
        Sc = Sc + J;
    end
end
Gp = 10*log10(1./loc_quad(Sp, a.tilt)./I0) - a.ref_dB;
Gc = 10*log10(1./loc_quad(Sc, a.tilt)./I0) - a.ref_cen_dB;
Lc = -10*log10(I0);
end

function J = loc_info(U, al, a)
% Information matrix of one subcarrier for all draws, exact in the SNR.
% U: (N_RF*nb) x 3, the compressed vectors of degree 0, 1, 2 at this subcarrier.
% J: 10 x nb, the entries 11 12 13 14 22 23 24 33 34 44. Parameters: omega and
% kappa in units of phi_1 and phi_2, path power and noise power in logarithms.
n   = a.N_RF;
nb  = size(U, 1)/n;
u0  = reshape(U(:,1), n, nb);
u1  = reshape(U(:,2), n, nb);
u2  = reshape(U(:,3), n, nb);
G0  = sum(real(conj(u0).*u0), 1);                               % gain on the path
c01 = sum(conj(u0).*u1, 1);
c02 = sum(conj(u0).*u2, 1);
c12 = sum(conj(u1).*u2, 1);
h11 = sum(real(conj(u1).*u1), 1) - real(conj(c01).*c01)./G0;
h22 = sum(real(conj(u2).*u2), 1) - real(conj(c02).*c02)./G0;
h12 = -(real(c12) - real(conj(c01).*c02)./G0);
rho = a.snr*G0;                                                 % SNR after compression
w   = rho./(1 + rho);
f   = 2*a.snr*al^2*w;
v1  = -2*al*w.*imag(c01)./G0;
v2  = 2*al*w.*imag(c02)./G0;
v4  = 1 - w;
J   = [v1.*v1 + f.*h11; v1.*v2 + f.*h12; v1.*w; v1.*v4; ...
       v2.*v2 + f.*h22; v2.*w; v2.*v4; w.*w; w.*v4; v4.*v4 + (n - 1)];
end

function v = loc_quad(J, tilt)
% q.'*inv(J)*q for q = [tilt; 1; 0; 0] and all columns of J at once: Cholesky
% factor L of the matrix scaled to unit diagonal, then forward substitution.
d1  = 1./sqrt(J(1,:));
d2  = 1./sqrt(J(5,:));
d3  = 1./sqrt(J(8,:));
d4  = 1./sqrt(J(10,:));
L21 = J(2,:).*d1.*d2;
L31 = J(3,:).*d1.*d3;
L41 = J(4,:).*d1.*d4;
L22 = sqrt(1 - L21.^2);
L32 = (J(6,:).*d2.*d3 - L31.*L21)./L22;
L42 = (J(7,:).*d2.*d4 - L41.*L21)./L22;
L33 = sqrt(1 - L31.^2 - L32.^2);
L43 = (J(9,:).*d3.*d4 - L41.*L31 - L42.*L32)./L33;
L44 = sqrt(1 - L41.^2 - L42.^2 - L43.^2);
y1  = tilt*d1;
y2  = (d2 - L21.*y1)./L22;
y3  = -(L31.*y1 + L32.*y2)./L33;
y4  = -(L41.*y1 + L42.*y2 + L43.*y3)./L44;
v   = y1.^2 + y2.^2 + y3.^2 + y4.^2;
end


% =========================================================================
%  ONE CELL
% =========================================================================
function [row, T, v] = loc_run_cell(c)
tc = tic;
a  = loc_args(c);
g  = loc_squint(a, 1e-9);
nr = c.N_RF*c.draws;
T  = zeros(c.batches, 10);
rng(c.seed, 'twister');
for b = 1:c.batches
    Z = (randn(nr, g.P + 1) + 1j*randn(nr, g.P + 1))/sqrt(2);
    [Gp, Gc, Lc] = loc_residual(Z, g, a);
    D = Gp - Gc;
    T(b,:) = [c.draws, sum(Gp), sum(Gp.^2), sum(Gp.^3), sum(Gp.^4), ...
              sum(Lc), sum(Lc.^2), sum(Gp.*Lc), sum(D), sum(D.^2)];
end
assert(isreal(T) && all(isfinite(T(:))), 'resid_model: a draw of cell %s is not finite.', c.name);
s  = loc_stats(sum(T, 1));
v  = loc_values(s, a).';                                        % 3 x 1: SD, mean, corr
se = std(loc_values(loc_stats(T), a), 0, 1)/sqrt(c.batches);
row = struct('cell', c.name, 'M', c.M, 'N_RF', c.N_RF, 'theta_deg', c.theta_deg, 'B_hz', c.B_hz, ...
    'f_c_hz', c.f_c, 'K_s', c.K_s, 'SNR_dB', c.SNR_dB, 'r_over_rRD', c.r_over_rRD, 'r_m', a.r, ...
    'psi', a.psi, 'curv', a.curv, 'frac', a.frac, 'tilt', a.tilt, 'Gamma_ref_dB', a.ref_dB, ...
    'P', g.P, 'seed', c.seed, 'batches', c.batches, 'draws', sum(T(:,1)), ...
    'raw_mean', s.mean, 'raw_se_mean', s.se_mean, 'raw_sd', s.sd, 'raw_se_sd', s.se_sd, ...
    'raw_corr', s.corr, 'raw_sd_grids', s.sd_grids, ...
    'SD_dB', v(1), 'se_SD_dB', se(1), 'mean_dB', v(2), 'se_mean_dB', se(2), ...
    'corr', v(3), 'se_corr', se(3), 'elapsed_s', toc(tc));
fprintf('cell %s: %d draws in %d batches, seed %.0f, degrees 0 to %d, %.1f s\n', ...
    c.name, row.draws, c.batches, c.seed, g.P, row.elapsed_s);
end

function s = loc_stats(T)
% From sums to statistics; one row of T, one row of each result. Columns of T:
% count, sums of G, G^2, G^3, G^4, L, L^2, G*L, D, D^2, with G the residual on the
% grid of the paper, L the bound at the carrier, D the difference of the two grids.
n  = T(:,1);
m  = T(:,2)./n;
m2 = T(:,3)./n - m.^2;
m4 = T(:,5)./n - 4*m.*T(:,4)./n + 6*m.^2.*T(:,3)./n - 3*m.^4;
l  = T(:,6)./n;
l2 = T(:,7)./n - l.^2;
d  = T(:,9)./n;
s  = struct();
s.mean     = m;
s.sd       = sqrt(m2.*n./(n - 1));
s.se_mean  = s.sd./sqrt(n);
s.se_sd    = sqrt((m4 - m2.^2)./n)./(2*s.sd);
s.corr     = (T(:,8)./n - m.*l)./sqrt(m2.*l2);
s.sd_grids = sqrt((T(:,10)./n - d.^2).*n./(n - 1));
end

function v = loc_values(s, a)
% SD, mean and correlation of Gamma after the finite-aperture factors.
v = [sqrt(a.fm)*sqrt(s.sd.^2 + 1.8/a.M*s.sd_grids.^2), ...
     a.ref_dB + a.fm*(1 + 1.3/a.M)*s.mean, ...
     s.corr];
end


% =========================================================================
%  GATES
% =========================================================================
function G = loc_all_gates(G, is_smoke)
plants = false;
if is_smoke, plants = [false, true]; end
names = {'L4_A','L4_B','small'};
for pl = plants
    G = loc_gate(G, 'G-ARG', 'both cells', loc_stat_arg(pl), 5.01e-10, 1, pl);
    for q = 1:3
        [s1, s2] = loc_stat_quad(q, pl);
        G = loc_gate(G, 'G-QUAD', [names{q} ' norm'], s1, 1e-12, 1, pl);
        G = loc_gate(G, 'G-QUAD', [names{q} ' cut'],  s2, 0,     1, pl);
    end
    for q = 1:3
        G = loc_gate(G, 'G-FIX', names{q}, loc_stat_fix(q, pl), 1e-9, 1, pl);
    end
    G = loc_gate(G, 'G-ZERO', 'no squint', loc_stat_zero(pl), 1e-10, 1, pl);
    G = loc_gate(G, 'G-SEED', 'all seeds', loc_stat_seed(pl), 0,     1, pl);
end
if is_smoke
    G = loc_gate(G, 'G-AGREE', 'made-up',     loc_stat_agree(0), 0, 0, false);
    G = loc_gate(G, 'G-AGREE', 'value off',   loc_stat_agree(1), 0, 0, true);
    G = loc_gate(G, 'G-AGREE', 'value NaN',   loc_stat_agree(2), 0, 0, true);
end
end

function G = loc_gate(G, name, where, stat, limit, halts, is_plant)
% PASS when stat <= limit. NaN fails. A planted error must fail its gate.
ok = (stat <= limit);
if is_plant
    v = loc_pick(ok, 'FAIL', 'PASS');
    fprintf('PLANT %-8s %-11s stat %.3e limit %.2e: planted error %s\n', name, where, stat, limit, ...
        loc_pick(ok, 'NOT CAUGHT', 'caught'));
    name = ['PLANT-' name];
else
    v = loc_pick(ok, 'PASS', 'FAIL');
    fprintf('GATE  %-8s %-11s stat %.3e limit %.2e: %s (%s)\n', name, where, stat, limit, v, ...
        loc_pick(halts == 1, 'halting', 'reported'));
end
G(end+1) = loc_gate_row(name, where, stat, limit, halts, is_plant, v);
end

function r = loc_gate_row(name, where, stat, limit, halts, is_plant, verdict)
r = struct('gate', name, 'where', where, 'stat', stat, 'limit', limit, ...
    'halts', double(halts), 'plant', double(is_plant), 'verdict', verdict);
end

function s = loc_pick(c, a, b)
if c, s = a; else, s = b; end
end

function s = loc_stat_arg(plant)
% The arguments formed here against the printed ones (nine decimals) of the
% computation whose values are registered. Plant: one element too many.
T = [23, 10,  4.398229715, 16, 0.059168713, 0.001727469, 0.006250000, 0.002315674; ...
      7, 10, 35.223145339, 16, 0.030555717, 0.005503043, 0.020714286, 0.003381559];
C = loc_cells('RUN');
s = 0;
for i = 1:2
    c = C(i);
    if plant, c.M = c.M + 1; end
    a = loc_args(c);
    s = max(s, max(abs([a.N_RF, a.SNR_dB, a.psi, a.K_s, a.curv, a.thr, a.frac, a.tilt] - T(i,:))));
end
end

function [s1, s2] = loc_stat_quad(q, plant)
% s1: the three rows used of each squint matrix have unit norm over the degrees
% 0..P. s2: P against the cut of the independent program. The part cut off is
% below 61*(1e-9)^2, so the limit of s1 is rounding. Plant: a cut at 1e-3.
cut = 1e-9;
if plant, cut = 1e-3; end
[a, P] = loc_case(q);
g  = loc_squint(a, cut);
s1 = max(max(abs(sum(abs(g.C).^2, 2) - 1), [], 1), [], 3);
s2 = abs(g.P - P);
end

function [a, P, X] = loc_case(q)
% Three cases for G-QUAD and G-FIX. P and X come from an independent program that
% sums the squint matrices as a power series and eliminates the unknowns in turn.
% Rows of X, in dB: residual on the grid of the paper less that of the full array;
% the same on the centered grid; 10*log10 of the range information at the carrier.
% One column per vector set of loc_fixed. They say nothing about the cells: the
% input is made up.
C = loc_cells('RUN');
if q == 1
    a = loc_args(C(1));
    P = 11;
    X = [0.077191218014844132, -0.020722703295460613, 0.054206238366614319; ...
         0.051583065141556736, 0.016195705698427459, -0.01047476376210988; ...
         26.345844816026212, 25.978717222494957, 26.999341500337451];
elseif q == 2
    a = loc_args(C(2));
    P = 26;
    X = [-0.07854820662070551, -0.059886634523815152, 1.3614654534401065; ...
         -0.072398513176820015, -0.086360058008651652, 1.1798397688375066; ...
         21.277716189794795, 20.290036661884461, 19.741766270218349];
else
    a = loc_point(4, 2, 9, 8, 6, 0.25, 0.4);
    P = 18;
    X = [1.4868446804256066, 1.6007913901110102, 2.9727586430398856; ...
         1.6647294337686396, 1.7015251540989556, 2.8641031655790226; ...
         9.1159463425076961, 6.0175020759874442, 6.2883025924574181];
end
end

function Z = loc_fixed(n, P, nt)
% Input vectors from a closed formula, in the layout of loc_residual: chain m,
% draw t, degree q.
m = repmat((1:n).', nt, 1);
t = reshape(ones(n, 1)*(1:nt), n*nt, 1);
Z = zeros(n*nt, P + 1);
for q = 0:P
    Z(:,q+1) = cos(0.7*m*(q + 1) + 0.3*m.^2 + 1.1*t*(q + 2)) + ...
        1j*sin(0.5*m*(q + 2) + 0.2*m.^2.*t + 0.9*t + 0.4*q^2);
end
end

function s = loc_stat_fix(q, plant)
% Largest difference in dB from the values of the independent program. Plant: the
% conjugate of the input vectors.
[a, P, X] = loc_case(q);
g = loc_squint(a, 1e-9);
s = Inf;
if g.P == P
    Z = loc_fixed(a.N_RF, P, 3);
    if plant, Z = conj(Z); end
    [Gp, Gc, Lc] = loc_residual(Z, g, a);
    s = max(max(abs([Gp; Gc; -Lc] - X)));
end
end

function s = loc_stat_zero(plant)
% No squint, no curvature, no bandwidth fraction: the residual is zero for every
% draw. Plant: a small squint.
psi = 0;
if plant, psi = 0.05; end
a = loc_point(5, 10, psi, 16, 0, 0, 0.3);
g = loc_squint(a, 1e-9);
[Gp, Gc] = loc_residual(loc_fixed(5, g.P, 4), g, a);
s = max(abs([Gp, Gc]));
end

function bad = loc_stat_seed(plant)
% Repeats and seeds out of range, RUN and SMOKE together.
C = [loc_cells('RUN'), loc_cells('SMOKE')];
s = [C.seed];
if plant, s(end) = s(1); end
bad = (numel(s) - numel(unique(s))) + sum(s < 0 | s >= 2^32 | s ~= floor(s));
end

function bad = loc_stat_agree(kind)
% The comparison of G-AGREE and its verdict line on made-up values close to the
% registered ones. kind 1: one value outside its tolerance. kind 2: one value NaN.
[~, reg, tol] = loc_registered();
v = reg + 0.99*tol.*[1; -1; 1; -1; 1; -1];
if kind == 1, v(2) = reg(2) - 1.01*tol(2); end
if kind == 2, v(5) = NaN; end
ok  = loc_agrees(v, reg, tol);
bad = sum(~ok) + ~strcmp(loc_verdict(sum(ok)), 'RESID_MODEL AGREEMENT: PASS (6 of 6)');
end

function ok = loc_agrees(v, reg, tol)
ok = abs(v - reg) <= tol;                                       % NaN: false
end

function s = loc_verdict(k)
% k: number of the six values that agree.
if k == 6
    s = 'RESID_MODEL AGREEMENT: PASS (6 of 6)';
else
    s = sprintf('RESID_MODEL AGREEMENT: FAIL (%d of 6). NO VALUE OF THIS RUN IS PRINTED', k);
end
end

function [names, reg, tol] = loc_registered()
% The values registered on 2026-12-27, from another program of the same model with
% as many draws a cell, and the tolerances: four times the standard error of a
% difference of two such computations. SD and mean in dB.
R = {'L4_A', 'SD', 0.264018, 0.001033; ...
     'L4_A', 'mean', 0.046721, 0.00115; ...
     'L4_A', 'corr', 0.682375, 0.003184; ...
     'L4_B', 'SD', 1.700593, 0.006156; ...
     'L4_B', 'mean', 0.605016, 0.007559; ...
     'L4_B', 'corr', 0.910250, 0.0008165};
names = strcat(R(:,1), {' '}, R(:,2));
reg = cell2mat(R(:,3));
tol = cell2mat(R(:,4));
end


% =========================================================================
%  FILES
% =========================================================================
function loc_write_sums(name, C, SUMS)
% One line per batch: the count and the sums of loc_stats.
fid = fopen(name, 'w');
assert(fid > 0, 'resid_model: cannot open %s.', name);
fprintf(fid, 'cell,batch,count,sum_G,sum_G2,sum_G3,sum_G4,sum_L,sum_L2,sum_GL,sum_D,sum_D2\n');
for i = 1:numel(C)
    T = [(1:C(i).batches).', SUMS{i}];
    fprintf(fid, [C(i).name ',%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n'], T.');
end
fclose(fid);
end

function loc_write(name, S)
% One header line from the field names, one line per element.
f = fieldnames(S);
fid = fopen(name, 'w');
assert(fid > 0, 'resid_model: cannot open %s.', name);
fprintf(fid, '%s\n', strjoin(f.', ','));
for i = 1:numel(S)
    for j = 1:numel(f)
        v = S(i).(f{j});
        if j > 1, fprintf(fid, ','); end
        if ischar(v), fprintf(fid, '%s', v); else, fprintf(fid, '%.17g', v); end
    end
    fprintf(fid, '\n');
end
fclose(fid);
end
