function rgam_run(stage)
%RGAM_RUN  Bounds-only run on the compressed residual Gamma(W) (eq:residual).
%
%  New file of task RGAM (author decision RESIDV-D1). Specification:
%  paperC-lab, sessions/2026-12-27_RGAM/SPEC_RGAM.md. Registered values:
%  register_rgam.csv of the same folder. No existing file is changed.
%
%  Usage (from the root of the repository, src and diagnostics/rgam on the
%  path):   rgam_run('SMOKE')    every line once, planted inputs, seconds
%           rgam_run('RUN')      gates, then the cells
%
%  Cells of 'RUN', in this order
%    L3  focused columns, no draws   ideal, beams half a bin and one bin apart
%    L2  combiner that follows the squint, W_k = diag(a_k .* conj(a_0))*W
%    L4  the two blind cells
%    L1  the ladder over the number of RF chains at M = 256
%  No estimator, no optimizer, no toolbox call of its own.
%  (src/wb_crb_compressed.m, called by the gates, uses prctile.)
%
%  Never parsed or run by its writer (rule N6). 7-bit ASCII.
% =========================================================================

if nargin < 1 || isempty(stage), stage = ''; end
assert(any(strcmp(stage, {'SMOKE','RUN'})), ...
    'rgam_run: stage must be SMOKE or RUN.');
assert(exist(fullfile(pwd,'src','wb_crb_compressed.m'), 'file') == 2, ...
    'rgam_run: start in the root of the repository.');
is_smoke = strcmp(stage, 'SMOKE');
if is_smoke
    OUT_DIR = fullfile('results','paperC_RGAM_smoke');
else
    OUT_DIR = fullfile('results','paperC_RGAM');
end
if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end
ts = datestr(now, 'yyyymmdd_HHMMSS');
diary(fullfile(OUT_DIR, sprintf('rgam_console_%s.txt', ts)));
diary_off = onCleanup(@() diary('off'));
t0 = tic;

% ---- limits and seeds (SPEC_RGAM.md Sec. 3) -----------------------------
LIM = struct();
LIM.cond_W   = 1e10;     % focused columns: above this, not computed
LIM.cond_eq  = 4.5e9;    % equilibrated J: value of t53_randw_residual.m
LIM.eq_dB    = 1e-7;     % G-EQ, G-EQ10: new function against the old one
LIM.sq_dB    = 1e-6;     % G-SQ: square combiner
LIM.a5_dB    = 1e-9;     % G-A5: Gamma of logged draws
LIM.a5_rel   = 1e-9;     % G-A5V: bounds of logged draws, relative
LIM.sfi_rel  = 1e-10;    % G-SFI: identity of the information matrix
LIM.hand     = 1e-12;    % G-HAND: hand-worked case
LIM.z        = 1.959963984540054;

fprintf('RGAM stage %s, tag %s\n', stage, ts);
fprintf('version %s | computer %s | folder %s\n', version, computer, pwd);
P = setup_production_P_v4('snr', 'full');
PLAN = loc_plan(stage);
fprintf('constants: c0 %.17g fc %.17g lambda_c %.17g d_ant %.17g N %d K_s %d\n', ...
    P.c0, P.fc, P.lambda_c, P.d_ant, P.N, P.K_s);
fprintf('limits: '); disp(LIM);
fprintf('cells planned: %d; draws planned: %d\n', numel(PLAN), sum([PLAN.draws]));

% ---- gates --------------------------------------------------------------
GATES = loc_gate_row('', '', 0, 0, 0, 0, '');
GATES = GATES([]);
GATES = loc_all_gates(P, PLAN, LIM, is_smoke, GATES);
n_bad = sum(strcmp({GATES.verdict}, 'FAIL') & [GATES.halting] == 1);
if n_bad > 0
    loc_write(fullfile(OUT_DIR, sprintf('rgam_gates_%s.csv', ts)), GATES);
    fprintf('RGAM %s VERDICT: HALTED AT THE GATES (%d halting gates failed)\n', stage, n_bad);
    error('rgam_run: %d halting gates failed. No cell was computed.', n_bad);
end
fprintf('RGAM GATES VERDICT: PASS (%.1f s)\n\n', toc(t0));

% ---- cells --------------------------------------------------------------
draws_file = fullfile(OUT_DIR, sprintf('rgam_draws_%s.csv', ts));
fid = fopen(draws_file, 'w');
assert(fid > 0, 'rgam_run: cannot open %s.', draws_file);
draws_off = onCleanup(@() loc_close(fid));
fprintf(fid, ['item,cell,cell_id,kind,' ...
    'draw,seed,Gamma_dB,V_carrier,V_band,Lc_dB,Lb_dB,cond_W,cond_eq\n']);
SUMM = [];
for ic = 1:numel(PLAN)
    [row, GATES] = loc_run_cell(PLAN(ic), P, LIM, fid, GATES);
    if isempty(SUMM), SUMM = row; else, SUMM(end+1) = row; end %#ok<AGROW>
end
clear draws_off                                  % closes the file

FIT = loc_fit(SUMM(strcmp({SUMM.item}, 'L1')), LIM);
n_rows = loc_count_rows(draws_file);
GATES = loc_gate(GATES, 'G-ROWS', 'all', abs(n_rows - sum([PLAN.draws])), 0, 0, false);

loc_write(fullfile(OUT_DIR, sprintf('rgam_summary_%s.csv', ts)), SUMM);
loc_write(fullfile(OUT_DIR, sprintf('rgam_fit_%s.csv', ts)), FIT);
loc_write(fullfile(OUT_DIR, sprintf('rgam_gates_%s.csv', ts)), GATES);

n_fail = sum(strcmp({GATES.verdict}, 'FAIL'));
n_nc   = sum(strcmp({SUMM.status}, 'NOT_COMPUTED'));
fprintf('\nRGAM %s VERDICT: COMPLETE | gates failed %d of %d | cells %d, not computed %d | rows %d | %.1f s\n', ...
    stage, n_fail, numel(GATES), numel(SUMM), n_nc, n_rows, toc(t0));
fprintf('files: %s, tag %s\n', OUT_DIR, ts);
end


% =========================================================================
%  PLAN, SEEDS, SCENE
% =========================================================================
function C = loc_plan(stage)
% One row per cell. Angle 40 deg, range 0.125 r_RD, 10 dB, 16 subcarriers
% and 28 GHz unless a row says otherwise.
KINDS = {'ideal','half','one'};
C = loc_cell('', '', '', 0, 0, 0, 0, 0, 0);
C = C([]);
if strcmp(stage, 'RUN')
    for M = [64, 256]
        for B = [400e6, 1600e6]
            for n = [3:12, 14, 16, 20, 24, 32]
                for q = 1:3
                    name = sprintf('L3_M%03d_B%04d_n%02d_%s', M, round(B/1e6), n, KINDS{q});
                    C(end+1) = loc_cell('L3', name, KINDS{q}, M, n, 40, B, 1, 0); %#ok<AGROW>
                end
            end
        end
    end
    C(end+1) = loc_cell('L2', 'L2_M064', 'follow',  64,  8, 40, 400e6,   100, 1);
    C(end+1) = loc_cell('L2', 'L2_M256', 'follow', 256,  8, 40, 400e6,   100, 2);
    C(end+1) = loc_cell('L4', 'L4_A',    'random', 448, 23, 60, 175e6, 40000, 3);
    C(end+1) = loc_cell('L4', 'L4_B',    'random', 576,  7, 20, 580e6, 40000, 4);
    C(end+1) = loc_cell('L1', 'L1_n04',  'random', 256,  4, 40, 400e6, 10000, 5);
    C(end+1) = loc_cell('L1', 'L1_n08',  'random', 256,  8, 40, 400e6, 10000, 6);
    C(end+1) = loc_cell('L1', 'L1_n16',  'random', 256, 16, 40, 400e6, 10000, 7);
    C(end+1) = loc_cell('L1', 'L1_n32',  'random', 256, 32, 40, 400e6, 10000, 8);
else
    for q = 1:3
        C(end+1) = loc_cell('L3', ['S3_n04_' KINDS{q}], KINDS{q}, 64, 4, 40, 400e6, 1, 0); %#ok<AGROW>
    end
    C(end+1) = loc_cell('L3', 'S3_n32_half', 'half', 64, 32, 40, 400e6, 1, 0);
    C(end+1) = loc_cell('L2', 'S2',     'follow', 64,  4, 40, 400e6,  3, 91);
    C(end+1) = loc_cell('L4', 'S4',     'random', 32,  3, 60, 800e6, 40, 92);
    C(end+1) = loc_cell('L1', 'S1_n04', 'random', 64,  4, 40, 400e6, 40, 93);
    C(end+1) = loc_cell('L1', 'S1_n08', 'random', 64,  8, 40, 400e6, 40, 94);
    C(end+1) = loc_cell('L1', 'S1_n16', 'random', 64, 16, 40, 400e6, 40, 95);
    C(end+1) = loc_cell('L1', 'S1_n32', 'random', 64, 32, 40, 400e6, 40, 96);
end
end

function c = loc_cell(item, name, kind, M, n, theta_deg, B_hz, draws, cell_id)
c = struct('item', item, 'name', name, 'kind', kind, 'M', M, 'n', n, ...
    'theta_deg', theta_deg, 'B_hz', B_hz, 'draws', draws, 'cell_id', cell_id);
end

function s = loc_seed(cell_id, draw)
% One seed per draw. Cells 1 to 8: the run. 81 to 86: the gates.
% 91 to 96: the smoke stage.
s = 2712000000 + 100000*cell_id + draw;
end

function W = loc_draw(seed, M, n)
% The draw rule of t53_randw_residual.m: one generator call per draw.
s = RandStream('mt19937ar', 'Seed', seed);
W = (1/sqrt(M)) * exp(1j*2*pi*rand(s, M, n));
end

function sc = loc_scene(P, M, n, theta_deg, B_hz, rho, SNR_dB)
sc = struct();
sc.G         = struct('M', M, 'N', P.N, 'lambda_c', P.lambda_c, 'd_ant', P.d_ant);
sc.n         = n;
sc.theta_deg = theta_deg;
sc.theta     = theta_deg*pi/180;
sc.r         = rho * 2*((M-1)*P.d_ant)^2/P.lambda_c;
sc.p         = 1;
sc.SNR_dB    = SNR_dB;
sc.N0        = sc.p*10^(-SNR_dB/10);
sc.K         = P.K_s;
k_idx        = (-(P.K_s/2):(P.K_s/2-1)).';
sc.alpha     = 1 + k_idx*((B_hz/P.K_s)/P.fc);
sc.ref_dB    = 10*log10(mean(sc.alpha.^2));
sc.floor_dB  = 20/P.K_s*sum(log10(sc.alpha));
sc.mb        = (0:M-1).' - (M-1)/2;
sc.omega     = 2*pi*P.d_ant/P.lambda_c*cos(sc.theta);
sc.kappa     = pi*P.d_ant^2/P.lambda_c*sin(sc.theta)^2/sc.r;
sc.a0        = loc_steer(sc, 1);
end

function a = loc_steer(sc, al)
a = exp(1j*al*sc.omega*sc.mb - 1j*al*sc.kappa*sc.mb.^2);
end

function [V, info] = loc_new(sc, alpha, W)
[V, info] = rgam_crb1path(sc.theta, sc.r, sc.p, sc.N0, sc.G, alpha, W);
end

function V = loc_old(sc, alpha, W)
% The same bound from src/wb_crb_compressed.m (one W for all subcarriers).
Q = struct('M', sc.G.M, 'N', sc.G.N, 'N_RF', size(W, 2), 'lambda_c', sc.G.lambda_c, ...
    'd_ant', sc.G.d_ant, 'K_s', numel(alpha), 'alpha_k_vec', alpha(:));
o = struct();
o.W_list     = {W};
o.return_raw = true;
[~, ~, info] = wb_crb_compressed(sc.theta, sc.r, sc.p, sc.N0, Q, o);
g_om = -2*sc.r*cos(sc.theta)/(2*pi*sc.G.d_ant/sc.G.lambda_c*sin(sc.theta)^2);
g_ka = -sc.r/sc.kappa;
V = g_om^2*info.raw.eq.C_oo + 2*g_om*g_ka*info.raw.eq.C_ok + g_ka^2*info.raw.eq.C_kk;
end

function Wk = loc_follow(sc, W, wrong)
% W_k = diag(a_k .* conj(a_0))*W, one page per subcarrier.
% wrong = true is the planted error: a_0 not conjugated.
Wk = zeros(sc.G.M, size(W, 2), sc.K);
b  = conj(sc.a0);
if wrong, b = sc.a0; end
for k = 1:sc.K
    Wk(:,:,k) = (loc_steer(sc, sc.alpha(k)).*b*ones(1, size(W, 2))).*W;
end
end

function W = loc_columns(kind, sc)
% Focused columns. ideal: the span of mb.^q .* a_0, q = 0..n-1, written with
% Legendre polynomials (same span). half, one: a_0 times phase ramps,
% symmetric about zero, half a period or one period over the M elements apart.
M = sc.G.M;
n = sc.n;
if strcmp(kind, 'ideal')
    u = sc.mb/((M-1)/2);
    W = zeros(M, n);
    W(:,1) = 1;
    W(:,2) = u;
    for q = 2:n-1
        W(:,q+1) = ((2*q-1)*u.*W(:,q) - (q-1)*W(:,q-1))/q;
    end
    W = (sc.a0*ones(1, n)).*W;
else
    step = 1;
    if strcmp(kind, 'half'), step = 0.5; end
    ramp = step*((1:n) - (n+1)/2);
    W = (sc.a0*ones(1, n)).*exp(1j*2*pi*sc.mb*ramp/M)/sqrt(M);
end
end

function [F1, Fb] = loc_full(sc)
% Full-array bound, W = I: carrier alone, and the band. Kept once computed.
persistent KEYS VALS
if isempty(KEYS), KEYS = {}; VALS = zeros(0, 2); end
key = sprintf('%d|%.17g|%.17g|%.17g|%.17g', sc.G.M, sc.theta, sc.r, sc.N0, sc.alpha(1));
j = find(strcmp(KEYS, key), 1);
if isempty(j)
    KEYS{end+1} = key;
    VALS(end+1,:) = [loc_new(sc, 1, eye(sc.G.M)), loc_new(sc, sc.alpha, eye(sc.G.M))];
    j = numel(KEYS);
end
F1 = VALS(j,1);
Fb = VALS(j,2);
end


% =========================================================================
%  GATES
% =========================================================================
function G = loc_all_gates(P, PLAN, LIM, is_smoke, G)
plants = false;
if is_smoke, plants = [false, true]; end
for pl = plants
    G = loc_gate(G, 'G-PATH',  'called files', loc_stat_path(pl),        0,           1, pl);
    G = loc_gate(G, 'G-CONST', 'constants',    loc_stat_const(P, pl),    0,           1, pl);
    G = loc_gate(G, 'G-SEED',  'all seeds',    loc_stat_seed(PLAN, pl),  0,           1, pl);
    G = loc_gate(G, 'G-HAND',  'M=3 n=2',      loc_stat_hand(pl, is_smoke && ~pl), LIM.hand, 1, pl);
    G = loc_gate(G, 'G-EQ',    '5 scenes',     loc_stat_eq(P, pl),       LIM.eq_dB,   1, pl);
    G = loc_gate(G, 'G-SQ',    'n = M',        loc_stat_sq(P, pl),       LIM.sq_dB,   1, pl);
    [s1, s2] = loc_stat_a5(P, pl);
    G = loc_gate(G, 'G-A5',    'R2, 50 draws', s1,                       LIM.a5_dB,   1, pl);
    G = loc_gate(G, 'G-A5V',   'R2, 50 draws', s2,                       LIM.a5_rel,  1, pl);
    G = loc_gate(G, 'G-SFI',   'W_k follows',  loc_stat_sfi(P, pl),      LIM.sfi_rel, 1, pl);
    G = loc_gate(G, 'G-CONDW', 'half a bin',   loc_stat_condw(P, pl),    LIM.cond_W,  1, pl);
end
end

function G = loc_gate(G, name, where, stat, thr, halting, is_plant)
% PASS when stat <= thr. NaN fails. A planted input must fail.
ok = (stat <= thr);
if is_plant
    if ok, v = 'FAIL'; else, v = 'PASS'; end
    fprintf('PLANT %-8s %-14s stat %.6e limit %.1e: planted error %s\n', name, where, stat, thr, ...
        loc_pick(ok, 'NOT CAUGHT', 'caught'));
    name = ['PLANT-' name];
else
    if ok, v = 'PASS'; else, v = 'FAIL'; end
    fprintf('GATE  %-8s %-14s stat %.6e limit %.1e: %s (%s)\n', name, where, stat, thr, v, ...
        loc_pick(halting == 1, 'halting', 'reported'));
end
G(end+1) = loc_gate_row(name, where, stat, thr, halting, is_plant, v);
end

function r = loc_gate_row(name, where, stat, thr, halting, is_plant, verdict)
r = struct('gate', name, 'where', where, 'stat', stat, 'limit', thr, ...
    'halting', double(halting), 'plant', double(is_plant), 'verdict', verdict);
end

function s = loc_pick(c, a, b)
if c, s = a; else, s = b; end
end

function bad = loc_stat_path(plant)
% Number of called files that are not found once, at their place.
F = {'wb_crb_compressed', 'src'; 'setup_production_P_v4', 'src'; ...
     'rgam_crb1path', fullfile('diagnostics','rgam'); ...
     'rgam_a5_draws', fullfile('diagnostics','rgam')};
if plant, F{1,1} = 'rgam_no_such_file'; end
bad = 0;
for i = 1:size(F, 1)
    w = which(F{i,1}, '-all');
    want = fullfile(pwd, F{i,2}, [F{i,1} '.m']);
    ok = (numel(w) == 1) && strcmpi(w{1}, want);
    if ~plant
        fprintf('  path: %s found %d time(s), expected at %s: %s\n', F{i,1}, numel(w), want, loc_pick(ok, 'yes', 'NO'));
    end
    bad = bad + ~ok;
end
end

function bad = loc_stat_const(P, plant)
% The primary configuration, as the manuscript states it.
if plant, P.M = 65; end
k_idx = (-8:7).';
bad = (P.M ~= 64) + (P.N ~= 64) + (P.N_RF ~= 8) + (P.K_s ~= 16) + (P.fc ~= 28e9) + ...
      (P.c0 ~= 3e8) + (P.B ~= 400e6) + (P.lambda_c ~= 3e8/28e9) + (P.d_ant ~= (3e8/28e9)/2) + ...
      any(P.alpha_k_vec(:) ~= 1 + k_idx*(25e6/28e9)) + (abs(0.125*P.r_RD - 2.6578125) > 1e-12);
end

function bad = loc_stat_seed(PLAN, plant)
% Repeats and out-of-range seeds over the cells, the gates and the smoke stage.
A = [loc_plan('RUN'), loc_plan('SMOKE')];
s = zeros(0, 1);
for i = 1:numel(A)
    if A(i).cell_id > 0
        s = [s; loc_seed(A(i).cell_id, (1:A(i).draws).')]; %#ok<AGROW>
    end
end
for id = 81:86
    s = [s; loc_seed(id, (1:10).')]; %#ok<AGROW>
end
if plant, s(end) = s(1); end
bad = (numel(s) - numel(unique(s))) + sum(s < 0 | s >= 2^32 | s ~= floor(s));
if ~plant
    fprintf('  seeds: %d in all, smallest %.0f, largest %.0f; this stage draws %d\n', ...
        numel(s), min(s), max(s), sum([PLAN([PLAN.cell_id] > 0).draws]));
end
end

function s = loc_stat_hand(plant, show)
% lambda_c = 1, d_ant = 1/2, M = 3, N = 1, p = N0 = 1, 60 deg, r = 3/8, so
% omega = kappa = pi/2; alpha = 1, 2; W = [1 1 1; 1 j -1].'. Exact values:
% hand_case.py of the specification's folder (rational arithmetic).
G  = struct('M', 3, 'N', 1, 'lambda_c', 1, 'd_ant', 0.5);
W  = [1, 1; 1, 1j; 1, -1];
J1 = [16, 5, 2, 1; 5, 4, -2, -1; 2, -2, 4, 2; 1, -1, 2, 10]/9;
J2 = [144, 0, 0, 0; 0, 16, 0, 0; 0, 0, 9, 3; 0, 0, 3, 17]/16;
al = [1; 2];
if plant, al = [1; 1]; end
[V1, i1] = rgam_crb1path(pi/3, 0.375, 1, 1, G, 1, W);
[~,  i2] = rgam_crb1path(pi/3, 0.375, 1, 1, G, al(2), W);
[VB, iB] = rgam_crb1path(pi/3, 0.375, 1, 1, G, al, W);
[VE, iE] = rgam_crb1path(pi/3, 0.375, 1, 1, G, 1, eye(3));
JE = [48, 0, 0, 0; 0, 16, 0, 0; 0, 0, 9, 3; 0, 0, 3, 33]/16;
s = max([max(abs(i1.J(:) - J1(:))), max(abs(i2.J(:) - J2(:))), max(abs(iB.J(:) - J1(:) - J2(:))), ...
    max(abs(iE.J(:) - JE(:))), abs(V1*pi^2/(75/16) - 1), abs(VB*pi^2/(41415/101984) - 1), ...
    abs(VE*pi^2/(31/48) - 1), abs(V1/2/VB/(15935/2761) - 1)]);
if show
    fprintf('  hand case, J at alpha = 1 (exact: [16 5 2 1; 5 4 -2 -1; 2 -2 4 2; 1 -1 2 10]/9):\n');
    fprintf('    %.15f %.15f %.15f %.15f\n', i1.J.');
    fprintf('  hand case, J at alpha = 2 (exact: diag blocks [9 0; 0 1] and [9 3; 3 17]/16):\n');
    fprintf('    %.15f %.15f %.15f %.15f\n', i2.J.');
    fprintf('  hand case: V carrier %.15e (exact 4.749430483234583e-01), V band %.15e (exact 4.114583484220485e-02)\n', V1, VB);
    fprintf('  hand case: Gamma %.12f dB (exact 7.612856611705)\n', 10*log10(V1/2/VB));
end
end

function s = loc_stat_eq(P, plant)
% New function against wb_crb_compressed: carrier bound, band bound, Gamma, in dB.
% Rows: M, n, angle [deg], bandwidth [Hz], r/r_RD, SNR [dB].
T = [ 64,  8, 40,  400e6, 0.125, 10; ...
     256,  4, 40,  400e6, 0.125, 10; ...
     256, 32, 40,  400e6, 0.125, 10; ...
      64,  3, 20, 1600e6, 0.050, 30; ...
      32, 16, 60,  800e6, 0.500,  0];
s = 0;
for i = 1:size(T, 1)
    sc = loc_scene(P, T(i,1), T(i,2), T(i,3), T(i,4), T(i,5), T(i,6));
    al = sc.alpha;
    if plant, al = al + 0.5*(al(2) - al(1)); end          % the centered grid
    si = 0;
    for q = 1:10
        W  = loc_draw(loc_seed(80 + i, q), T(i,1), T(i,2));
        d1 = 10*log10(loc_new(sc, ones(sc.K, 1), W)/loc_old(sc, ones(sc.K, 1), W));
        d2 = 10*log10(loc_new(sc, al, W)/loc_old(sc, sc.alpha, W));
        si = max([si, abs(d1), abs(d2), abs(d1 - d2)]);
    end
    if ~plant
        fprintf('  G-EQ scene %d: M=%d n=%d %g deg %g MHz r/r_RD %g SNR %g dB, 10 draws: largest %.3e dB\n', ...
            i, T(i,1), T(i,2), T(i,3), T(i,4)/1e6, T(i,5), T(i,6), si);
    end
    s = max(s, si);
end
end

function s = loc_stat_sq(P, plant)
% A square nonsingular combiner gives the full-array bound; Gamma is the reference.
n = 64;
if plant, n = 63; end
sc = loc_scene(P, 64, n, 40, 400e6, 0.125, 10);
[F1, Fb] = loc_full(sc);
W  = loc_draw(loc_seed(86, 1), 64, n);
[Vc, ic] = loc_new(sc, 1, W);
Vb = loc_new(sc, sc.alpha, W);
s  = max([abs(10*log10(Vc/F1)), abs(10*log10(Vb/Fb)), abs(10*log10(Vc/sc.K/Vb) - sc.ref_dB), ...
          abs(10*log10(F1/sc.K/Fb) - sc.ref_dB)]);
if ~plant, fprintf('  G-SQ: condition number of the square draw %.3e\n', ic.cond_W); end
end

function [s1, s2] = loc_stat_a5(P, plant)
% The first 50 logged draws of the primary cell of the run of 2026-09-28.
T  = rgam_a5_draws();
sc = loc_scene(P, 64, 8, 40, 400e6, 0.125, 10);
s1 = 0;
s2 = 0;
for i = 1:size(T, 1)
    W  = loc_draw(T(i,1) + double(plant), 64, 8);
    Vn = loc_new(sc, ones(sc.K, 1), W);
    Vb = loc_new(sc, sc.alpha, W);
    s1 = max(s1, abs(10*log10(Vn/Vb) - T(i,2)));
    s2 = max([s2, abs(Vn/T(i,3) - 1), abs(Vb/T(i,4) - 1)]);
end
end

function s = loc_stat_sfi(P, plant)
% With W_k = diag(a_k .* conj(a_0))*W the information of subcarrier k is
% S_k*J1*S_k, S_k = diag(alpha_k, alpha_k, 1, 1), J1 that of W at the carrier.
s = 0;
for M = [64, 256]
    sc = loc_scene(P, M, 8, 40, 400e6, 0.125, 10);
    for q = 2:4
        W = loc_draw(loc_seed(86, q + 3*(M == 256)), M, 8);
        [~, i1] = loc_new(sc, 1, W);
        [~, iK] = loc_new(sc, sc.alpha, loc_follow(sc, W, plant));
        JS = zeros(4, 4);
        for k = 1:sc.K
            Sk = diag([sc.alpha(k), sc.alpha(k), 1, 1]);
            JS = JS + Sk*i1.J*Sk;
        end
        d = sqrt(diag(JS));
        s = max(s, max(max(abs(iK.J - JS)./(d*d.'))));
    end
end
end

function s = loc_stat_condw(P, plant)
% The condition limit: 4 beams half a bin apart pass it, 32 do not.
n = 4;
if plant, n = 32; end
sc = loc_scene(P, 64, n, 40, 400e6, 0.125, 10);
s  = cond(loc_columns('half', sc));
end


% =========================================================================
%  ONE CELL
% =========================================================================
function [row, G] = loc_run_cell(c, P, LIM, fid, G)
tc = tic;
sc = loc_scene(P, c.M, c.n, c.theta_deg, c.B_hz, 0.125, 10);
[F1, Fb] = loc_full(sc);
if c.cell_id > 0
    fprintf(['cell %s: %s, M %d, n %d, angle %g deg, B %.17g Hz, K_s %d, N %d, r %.17g m, SNR %g dB, ' ...
        'seeds %.0f to %.0f\n'], c.name, c.kind, c.M, c.n, c.theta_deg, c.B_hz, sc.K, sc.G.N, sc.r, ...
        sc.SNR_dB, loc_seed(c.cell_id, 1), loc_seed(c.cell_id, c.draws));
end
X = zeros(c.draws, 9);
for i = 1:c.draws
    seed = 0;
    if strcmp(c.kind, 'random')
        seed = loc_seed(c.cell_id, i);
        W  = loc_draw(seed, c.M, c.n);
        Wb = W;
    elseif strcmp(c.kind, 'follow')
        seed = loc_seed(c.cell_id, i);
        W  = loc_draw(seed, c.M, c.n);
        Wb = loc_follow(sc, W, false);
    else
        W  = loc_columns(c.kind, sc);
        Wb = W;
    end
    [Vc, ic] = loc_new(sc, 1, W);
    [Vb, ib] = loc_new(sc, sc.alpha, Wb);
    X(i,:) = [i, seed, 10*log10(Vc/sc.K/Vb), Vc, Vb, 10*log10(Vc/F1), 10*log10(Vb/Fb), ...
              max(ic.cond_W, ib.cond_W), max(ic.cond_eq, ib.cond_eq)];
end
% The configuration of the cell is in the summary, under the same cell name.
pre = sprintf('%s,%s,%d,%s,', c.item, c.name, c.cell_id, c.kind);
fprintf(fid, [pre '%d,%.0f,%.17g,%.17g,%.17g,%.17g,%.17g,%.6g,%.6g\n'], X.');

if strcmp(c.kind, 'random')
    s = 0;
    for i = 1:min(10, c.draws)
        W  = loc_draw(X(i,2), c.M, c.n);
        g  = 10*log10(loc_old(sc, ones(sc.K, 1), W)/loc_old(sc, sc.alpha, W));
        s  = max(s, abs(g - X(i,3)));
    end
    G = loc_gate(G, 'G-EQ10', c.name, s, LIM.eq_dB, 0, false);
end
if c.cell_id > 0
    G = loc_gate(G, 'G-CND', c.name, max(X(:,9)), LIM.cond_eq, 0, false);
end

st = loc_stats(X(:,3), 10*log10(X(:,4)), LIM.z);
status = 'COMPUTED';
if c.cell_id == 0 && (max(X(:,8)) > LIM.cond_W || max(X(:,9)) > LIM.cond_eq)
    status = 'NOT_COMPUTED';
    st = loc_stats(NaN, NaN, LIM.z);
    X(:,3:7) = NaN;
end
row = struct('item', c.item, 'cell', c.name, 'cell_id', c.cell_id, 'kind', c.kind, 'M', c.M, ...
    'N_RF', c.n, 'theta_deg', c.theta_deg, 'B_hz', c.B_hz, 'K_s', sc.K, 'r_m', sc.r, ...
    'SNR_dB', sc.SNR_dB, 'status', status, 'draws', c.draws, 'Gamma_ref_dB', sc.ref_dB, ...
    'floor_dB', sc.floor_dB, 'mean_dB', st.mean, 'se_mean_dB', st.se_mean, 'median_dB', st.median, ...
    'median_lo', st.median_ci(1), 'median_hi', st.median_ci(2), 'sd_dB', st.sd, 'se_sd_dB', st.se_sd, ...
    'q025_dB', st.q025, 'q025_lo', st.q025_ci(1), 'q025_hi', st.q025_ci(2), 'q975_dB', st.q975, ...
    'q975_lo', st.q975_ci(1), 'q975_hi', st.q975_ci(2), 'frac_pos', st.fpos, 'frac_lo', st.fpos_ci(1), ...
    'frac_hi', st.fpos_ci(2), 'corr', st.corr, 'se_corr', st.se_corr, ...
    'floor_z', (st.mean - sc.floor_dB)/st.se_mean, 'maxdev_ref_dB', max(abs(X(:,3) - sc.ref_dB)), ...
    'Lc_dB', mean(X(:,6)), 'Lb_dB', mean(X(:,7)), 'cond_W_max', max(X(:,8)), 'cond_eq_max', max(X(:,9)), ...
    'elapsed_s', toc(tc));
if c.cell_id == 0
    fprintf('%-26s %-12s Gamma %.8f dB | Lc %.8f | Lb %.8f | cond W %.3e | cond J %.3e\n', ...
        c.name, status, X(1,3), row.Lc_dB, row.Lb_dB, row.cond_W_max, row.cond_eq_max);
else
    fprintf(['%-8s draws %d | mean %.5f (se %.5f, lower limit %.5f) | median %.5f | SD %.5f (se %.5f) | ' ...
        '2.5%% %.4f 97.5%% %.4f | >0 %.4f | corr %.4f (se %.4f) | max dev from reference %.3e | %.1f s\n'], ...
        c.name, c.draws, st.mean, st.se_mean, sc.floor_dB, st.median, st.sd, st.se_sd, st.q025, st.q975, ...
        st.fpos, st.corr, st.se_corr, row.maxdev_ref_dB, row.elapsed_s);
end
end


% =========================================================================
%  STATISTICS
% =========================================================================
function st = loc_stats(g, lc, z)
% g: Gamma in dB. lc: bound at the carrier in dB. Standard errors to first
% order: SD from the fourth moment, correlation from its influence function.
n  = numel(g);
m  = mean(g);
d  = g - m;
m2 = mean(d.^2);
m4 = mean(d.^4);
st = struct();
st.mean    = m;
st.sd      = sqrt(sum(d.^2)/max(n - 1, 1));
st.se_mean = st.sd/sqrt(n);
st.se_sd   = sqrt(max(m4 - m2^2, 0)/n)/(2*st.sd);
x = sort(g);
[st.median, st.median_ci] = loc_quantile(x, 0.5,   z);
[st.q025,   st.q025_ci]   = loc_quantile(x, 0.025, z);
[st.q975,   st.q975_ci]   = loc_quantile(x, 0.975, z);
f = mean(g > 0);
if any(isnan(g)), f = NaN; end
st.fpos = f;
h = z*sqrt(f*(1 - f)/n + z^2/(4*n^2));
st.fpos_ci = [f + z^2/(2*n) - h, f + z^2/(2*n) + h]/(1 + z^2/n);
e  = lc - mean(lc);
zg = d/sqrt(m2);
zl = e/sqrt(mean(e.^2));
st.corr = mean(zg.*zl);
psi = zg.*zl - st.corr/2*(zg.^2 + zl.^2);
st.se_corr = sqrt(mean((psi - mean(psi)).^2)/n);
end

function [q, ci] = loc_quantile(x, prob, z)
% x sorted. Point: linear interpolation at position n*prob + 1/2.
% Interval: order statistics with normal-approximation ranks.
n   = numel(x);
pos = min(max(n*prob + 0.5, 1), n);
k   = floor(pos);
q   = x(k) + (pos - k)*(x(min(k + 1, n)) - x(k));
s   = z*sqrt(n*prob*(1 - prob));
lo  = max(floor(n*prob - s), 1);
hi  = min(ceil(n*prob + s) + 1, n);
ci  = [x(lo), x(hi)];
end

function F = loc_fit(S, LIM)
% Least-squares slope of ln SD on ln n over the ladder.
x  = log([S.N_RF].');
y  = log([S.sd_dB].');
w  = (x - mean(x))/sum((x - mean(x)).^2);
b  = sum(w.*y);
se = sqrt(sum((w.*[S.se_sd_dB].'./[S.sd_dB].').^2));
F  = struct('item', 'L1', 'quantity', 'slope', 'cells', numel(S), 'value', b, 'se', se, ...
    'lo', b - LIM.z*se, 'hi', b + LIM.z*se);
fprintf('slope of ln SD on ln n over %d cells: %.5f (se %.5f)\n', numel(S), b, se);
end


% =========================================================================
%  FILES
% =========================================================================
function loc_write(name, S)
% One header line from the field names, one line per element.
f = fieldnames(S);
fid = fopen(name, 'w');
assert(fid > 0, 'rgam_run: cannot open %s.', name);
fprintf(fid, '%s\n', strjoin(f.', ','));
for i = 1:numel(S)
    for j = 1:numel(f)
        v = S(i).(f{j});
        if j > 1, fprintf(fid, ','); end
        if ischar(v), fprintf(fid, '%s', strrep(v, ',', ';')); else, fprintf(fid, '%.17g', v); end
    end
    fprintf(fid, '\n');
end
fclose(fid);
end

function n = loc_count_rows(name)
txt = fileread(name);
n = sum(txt == newline) - 1;
end

function loc_close(fid)
if any(fopen('all') == fid), fclose(fid); end
end
