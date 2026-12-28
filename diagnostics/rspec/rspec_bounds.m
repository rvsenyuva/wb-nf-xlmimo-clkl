function [ok, failed] = rspec_bounds(P, snr_vec, base, n_mc, stage_csv, ref_csv, out_csv, plant)
%RSPEC_BOUNDS  Both bounds of every trial of one block of scenes (task RSPEC).
%
%  [ok, failed] = rspec_bounds(P, snr_vec, base, n_mc, stage_csv, ref_csv, out_csv, plant)
%
%  The per-trial part of new4_bounds.m for any block of scenes. That function
%  holds the input paths and the gates of the block of the paper, so it cannot
%  be called for new scenes. Its functions loc_recon, loc_bound_call and
%  loc_checked_call stand below, copied line for line by script; the file
%  written here has its 13 columns, its order of rows and its number format.
%
%  P          parameter struct of the campaign (400 MHz, 16 tones, box set)
%  snr_vec    SNR values [dB]; power 1, N0 = 10^(-SNR/10)
%  base, n_mc block of scenes: mc_seed = base + (1:n_mc)
%  stage_csv  stage file of the SNR sweep of the same block
%  ref_csv    a per-trial file of new4_bounds.m, or '' for a block without one
%  out_csv    file to write
%  plant      '' for the real call. 'SCENE', 'VALID', 'COND' or 'REF': one value
%             is changed just before the gate of that name, which must read FAIL
%
%  One verdict line per gate; ok is true if none of them reads FAIL, and failed
%  holds the names of those that do:
%    RB-SCENE  scenes rebuilt from the seeds against the stage file, %.10g
%    RB-VALID  every variance bound finite and positive, every call returned
%    RB-COND   conditioning below the threshold of new4_bounds.m
%    RB-REF    every row equal, as text, to the row of ref_csv with its seed
%              and SNR (only with a ref_csv)
%  Nothing is written if RB-SCENE or RB-VALID fails. No bound is compared with
%  an error here. No toolbox. Not run by the session that wrote it (N6).

COND_MAX = 4.5e9;                                 % new4_bounds.m, COND_MAX
assert(any(strcmp(plant, {'', 'SCENE', 'VALID', 'COND', 'REF'})), ...
    'rspec_bounds: unknown plant %s.', plant);
failed   = {};
snr_vec  = reshape(snr_vec, 1, []);
S        = numel(snr_vec);
seeds    = base + (1:n_mc).';

% ---- the scenes of the block ----------------------------------------------
th_i = nan(n_mc, 1);
r_i  = nan(n_mc, 1);
Wc   = cell(n_mc, 1);
for i = 1:n_mc
    [th_i(i), r_i(i), Wc{i}] = loc_recon(seeds(i), P);
end
r_cmp = r_i;
if strcmp(plant, 'SCENE')
    r_cmp(1) = r_cmp(1) + 1e-6;
end
[names, T] = read_text(stage_csv);
n_bad = NaN;
if size(T, 1) == n_mc * S
    got   = str2double(T(:, [column(names, 'SNR_dB'), column(names, 'mc_seed'), ...
                             column(names, 'theta_true_deg'), column(names, 'r_true_m')]));
    n_bad = 0;
    for s = 1:S
        for i = 1:n_mc
            j    = (s - 1) * n_mc + i;
            same = got(j, 1) == snr_vec(s) && got(j, 2) == seeds(i) ...
                && strcmp(sprintf('%.10g', got(j, 3)), sprintf('%.10g', th_i(i) * 180 / pi)) ...
                && strcmp(sprintf('%.10g', got(j, 4)), sprintf('%.10g', r_cmp(i)));
            n_bad = n_bad + double(~same);
        end
    end
end
failed = verdict(failed, plant, 'SCENE', sprintf(['seed base %d; rows of the stage file %d, ' ...
    'expected %d; rows whose SNR, seed or scene differs %g'], base, size(T, 1), n_mc * S, ...
    n_bad), n_bad == 0);
ok = isempty(failed);
if ~ok
    return
end

% ---- two calls per trial and SNR: full array, trial-matched ----------------
V     = nan(n_mc * S, 6);
n_inv = 0;
for s = 1:S
    N0 = 10^(-snr_vec(s) / 10);
    for i = 1:n_mc
        R_fa = loc_checked_call(th_i(i), r_i(i), N0, P, {eye(P.M)});
        R_tm = loc_checked_call(th_i(i), r_i(i), N0, P, Wc(i));
        V((s - 1) * n_mc + i, :) = [R_fa.vr, R_fa.vth, R_fa.cnd, R_tm.vr, R_tm.vth, R_tm.cnd];
        n_inv = n_inv + double(~isempty(R_fa.kind)) + double(~isempty(R_tm.kind));
    end
end
if strcmp(plant, 'VALID')
    R_fa  = loc_checked_call(NaN, r_i(1), 1, P, {eye(P.M)});    % an angle that is no number
    n_inv = n_inv + double(~isempty(R_fa.kind));
end
failed = verdict(failed, plant, 'VALID', sprintf(['seed base %d; calls %d, calls without a ' ...
    'valid bound %d'], base, 2 * n_mc * S, n_inv), n_inv == 0);
ok = isempty(failed);
if ~ok
    return
end
cnd = V(:, [3, 6]);
if strcmp(plant, 'COND')
    cnd(1) = 2 * COND_MAX;
end
n_over = sum(cnd(:) > COND_MAX);
failed = verdict(failed, plant, 'COND', sprintf(['seed base %d; calls %d, condition numbers ' ...
    'above %g: %d'], base, 2 * n_mc * S, COND_MAX, n_over), n_over == 0);

% ---- the per-trial file ----------------------------------------------------
eq  = 'equilibrated_info_raw_eq';
cd  = 'cond_Jn_equilibrated.loc_inv_equilibrated_matlab_cond_info_raw_cond_eq_all.dimless';
hdr = {'trial_index', 'mc_seed_base', 'mc_seed', 'theta_deg_reconstructed', ...
    'r_m_reconstructed', 'snr_dB_text', 'snr_dB', ...
    ['full_array.range_variance_bound_full_Jacobian_', eq, '.m2'], ...
    ['full_array.angle_variance_bound_theta_form_', eq, '.deg2'], ['full_array.', cd], ...
    ['trial_matched.range_variance_bound_full_Jacobian_', eq, '.m2'], ...
    ['trial_matched.angle_variance_bound_theta_form_', eq, '.deg2'], ['trial_matched.', cd]};
fid = fopen(out_csv, 'w');
assert(fid ~= -1, 'rspec_bounds: cannot open %s.', out_csv);
fprintf(fid, '%s\n', strjoin(hdr, ','));
for s = 1:S
    for i = 1:n_mc
        fprintf(fid, '%d,%d,%d,%.17g,%.17g,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n', ...
            i, base, seeds(i), th_i(i) * 180 / pi, r_i(i), sprintf('%.6g', snr_vec(s)), ...
            snr_vec(s), V((s - 1) * n_mc + i, :));
    end
end
fclose(fid);

% ---- against the file of record --------------------------------------------
if ~isempty(ref_csv)
    [n_1, T_1] = read_text(out_csv);
    [n_2, T_2] = read_text(ref_csv);
    [hit, pos] = ismember(strcat(T_1(:, 6), '|', T_1(:, 3)), strcat(T_2(:, 6), '|', T_2(:, 3)));
    n_dif      = NaN;
    if isequal(n_1, n_2) && all(hit)
        T_2 = T_2(pos, :);
        if strcmp(plant, 'REF')
            T_2{1, 8} = [T_2{1, 8}, '1'];
        end
        n_dif = sum(sum(~strcmp(T_1, T_2)));
    end
    failed = verdict(failed, plant, 'REF', sprintf(['seed base %d; rows %d, rows without a ' ...
        'partner in the file of record %d; cells compared as text %d, cells that differ %g'], ...
        base, size(T_1, 1), sum(~hit), numel(T_1), n_dif), n_dif == 0);
end
ok = isempty(failed);
end  % rspec_bounds


function failed = verdict(failed, plant, name, txt, cond)
%VERDICT  One verdict line; a gate that reads FAIL is added to failed.
word = 'PASS';
if ~isequal(cond, true)
    word          = 'FAIL';
    failed{end+1} = name;
end
head = '';
if strcmp(plant, name)
    head = 'PLANT, must read FAIL: ';
end
fprintf('%sRB-%s [%s]: %s\n', head, name, txt, word);
end


function j = column(names, name)
%COLUMN  Index of the one column with that name.
j = find(strcmp(names, name));
assert(numel(j) == 1, 'rspec_bounds: column %s does not stand exactly once in the header.', name);
end


function [names, T] = read_text(file)
%READ_TEXT  Header names (1 x c) and the fields (n x c), all as text.
txt   = strrep(fileread(file), char(13), '');
lines = regexp(txt, '\n', 'split');
lines = lines(~cellfun(@isempty, lines));
names = regexp(lines{1}, ',', 'split');
F     = regexp(lines(2:end), ',', 'split');
assert(all(cellfun(@numel, F) == numel(names)), ...
    'rspec_bounds: %s has rows with another number of fields than its header.', file);
T     = vertcat(F{:});
end


% =========================================================================
%  LOCAL FUNCTIONS COPIED LINE FOR LINE FROM src/new4_bounds.m (commit 8a6b437)
% =========================================================================

% COPIED from src/new4_bounds.m L495-507
function [th, r, W] = loc_recon(seed, Q)
% Trial geometry and combiner from mc_seed, in the generator's draw order:
% run_monte_carlo_paperC.m L429 -> wb_channel_gen_ofdm_nf.m L132-135, L151-152, L159-160
rng(seed, 'twister');
D     = (Q.M - 1) * Q.d_ant;
r_RD  = 2 * D^2 / Q.lambda_c;
r_min = Q.r_lo_fac * r_RD;
r_max = Q.r_hi_fac * r_RD;
th    = Q.theta_lo + (Q.theta_hi - Q.theta_lo) * rand(Q.d, 1);
r     = r_min      + (r_max - r_min)            * rand(Q.d, 1);
phi   = 2*pi * rand(Q.M, Q.N_RF);
W     = (1/sqrt(Q.M)) * exp(1j * phi);
end

% COPIED from src/new4_bounds.m L573-597
function [vr, vth, cnd] = loc_bound_call(theta, r, N0, P, Wl)
% W6; N4-I4; N4G-D1: one call through the D1 interface at the trial's geometry
% (theta in rad, r in m), p = 1, the combiner list Wl; the variances are formed
% from info.raw.eq (the equilibrated exact inverse) by the mapping of BoundSpec
% L313-318, as A4's loc_vars forms them. Nothing is taken from info.raw.pinv.
o = struct(); o.W_list = Wl; o.return_raw = true;
[~, ~, info] = wb_crb_compressed(theta, r, 1, N0, P, o);
% COPIED from diagnostics/t50_a4_bound.m@0ffe3d3a458d L65-66 of the code repository at 69a752cccbc5 (blob, CR removed) by copy_new4.pl
c1 = 2*pi*P.d_ant/P.lambda_c;                 % omega = c1*cos(theta)
c0 = pi*P.d_ant^2/P.lambda_c;                 % kappa = c0*sin^2(theta)/r
% COPIED from diagnostics/t50_a4_bound.m@0ffe3d3a458d L382-383 of the code repository at 69a752cccbc5 (blob, CR removed) by copy_new4.pl
kap  = c0 * sin(theta)^2 / r;
g    = [-2*r*cos(theta) / (c1*sin(theta)^2); -r/kap];   % d r / d(omega, kappa)
% COPIED from diagnostics/t50_a4_bound.m@0ffe3d3a458d L385 of the code repository at 69a752cccbc5 (blob, CR removed) by copy_new4.pl
dwdt = c1 * sin(theta);                                  % |d omega / d theta|
Coo = info.raw.eq.C_oo(1, 1);
Ckk = info.raw.eq.C_kk(1, 1);
Cok = info.raw.eq.C_ok(1, 1);
% COPIED from diagnostics/t50_a4_bound.m@0ffe3d3a458d L391-392 of the code repository at 69a752cccbc5 (blob, CR removed) by copy_new4.pl
    vr_f = g(1)^2*Coo + 2*g(1)*g(2)*Cok + g(2)^2*Ckk;    % full-Jacobian
    vt   = max(Coo, 0) / dwdt^2 * (180/pi)^2;            % L202, L209 convention
vr  = vr_f;
vth = vt;
cnd = info.raw.cond_eq_all(1);
end

% COPIED from src/new4_bounds.m L599-616
function R = loc_checked_call(theta, r, N0, P, Wl)
% W7; N4-G4: a call of loc_bound_call inside try/catch (the equilibrated inverse
% asserts a positive finite diagonal, CR [R102]); R.kind is empty for a valid
% call, else the kind of the first invalid value.
R.vr = NaN; R.vth = NaN; R.cnd = NaN; R.kind = ''; R.msg = '';
try
    [R.vr, R.vth, R.cnd] = loc_bound_call(theta, r, N0, P, Wl);
catch ME
    R.kind = 'call_error';
    R.msg  = ME.message;
    return
end
if ~(isreal(R.vr) && isfinite(R.vr)) || ~(isreal(R.vth) && isfinite(R.vth)) || ~(isreal(R.cnd) && isfinite(R.cnd))
    R.kind = 'nonfinite';
elseif R.vr <= 0 || R.vth <= 0
    R.kind = 'nonpositive';
end
end
