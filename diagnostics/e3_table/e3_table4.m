function verdict = e3_table4(run_dir, out_dir)
%E3_TABLE4  Full correlation table, error correlation and gap intervals
%  of the two-path bound, from the stored files of run E3.
%
%  New file; no existing file is changed. It reads stored results only and
%  runs no simulation. Origin: paperC-lab, session TXT2 of 2026-12-28 (draft)
%  and run sheet T4RUN. Never parsed or run by its writer (rule N6).
%
%  verdict = e3_table4(run_dir, out_dir)
%    run_dir  folder with the three CSV files of run E3 (read only)
%    out_dir  an existing folder for the new table; an existing file is
%             never overwritten
%
%  It computes no bound. It reads per-draw and per-point values, checks the
%  files' SHA-256, recomputes the stored medians, counts and curve values
%  from the draws as a check, and then forms
%    1. the full table: 52 points, four medians with counts, the reading,
%       and the median magnitude of the error correlation of each path;
%    2. the largest difference, over the 52 points
%       and both paths, between that median and the median of the eliminated
%       value of the same path;
%    3. the two gaps between 8 and 32 chains at 10 dB, with 95 percent
%       percentile bootstrap intervals over whole draws: one resample takes
%       the same draws at both numbers of chains, because draw q has the
%       same seed at both and its combiner with 8 chains is the first 8
%       columns of the one with 32.
%  Error correlation of path l in one draw: C = inv(J) of the full 7 x 7
%  information matrix, |C(l,2+l)| / sqrt(C(l,l) C(2+l,2+l)); parameters in
%  the order omega1, omega2, kappa1, kappa2, p1, p2, N0.
%  Base product only. Random numbers: rng(20261228,'twister').

F.perdraw  = 'wb_crb_d2_e3_perdraw_20261016_101741.csv';
F.perpoint = 'wb_crb_d2_e3_perpoint_20261016_101741.csv';
F.fimdump  = 'wb_crb_d2_e3_fimdump_20261016_101741.csv';
H.perdraw  = '5ccfb72352b91687b4893d91bb3f1e3ab545e23f7a18e8dd6b9e965dc456a971';
H.perpoint = '235660e92d416d8b0c56bb60837bc88baf21bf83964097ef64fa989cc589a55d';
H.fimdump  = 'e55311dc9138e6004bec95835bc8e6d01c4a5c6fa8efbba1ef6490fd6b8b7967';
N_BOOT  = 10000;            % resamples, fixed here before the run
SEED    = 20261228;
ND      = 50;               % draws of each point
NR      = [8 16 32 64];
SNR     = -5:2.5:25;
SNR_GAP = 10;
ok = false(1, 0);
note = {};

% ---- 1. files and hashes -------------------------------------------------
fn = fieldnames(F);
for i = 1:numel(fn)
    f = fullfile(run_dir, F.(fn{i}));
    assert(exist(f, 'file') == 2, 'e3_table4: missing file %s', f);
    [ok, note] = loc_chk(ok, note, strcmpi(loc_sha256(f), H.(fn{i})), ...
        ['SHA-256 of ' F.(fn{i})]);
end
assert(all(ok), 'e3_table4: a hash differs; stop');
assert(exist(out_dir, 'dir') == 7, 'e3_table4: no folder %s', out_dir);
f_out = fullfile(out_dir, 'e3_two_path_correlation_full.csv');
assert(exist(f_out, 'file') ~= 2, 'e3_table4: %s exists', f_out);

% A column is found by its place in the header line, not by its name in the
% table: some names have more than 63 characters and may be cut on reading.
[D, hD] = loc_read(fullfile(run_dir, F.perdraw));
[P, hP] = loc_read(fullfile(run_dir, F.perpoint));
[J, hJ] = loc_read(fullfile(run_dir, F.fimdump));
np = numel(NR)*numel(SNR);
[ok, note] = loc_chk(ok, note, height(D) == np*ND && height(P) == np && ...
    height(J) == np*ND*28, 'number of rows of the three files');
[ok, note] = loc_chk(ok, note, width(D) == numel(hD) && width(P) == numel(hP) && ...
    width(J) == numel(hJ), 'number of columns of the three files');
d = struct('point', loc_col(D, hD, 'point_id'), 'nrf', loc_col(D, hD, 'N_RF'), ...
    'snr', loc_col(D, hD, 'snr_dB'), 'draw', loc_col(D, hD, 'draw_index'), ...
    'seed', loc_col(D, hD, 'seed'));
p = struct('point', loc_col(P, hP, 'point_id'), 'nrf', loc_col(P, hP, 'N_RF'), ...
    'snr', loc_col(P, hP, 'snr_dB'));
j = struct('point', loc_col(J, hJ, 'point_id'), 'draw', loc_col(J, hJ, 'draw_index'), ...
    'row', loc_col(J, hJ, 'row'), 'col', loc_col(J, hJ, 'col'));

% ---- 2. columns ----------------------------------------------------------
cmp = {'CJ7full_FIM.entry_omega1_kappa1_abs', ...
       'CJ7full_FIM.entry_omega2_kappa2_abs', ...
       'CJe4_nuisance_eliminated.entry_omega1_kappa1_abs', ...
       'CJe4_nuisance_eliminated.entry_omega2_kappa2_abs'};
val = zeros(np*ND, 4);
med0 = zeros(np, 4);
cnt0 = zeros(np, 4);
for c = 1:4
    val(:,c)  = loc_col(D, hD, [cmp{c} '.abs_of_signed.dimless']);
    med0(:,c) = loc_col(P, hP, [cmp{c} '.median_over_draws.dimless']);
    cnt0(:,c) = loc_col(P, hP, [cmp{c} '.draws_in_region_of_median.count']);
end
tail = 'full_Jacobian_equilibrated_exact_inverse_info_raw_eq.m2';
vr = [loc_col(D, hD, ['range_variance_bound_path1.' tail]), ...
      loc_col(D, hD, ['range_variance_bound_path2.' tail])];
tail = ['sqrt_of_mean_over_draws_of_per_draw_variance_bound_' ...
        'full_Jacobian_equilibrated.m'];
cur0 = [loc_col(P, hP, ['range_aggregate_path1.' tail]), ...
        loc_col(P, hP, ['range_aggregate_path2.' tail])];
rd = cellstr(loc_col(P, hP, 'reading_R1_R2_R3_RU_RS.C4_SPEC_b5.text'));
Jval = loc_col(J, hJ, ['J_WB_entry.upper_triangle_column_major.' ...
    'raw_FIM_omega_kappa_p_N0.dimension_of_the_FIM']);
[ok, note] = loc_chk(ok, note, all(loc_col(D, hD, 'validity_flag_E3G1_1_valid') == 1), ...
    'all draws valid');

% ---- 3. each point: medians, counts, curve values, error correlation -----
med = zeros(np, 4);
cnt = zeros(np, 4);
cur = zeros(np, 2);
err = zeros(np, 2);
seeds_ok = true;
sym_ok = true;
for ip = 1:np
    q = find(d.point == p.point(ip));
    [~, o] = sort(d.draw(q));
    q = q(o);
    seeds_ok = seeds_ok && numel(q) == ND && ...
        isequal(d.draw(q), (1:ND).') && ...
        isequal(d.seed(q), (0:ND-1).') && ...
        all(d.nrf(q) == p.nrf(ip)) && all(d.snr(q) == p.snr(ip));
    for c = 1:4
        x = val(q,c);
        med(ip,c) = median(x);
        cnt(ip,c) = sum(loc_region(x) == loc_region(med(ip,c)));
    end
    cur(ip,:) = sqrt(mean(vr(q,:), 1));
    ec = zeros(ND, 2);
    for iq = 1:ND
        s = find(j.point == p.point(ip) & j.draw == iq);
        A = zeros(7);
        sym_ok = sym_ok && numel(s) == 28;
        for k = s.'
            A(j.row(k), j.col(k)) = Jval(k);
            A(j.col(k), j.row(k)) = Jval(k);
        end
        t = 1./sqrt(diag(A));
        C = (diag(t)*A*diag(t)) \ eye(7);    % scaling leaves a correlation as it is
        for l = 1:2
            ec(iq,l) = abs(C(l,2+l))/sqrt(C(l,l)*C(2+l,2+l));
        end
    end
    err(ip,:) = median(ec, 1);
end
[ok, note] = loc_chk(ok, note, seeds_ok, 'draws 1 to 50 with seeds 0 to 49 at every point');
[ok, note] = loc_chk(ok, note, sym_ok, '28 entries for every information matrix');
[ok, note] = loc_chk(ok, note, max(abs(med(:) - med0(:))) < 1e-12, 'medians equal the stored ones');
[ok, note] = loc_chk(ok, note, isequal(cnt, cnt0), 'counts equal the stored ones');
[ok, note] = loc_chk(ok, note, max(abs(cur(:)./cur0(:) - 1)) < 1e-12, 'curve values equal the stored ones');
[ok, note] = loc_chk(ok, note, all(err(:) >= 0 & err(:) <= 1), 'error correlations lie in 0 to 1');

err_max = max(max(abs(err - med(:,3:4))));   % against the eliminated value of the same path

% ---- 4. gaps with intervals ----------------------------------------------
rng(SEED, 'twister');
idx = randi(ND, ND, N_BOOT);                 % the same draws for both N_RF and both paths
gap = zeros(1, 2);
ci  = zeros(2, 2);
for l = 1:2
    v8  = loc_draws(d, vr(:,l), 8, SNR_GAP);
    v32 = loc_draws(d, vr(:,l), 32, SNR_GAP);
    gap(l) = 10*log10(mean(v8)/mean(v32));   % = 20 log10 of the ratio of the two curves
    b = sort(10*log10(mean(v8(idx), 1)./mean(v32(idx), 1)));
    ci(l,:) = b([ceil(0.025*N_BOOT), ceil(0.975*N_BOOT)]);
end
[ok, note] = loc_chk(ok, note, strcmp(sprintf('%.2f %.2f', gap), '8.39 7.45'), ...
    'gaps equal the printed 8.39 and 7.45 dB');
[ok, note] = loc_chk(ok, note, all(ci(:,1).' < gap & gap < ci(:,2).'), 'gaps lie in their intervals');

% ---- 5. output -----------------------------------------------------------
fid = fopen(f_out, 'w');
assert(fid > 0, 'e3_table4: cannot write %s', f_out);
fprintf(fid, ['N_RF,SNR_dB,full_path1_median,full_path1_count,full_path2_median,' ...
    'full_path2_count,eliminated_path1_median,eliminated_path1_count,' ...
    'eliminated_path2_median,eliminated_path2_count,reading,' ...
    'error_correlation_path1_median,error_correlation_path2_median\n']);
for ip = 1:np
    fprintf(fid, '%d,%g', p.nrf(ip), p.snr(ip));
    for c = 1:4
        fprintf(fid, ',%.6g,%d', med(ip,c), cnt(ip,c));
    end
    fprintf(fid, ',%s,%.6g,%.6g\n', rd{ip}, err(ip,1), err(ip,2));
end
fclose(fid);
fprintf('TABLE %d points written to %s\n', np, f_out);
for n = NR
    ip = find(p.nrf == n & p.snr == SNR_GAP);
    fprintf('ERR N_RF %d, 10 dB: path 1 %.3f, path 2 %.3f (%.6g, %.6g)\n', ...
        n, err(ip,1), err(ip,2), err(ip,1), err(ip,2));
end
u = 10^(floor(log10(err_max)) - 1);          % two digits, rounded up, since the text says "at most"
fprintf('ERRMAX largest difference from the eliminated medians, 52 points, both paths: %.2g (%.6g)\n', ...
    ceil(err_max/u)*u, err_max);
for l = 1:2
    fprintf('GAP path %d: %.2f dB, 95 percent interval %.2f to %.2f dB (%d resamples, seed %d)\n', ...
        l, gap(l), ci(l,1), ci(l,2), N_BOOT, SEED);
end
for i = 1:numel(ok)
    fprintf('CHECK %2d %s %s\n', i, loc_pf(ok(i)), note{i});
end
verdict = all(ok);
fprintf('E3-TABLE4 VERDICT: %s (%d of %d checks)\n', loc_pf(verdict), sum(ok), numel(ok));
end

% -------------------------------------------------------------------------
function [ok, note] = loc_chk(ok, note, value, text)
ok(end+1) = logical(value);
note{end+1} = text;
end

function s = loc_pf(x)
if x
    s = 'PASS';
else
    s = 'FAIL';
end
end

function r = loc_region(x)
% 1 below 0.1, 2 from 0.1 to 0.3, 3 above 0.3
r = 1 + (x >= 0.1) + (x > 0.3);
end

function [T, h] = loc_read(f)
% a CSV file as a table, and the names of its header line
fid = fopen(f, 'r');
h = strsplit(strtrim(fgetl(fid)), ',');
fclose(fid);
T = readtable(f, 'Delimiter', ',', 'ReadVariableNames', true, 'VariableNamingRule', 'preserve');
end

function x = loc_col(T, h, name)
k = find(strcmp(h, name));
assert(numel(k) == 1, 'e3_table4: column %s found %d times', name, numel(k));
x = T{:, k};
end

function v = loc_draws(d, col, n, snr)
% the 50 draws of one point, in the order of the draw index
q = find(d.nrf == n & d.snr == snr);
[~, o] = sort(d.draw(q));
v = col(q(o));
v = v(:);
end

function h = loc_sha256(f)
% SHA-256 of a file: Java if there is one, else the tool of the operating system
try
    fid = fopen(f, 'r');
    b = fread(fid, Inf, '*uint8');
    fclose(fid);
    m = java.security.MessageDigest.getInstance('SHA-256');
    m.update(b);
    h = lower(reshape(dec2hex(typecast(m.digest(), 'uint8'), 2).', 1, []));
catch
    [st, out] = system(['certutil -hashfile "' f '" SHA256']);
    assert(st == 0, 'e3_table4: no way to hash %s', f);
    h = lower(regexprep(regexp(out, '[0-9a-fA-F ]{64,}', 'match', 'once'), '\s', ''));
end
end
