function ok = rspec_stats(sweep, stage_csvs, sweep_csvs, bound_csvs, u_lim, out_csv, nboot, boot_seed)
%RSPEC_STATS  Statistics of one sweep from its per-trial files (task RSPEC).
%
%  ok = rspec_stats(sweep, stage_csvs, sweep_csvs, bound_csvs, u_lim, out_csv, nboot, boot_seed)
%
%  sweep       label of the sweep, copied into the table ('a', 'b' or 'c')
%  stage_csvs  cell array, one stage file (mc_*_stages_*.csv) per block of
%              scenes; the first block is the one of the paper (base 1000)
%  sweep_csvs  the sweep files (mc_*_sweep_*.csv) of the same calls
%  bound_csvs  the files of rspec_bounds.m for the same blocks, or {}
%  u_lim       [P.u_min, P.u_max]: the driver returns a start's range inside them
%  out_csv     table to write; a second table of counts goes to the same name
%              with _counts before the extension, whose last rows (sweep value
%              NaN) hold the sums over the sweep points; with bound files, a third
%              table with _bound_scenes: scene quantiles of the per-trial bound
%  nboot       number of bootstrap resamples (even number, at least 200)
%  boot_seed   seed of the resampling
%
%  Rows of out_csv: every curve and every stage of the two chains, at every
%  sweep point, over two sets of scenes: 'all' (every block) and 'base<n>'
%  (the first block alone). An error is truth minus estimate. For each of
%  angle [deg] and range [m]: the RMSE, its 95 percent interval, the median and
%  the 95th percentile (nearest rank) of the absolute error, the largest
%  absolute error with its seed and its share of the sum of squares; for the
%  range the NMSE in dB as run_monte_carlo_paperC.m forms it.
%
%  The interval is the percentile interval of a bootstrap that draws SCENES
%  with replacement. The same draws serve every curve and every sweep point, so
%  the differences to the start of the chain (columns d_*) are paired, and so are
%  those of a curve to its value at the sweep point before (s_*) and at the
%  first sweep point (f_*).
%
%  A trial without an estimate of a curve is left out of that curve and counted
%  (n_scenes minus n_used). No trial is left out for the size of its error.
%
%  Rows of the bounds: the root of the mean, over the scenes, of the variance
%  bound of each scene, with the interval of that mean. No ratio of an RMSE to
%  a bound is formed here, and none may be formed from this table.
%
%  ok is true if the RMSE and NMSE recomputed per block equal the cells of the
%  sweep files to 6 digits. One verdict line. No toolbox. Not run by the
%  session that wrote it (N6).

n_blk = numel(stage_csvs);
assert(n_blk >= 1 && numel(sweep_csvs) == n_blk, ...
    'rspec_stats: one sweep file per stage file is needed.');
assert(isempty(bound_csvs) || numel(bound_csvs) == n_blk, ...
    'rspec_stats: one bound file per stage file, or none.');
assert(nboot >= 200 && mod(nboot, 2) == 0, 'rspec_stats: nboot must be even and at least 200.');

% ---- the per-trial values: rows x columns x blocks ------------------------
names = {};
D     = [];
for b = 1:n_blk
    [nm, V] = read_numbers(stage_csvs{b});
    if b == 1
        names = nm;
        D     = zeros(size(V, 1), size(V, 2), n_blk);
    end
    assert(isequal(nm, names) && size(V, 1) == size(D, 1), ...
        'rspec_stats: %s does not have the columns and rows of the first file.', stage_csvs{b});
    D(:, :, b) = V;
end
c_sw  = column(names, 'sweep_value');
n_mc  = sum(D(:, c_sw, 1) == D(1, c_sw, 1));
n_pt  = size(D, 1) / n_mc;
n_all = n_mc * n_blk;
assert(n_pt == round(n_pt), 'rspec_stats: the rows are not a whole number of sweep points.');
fld   = @(name, p) reshape(D((p - 1) * n_mc + (1:n_mc), column(names, name), :), n_all, 1);
two   = any(strcmp(names, 'music_theta_deg'));    % the second chain was run

% ---- scene sets and resamples ---------------------------------------------
set_name = {'all', sprintf('base%d', D(1, column(names, 'mc_seed_base'), 1))};
set_idx  = {(1:n_all).', (1:n_mc).'};
W        = cell(1, 2);
for q = 1:2
    rng(boot_seed + q - 1, 'twister');
    n_q  = numel(set_idx{q});
    W{q} = zeros(n_q, nboot);                     % how often a scene is drawn
    for ib = 1:nboot
        W{q}(:, ib) = accumarray(randi(n_q, n_q, 1), 1, [n_q, 1]);
    end
end

% ---- table of errors ------------------------------------------------------
fid = fopen(out_csv, 'w');
assert(fid ~= -1, 'rspec_stats: cannot open %s.', out_csv);
fprintf(fid, '%s\n', strjoin({'sweep', 'sweep_value', 'SNR_dB', 'B_hz', 'K_s', ...
    'curve', 'quantity', 'scenes', 'n_scenes', 'n_used', ...
    'theta_rms_deg', 'theta_lo', 'theta_hi', 'theta_median', 'theta_p95', ...
    'theta_max', 'theta_max_seed', 'theta_max_share', ...
    'r_rms_m', 'r_lo', 'r_hi', 'r_median', 'r_p95', 'r_max', 'r_max_seed', 'r_max_share', ...
    'nmse_r_dB', 'nmse_lo', 'nmse_hi', ...
    'reference', 'd_theta_rms', 'd_theta_lo', 'd_theta_hi', 'd_r_rms', 'd_r_lo', 'd_r_hi', ...
    's_theta_rms', 's_theta_lo', 's_theta_hi', 's_r_rms', 's_r_lo', 's_r_hi', ...
    'f_theta_rms', 'f_theta_lo', 'f_theta_hi', 'f_r_rms', 'f_r_lo', 'f_r_hi'}, ','));
first_p = cell(1, 2);                             % per scene set: the first sweep point
last_p  = cell(1, 2);                             % and the one before, for s_* and f_*
point   = zeros(n_pt, 4);
for p = 1:n_pt
    point(p, :) = [first_of(fld('sweep_value', p)), first_of(fld('SNR_dB', p)), ...
                   first_of(fld('B_hz', p)), first_of(fld('K_s', p))];
    seeds  = fld('mc_seed', p);
    r_true = fld('r_true_m', p);
    [lab, TH, R, ref] = curves_at(fld, p, two, u_lim);
    E         = cat(3, repmat(fld('theta_true_deg', p), 1, numel(lab)) - TH, ...
                       repmat(r_true, 1, numel(lab)) - R);        % scenes x curves x 2
    good      = all(isfinite(E), 3);
    E2        = E.^2;
    E2(repmat(~good, 1, 1, 2)) = 0;
    for q = 1:2
        ix  = set_idx{q};
        n_q = numel(ix);
        den = W{q}.' * double(good(ix, :));                       % resamples x curves
        Bth = sqrt((W{q}.' * E2(ix, :, 1)) ./ den);
        Br  = sqrt((W{q}.' * E2(ix, :, 2)) ./ den);
        Br2 = (W{q}.' * r_true(ix).^2) / n_q;
        Bn  = 10 * log10(Br.^2 ./ repmat(Br2, 1, numel(lab)));
        now_p = struct('th', zeros(1, numel(lab)), 'r', zeros(1, numel(lab)), ...
                       'Bth', Bth, 'Br', Br);
        for k = 1:numel(lab)
            now_p.th(k) = rms_of(E(ix, k, 1), good(ix, k));
            now_p.r(k)  = rms_of(E(ix, k, 2), good(ix, k));
        end
        for k = 1:numel(lab)
            t_v = nan(1, 12);
            if p > 1
                t_v = [change_of(now_p, last_p{q}, k), change_of(now_p, first_p{q}, k)];
            end
            s_th = error_stats(E(ix, k, 1), good(ix, k), seeds(ix));
            s_r  = error_stats(E(ix, k, 2), good(ix, k), seeds(ix));
            nmse = 10 * log10(s_r(1)^2 / mean(r_true(ix).^2));
            d_v  = nan(1, 6);
            d_n  = '-';
            if ref(k) > 0
                g0   = good(ix, ref(k));
                d_n  = lab{ref(k)};
                d_v  = [s_th(1) - rms_of(E(ix, ref(k), 1), g0), ...
                        interval95(Bth(:, k) - Bth(:, ref(k))), ...
                        s_r(1) - rms_of(E(ix, ref(k), 2), g0), ...
                        interval95(Br(:, k) - Br(:, ref(k)))];
            end
            fprintf(fid, '%s,%.17g,%.17g,%.17g,%.17g,%s,%s,%s,%d,%d', sweep, point(p, :), ...
                lab{k}, 'RMSE', set_name{q}, n_q, sum(good(ix, k)));
            fprintf(fid, ',%.17g', [s_th(1), interval95(Bth(:, k)), s_th(2:6), ...
                                    s_r(1),  interval95(Br(:, k)),  s_r(2:6), ...
                                    nmse, interval95(Bn(:, k))]);
            fprintf(fid, ',%s', d_n);
            fprintf(fid, ',%.17g', [d_v, t_v]);
            fprintf(fid, '\n');
        end
        if p == 1
            first_p{q} = now_p;
        end
        last_p{q} = now_p;
    end
end

% ---- the bounds, aggregated as new4_bounds.m aggregates them --------------
if ~isempty(bound_csvs)
    fam = {'full-array CRB', 'full_array'; 'trial-matched CRB', 'trial_matched'};
    for f = 1:2
        c_r  = [fam{f, 2}, '.range_variance_bound_full_Jacobian_equilibrated_info_raw_eq.m2'];
        c_th = [fam{f, 2}, '.angle_variance_bound_theta_form_equilibrated_info_raw_eq.deg2'];
        VB   = zeros(size(D, 1), 2, n_blk);
        for b = 1:n_blk
            [nm, V] = read_numbers(bound_csvs{b});
            assert(isequal(V(:, [column(nm, 'snr_dB'), column(nm, 'mc_seed')]), ...
                           D(:, [column(names, 'SNR_dB'), column(names, 'mc_seed')], b)), ...
                'rspec_stats: %s does not hold the trials of its stage file.', bound_csvs{b});
            VB(:, :, b) = V(:, [column(nm, c_th), column(nm, c_r)]);
        end
        if strcmp(fam{f, 2}, 'trial_matched')
            write_scene_quantiles(out_csv, reshape(VB(:, 2, :), n_mc, n_pt, n_blk), point(:, 2), set_idx);
        end
        for p = 1:n_pt
            v = [reshape(VB((p - 1) * n_mc + (1:n_mc), 1, :), n_all, 1), ...
                 reshape(VB((p - 1) * n_mc + (1:n_mc), 2, :), n_all, 1)];
            for q = 1:2
                ix = set_idx{q};
                Bb = sqrt((W{q}.' * v(ix, :)) / numel(ix));
                fprintf(fid, '%s,%.17g,%.17g,%.17g,%.17g,%s,%s,%s,%d,%d', sweep, point(p, :), ...
                    fam{f, 1}, 'root of the scene mean of the variance bound', set_name{q}, ...
                    numel(ix), numel(ix));
                fprintf(fid, ',%.17g', [sqrt(mean(v(ix, 1))), interval95(Bb(:, 1)), nan(1, 5), ...
                                        sqrt(mean(v(ix, 2))), interval95(Bb(:, 2)), nan(1, 5), ...
                                        nan(1, 3)]);
                fprintf(fid, ',%s', '-');
                fprintf(fid, ',%.17g', nan(1, 18));
                fprintf(fid, '\n');
            end
        end
    end
end
fclose(fid);

% ---- table of counts ------------------------------------------------------
[d_out, n_out, e_out] = fileparts(out_csv);
cnt_csv = fullfile(d_out, [n_out, '_counts', e_out]);
fid = fopen(cnt_csv, 'w');
assert(fid ~= -1, 'rspec_stats: cannot open %s.', cnt_csv);
pres = {'c1_'};
if two
    pres = {'c1_', 'c2_'};
end
first = true;
tot   = cell(2, numel(pres));                     % sums over the sweep points
for p = 1:n_pt
    for q = 1:2
        for i = 1:numel(pres)
            [c_name, c_val] = counts_of(fld, p, pres{i}, set_idx{q});
            if p == 1
                tot{q, i} = zeros(size(c_val));
            end
            tot{q, i} = tot{q, i} + c_val;
            if first
                fprintf(fid, '%s\n', strjoin([{'sweep', 'sweep_value', 'SNR_dB', 'B_hz', ...
                    'K_s', 'chain', 'scenes'}, c_name], ','));
                first = false;
            end
            fprintf(fid, '%s,%.17g,%.17g,%.17g,%.17g,%s,%s', sweep, point(p, :), ...
                pres{i}(1:2), set_name{q});
            fprintf(fid, ',%.17g', c_val);
            fprintf(fid, '\n');
        end
    end
end
no_sum = ismember(c_name, {'iterations_mean', 'iterations_median', 'runtime_mean_s'});
for q = 1:2
    for i = 1:numel(pres)
        tot{q, i}(no_sum) = NaN;
        fprintf(fid, '%s,NaN,NaN,NaN,NaN,%s,%s', sweep, pres{i}(1:2), set_name{q});
        fprintf(fid, ',%.17g', tot{q, i});
        fprintf(fid, '\n');
    end
end
fclose(fid);

% ---- the producer's own summary, recomputed --------------------------------
meth  = {'WB-BPD', 'B1_theta_deg', 'B1_r_m'; 'WB-P-SOMP', 'B2_theta_deg', 'B2_r_m'; ...
         'WB-CL-KL', 'c1_ret_theta_deg', 'c1_ret_r_m'; 'WB-DL-OMP', 'B5_theta_deg', 'B5_r_m'};
n_cmp = 0;
n_bad = 0;
for b = 1:n_blk
    [nt, T] = read_text(sweep_csvs{b});
    for m = 1:size(meth, 1)
        rows = find(strcmp(T(:, column(nt, 'method')), meth{m, 1}));
        assert(numel(rows) == n_pt, 'rspec_stats: %s has %d rows of %s, expected %d.', ...
            sweep_csvs{b}, numel(rows), meth{m, 1}, n_pt);
        for p = 1:n_pt
            jr   = (p - 1) * n_mc + (1:n_mc);
            r_t  = D(jr, column(names, 'r_true_m'), b);
            e_th = D(jr, column(names, 'theta_true_deg'), b) - D(jr, column(names, meth{m, 2}), b);
            e_r  = r_t - D(jr, column(names, meth{m, 3}), b);
            mine = [sqrt(mean(e_th.^2)), sqrt(mean(e_r.^2)), ...
                    10 * log10(mean(e_r.^2) / mean(r_t.^2))];
            file = str2double(T(rows(p), [column(nt, 'RMSE_theta_deg'), ...
                                          column(nt, 'RMSE_r_m'), column(nt, 'NMSE_r_dB')]));
            same  = abs(mine - file) <= 1e-5 * abs(file) | (isnan(mine) & isnan(file));
            n_cmp = n_cmp + numel(same);
            n_bad = n_bad + sum(~same);
        end
    end
end
ok   = (n_bad == 0) && (n_cmp > 0);
word = 'FAIL';
if ok
    word = 'PASS';
end
fprintf(['RSPEC-STATS sweep %s [%d blocks, %d points, %d trials a block; RMSE and NMSE per ' ...
    'block against the sweep files, relative 1e-5; written: %s and its table of counts] ' ...
    'cells compared %d, cells that differ %d: %s\n'], ...
    sweep, n_blk, n_pt, n_mc, out_csv, n_cmp, n_bad, word);
end  % rspec_stats


% =========================================================================
%  CURVES AND STAGES
% =========================================================================
function [lab, TH, R, ref] = curves_at(fld, p, two, u_lim)
%CURVES_AT  Estimates of every curve at sweep point p, scenes x curves. ref(k)
%  is the column of the curve that the differences of curve k refer to (0: none).
lab = {'WB-BPD', 'WB-P-SOMP', 'WB-DL-OMP', 'WB-CL-KL'};
TH  = [fld('B1_theta_deg', p), fld('B2_theta_deg', p), fld('B5_theta_deg', p), ...
       fld('c1_ret_theta_deg', p)];
R   = [fld('B1_r_m', p), fld('B2_r_m', p), fld('B5_r_m', p), fld('c1_ret_r_m', p)];
ref = [0, 0, 0, 1];
pres = {'c1_'};
if two
    lab  = [lab, {'comparator'}];
    TH   = [TH, fld('music_theta_deg', p)];
    R    = [R, fld('music_r_m', p)];
    ref  = [ref, 0];
    pres = {'c1_', 'c2_'};
end
for i = 1:numel(pres)
    [l_s, th_s, r_s] = stages_of(fld, p, pres{i}, u_lim);
    k0  = numel(lab) + 1;                         % the start of the chain
    ref = [ref, 0, k0 * ones(1, numel(l_s) - 1)]; %#ok<AGROW>
    lab = [lab, l_s];                             %#ok<AGROW>
    TH  = [TH, th_s];                             %#ok<AGROW>
    R   = [R, r_s];                               %#ok<AGROW>
end
end


function [lab, TH, R] = stages_of(fld, p, pre, u_lim)
%STAGES_OF  The stages of one chain; the start stands first.
g   = @(name) fld([pre, name], p);
th0 = g('start_theta_deg');
r0  = g('start_r_m');
rc  = 1 ./ min(u_lim(2), max(u_lim(1), 1 ./ r0));   % as B and C are returned
thS = g('scan_theta_deg');
rS  = g('scan_r_m');
[th_f, r_f] = choice(g('sel_free'),  th0, rc, thS, rS);
[th_b, r_b] = choice(g('sel_box'),   th0, rc, thS, rS);
[th_s, r_s] = choice(g('sel_start'), th0, rc, thS, rS);
% second reading of the form 'start': the angle of the first scan pass
sel_1        = 3 * ones(size(th0));
sel_1(g('L_B_p1') < g('L_C') & g('zero_power') == 0) = 2;
[th_1, r_1] = choice(sel_1, th0, rc, g('scan_p1_theta_deg'), rS);
lab = strcat(pre, {'start', 'main loop', 'scan pair', 'scan angle with start range', ...
    'choice free', 'choice box (iii-a)', 'choice start (iii-b)', ...
    'choice start with first-pass angle', 'loop-seeded scan pair', ...
    'loop-seeded scan angle with start range'});
TH  = [th0, g('loop_theta_deg'), thS, thS, th_f, th_b, th_s, th_1, ...
       g('lscan_theta_deg'), g('lscan_theta_deg')];
R   = [r0, g('loop_r_m'), rS, r0, r_f, r_b, r_s, r_1, g('lscan_r_m'), r0];
end


function [th, r] = choice(sel, th0, r0, thS, rS)
%CHOICE  The pair of the chosen candidate: 1 = A, 2 = B, 3 = C.
th = th0;
r  = r0;
i  = (sel == 1 | sel == 2);
th(i) = thS(i);
i  = (sel == 1);
r(i)  = rS(i);
i  = ~(sel == 1 | sel == 2 | sel == 3);
th(i) = NaN;
r(i)  = NaN;
end


function [c_name, c_val] = counts_of(fld, p, pre, ix)
%COUNTS_OF  Counts of one chain over the scenes ix; missing values count as 0
%  and are given by n_missing.
h  = @(name) at_rows(fld([pre, name], p), ix);
sb = h('sel_box');
ss = h('sel_start');
sf = h('sel_free');
sr = h('sel_ret');
st = h('stop_code');
bs = h('best_start');
c_name = {'n_scenes', 'n_missing', ...
    'ret_A', 'ret_B', 'ret_C', 'box_A', 'box_B', 'box_C', 'start_B', 'start_C', ...
    'free_A', 'free_B', 'free_C', ...
    'scan_range_outside_box', 'start_outside_box', 'returned_outside_box', ...
    'zero_power', 'equal_minima', ...
    'loops_with_failed_search', 'failed_searches_accepted', ...
    'screens_with_failed_search', 'screen_failed_searches_accepted', ...
    'loops_with_a_rise', 'screens_with_a_rise', ...
    'stop_tolerance', 'stop_zero_gradient', 'stop_failed_search', 'stop_max_iter', ...
    'best_start_1', 'best_start_2', 'best_start_3', 'best_start_4', ...
    'start_not_as_named', 'iterations_mean', 'iterations_median', 'runtime_mean_s'};
want_start = 1;                                   % WB-BPD
if strcmp(pre, 'c2_')
    want_start = 4;                               % comparator
end
c_val = [numel(ix), sum(~isfinite(h('ret_r_m'))), ...
    sum(sr == 1), sum(sr == 2), sum(sr == 3), sum(sb == 1), sum(sb == 2), sum(sb == 3), ...
    sum(ss == 2), sum(ss == 3), sum(sf == 1), sum(sf == 2), sum(sf == 3), ...
    sum(h('A_in_box') == 0), sum(h('start_in_box') == 0), sum(h('ret_in_box') == 0), ...
    sum(h('zero_power') == 1), sum(h('n_min') > 1), ...
    sum(h('ls_fail') > 0), sum(h('ls_acc') > 0), ...
    sum(h('ms_ls_fail') > 0), sum(h('ms_ls_acc') > 0), ...
    sum(h('n_rise') > 0), sum(h('ms_rise') > 0), ...
    sum(st == 1), sum(st == 2), sum(st == 3), sum(st == 4), ...
    sum(bs == 1), sum(bs == 2), sum(bs == 3), sum(bs == 4), ...
    sum(h('start_used') ~= want_start), ...
    mean(h('n_iter')), median(h('n_iter')), mean(h('runtime_s'))];
assert(numel(c_name) == numel(c_val), 'rspec_stats: counts and their names differ in number.');
end


% =========================================================================
%  STATISTICS
% =========================================================================
function write_scene_quantiles(out_csv, VQ, snr, set_idx)
%WRITE_SCENE_QUANTILES  How the per-trial compressed-domain range bound is spread
%  over the scenes: columns, statistics and arithmetic of new4_bounds.m L349-371
%  (nearest rank; the top 5 percent of the trials), at every SNR and for both
%  scene sets. It describes scenes; it is no interval on a bound.
%  VQ: variance bounds [m^2], trials x sweep points x blocks.
[d_out, n_out, e_out] = fileparts(out_csv);
file = fullfile(d_out, [n_out, '_bound_scenes', e_out]);
fid  = fopen(file, 'w');
assert(fid ~= -1, 'rspec_stats: cannot open %s.', file);
fprintf(fid, 'snr_dB_text,snr_dB,family,n_trials,statistic,parameter,value,unit\n');
for p = 1:size(VQ, 2)
    v_p = reshape(VQ(:, p, :), [], 1);
    for q = 1:2
        vs    = sort(v_p(set_idx{q}), 'descend');
        n     = numel(vs);
        k_top = ceil(n * 5 / 100);
        lead  = sprintf('%.17g,%.17g,trial_matched,%d', snr(p), snr(p), n);
        for level = [50, 95]
            k = max(ceil(n * level / 100), 1);          % the k-th smallest value
            fprintf(fid, '%s,%s,%d,%.17g,m\n', lead, ...
                'quantile_nearest_rank_of_sqrt_of_per_trial_range_variance_bound', ...
                level, sqrt(vs(n + 1 - k)));
        end
        fprintf(fid, '%s,top_group_size_in_trials,5,%d,count\n', lead, k_top);
        fprintf(fid, '%s,%s,5,%.17g,dimensionless\n', lead, ...
            'share_of_the_mean_range_variance_bound_in_the_top_group_of_trials', ...
            sum(vs(1:k_top)) / sum(vs));
    end
end
fclose(fid);
end


function s = error_stats(e, good, seeds)
%ERROR_STATS  [RMSE, median, 95th percentile, largest, its seed, its share of
%  the sum of squares] of the absolute error over the rows good.
s  = nan(1, 6);
a  = abs(e(good));
sd = seeds(good);
if isempty(a)
    return
end
v       = sort(a);
[mx, i] = max(a);
s = [sqrt(mean(a.^2)), median(a), v(ceil(0.95 * numel(v))), mx, sd(i), ...
     mx^2 / max(sum(a.^2), realmin)];
end


function d = change_of(a, b, k)
%CHANGE_OF  RMSE of curve k at one sweep point less that at another, angle and
%  range, each with the interval of the paired resamples.
d = [a.th(k) - b.th(k), interval95(a.Bth(:, k) - b.Bth(:, k)), ...
     a.r(k)  - b.r(k),  interval95(a.Br(:, k)  - b.Br(:, k))];
end


function x = rms_of(e, good)
x = sqrt(mean(e(good).^2));
end


function lh = interval95(x)
%INTERVAL95  Percentile interval [lo, hi] of the resampled values.
v  = sort(x(:));
n  = numel(v);
lh = [v(ceil(0.025 * n)), v(ceil(0.975 * n))];
end


% =========================================================================
%  HELPERS
% =========================================================================
function x = at_rows(v, ix)
x = v(ix);
end


function x = first_of(v)
x = v(1);
end


function j = column(names, name)
%COLUMN  Index of the one column with that name.
j = find(strcmp(names, name));
assert(numel(j) == 1, 'rspec_stats: column %s does not stand exactly once in the header.', name);
end


function [names, V] = read_numbers(file)
%READ_NUMBERS  Header names and all fields as doubles; every field is a number.
fid = fopen(file, 'r');
assert(fid ~= -1, 'rspec_stats: cannot open %s.', file);
names = regexp(strtrim(fgetl(fid)), ',', 'split');
C     = textscan(fid, repmat('%f', 1, numel(names)), 'Delimiter', ',', 'CollectOutput', true);
fclose(fid);
V     = C{1};
assert(size(V, 2) == numel(names) && ~isempty(V), 'rspec_stats: %s was not read as numbers.', file);
end


function [names, T] = read_text(file)
%READ_TEXT  Header names (1 x c) and the fields (n x c), all as text.
txt   = strrep(fileread(file), char(13), '');
lines = regexp(txt, '\n', 'split');
lines = lines(~cellfun(@isempty, lines));
names = regexp(lines{1}, ',', 'split');
F     = regexp(lines(2:end), ',', 'split');
assert(all(cellfun(@numel, F) == numel(names)), ...
    'rspec_stats: %s has rows with another number of fields than its header.', file);
T     = vertcat(F{:});
end
