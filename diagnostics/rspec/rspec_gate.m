function ok = rspec_gate(mode, label, varargin)
%RSPEC_GATE  Gates on the files of run_monte_carlo_paperC.m (task RSPEC).
%
%  ok = rspec_gate('points',   label, stage_csv, points, base, n_mc)
%       The rows stand in the order of the producer: for every row of points
%       ([sweep_value, SNR_dB, B_hz, K_s]) the trials 1 to n_mc of the block
%       base, with the tone spacing B_hz / K_s.
%  ok = rspec_gate('switches', label, stage_csv, sw)
%       The seven sw_ columns equal the row vector sw in every row.
%  ok = rspec_gate('scenes',   label, stage_csvs, n_mc)
%       The scene of a seed is the same text at every sweep point of every
%       file of the cell array stage_csvs.
%  ok = rspec_gate('equal',    label, csv_1, key_1, csv_2, key_2, cols, n_rows)
%       The columns cols hold the same text in the rows of csv_1 selected by
%       key_1 and in the rows of csv_2 selected by key_2, row by row in the
%       order of the files. A key is {} (all rows) or {column, value}. cols is
%       a cell array of names, or '*' for every common column except
%       sweep_value, the sw_ columns and the runtimes.
%  ok = rspec_gate('rules',    label, stage_csv, prefix, lim, need_box)
%       The rules of the repaired chain, recomputed from the logged values of
%       the chain with the prefix 'c1_' or 'c2_'. lim = [r_lo, r_hi, u_min,
%       u_max]. need_box true: every returned range lies in [r_lo, r_hi].
%  ok = rspec_gate('cta',      label, stage_csv, cta_csv, n_rows)
%       music_theta_deg and music_r_m equal theta_hat_deg and r_hat_m of
%       ctA_sweep_paperC.m as text, joined on SNR_dB and mc_seed.
%  ok = rspec_gate('filled',   label, stage_csv)
%       Every cell of the file is a finite number.
%  ok = rspec_gate('method',   label, csv_1, csv_2, method, n_rows)
%       The rows of one method in two sweep files of the producer hold the
%       same text in every column except timestamp and runtime_s.
%  ok = rspec_gate('subset',   label, csv_1, csv_2, n_rows)
%       csv_1 has n_rows rows; each has its partner in csv_2 (same SNR_dB and
%       mc_seed) and holds the same text in every column of csv_2.
%
%  Every call prints ONE verdict line, which ends in PASS or FAIL, and returns
%  the verdict. A file that cannot be read gives FAIL with the reason. The line
%  holds counts of rows and of violations, no value of an estimate.
%
%  No toolbox. Not run by the session that wrote it (N6).

label = char(label);
ok    = false;
try
    switch mode
        case 'points'
            [ok, txt] = gate_points(varargin{:});
        case 'switches'
            [ok, txt] = gate_switches(varargin{:});
        case 'scenes'
            [ok, txt] = gate_scenes(varargin{:});
        case 'equal'
            [ok, txt] = gate_equal(varargin{:});
        case 'rules'
            [ok, txt] = gate_rules(varargin{:});
        case 'cta'
            [ok, txt] = gate_cta(varargin{:});
        case 'filled'
            [ok, txt] = gate_filled(varargin{:});
        case 'method'
            [ok, txt] = gate_method(varargin{:});
        case 'subset'
            [ok, txt] = gate_subset(varargin{:});
        otherwise
            error('rspec_gate: unknown mode %s.', mode);
    end
catch ME
    ok  = false;
    txt = ['not evaluated: ', strrep(ME.message, char(10), ' ')];
end
if ok
    word = 'PASS';
else
    word = 'FAIL';
end
fprintf('%s [%s] %s: %s\n', label, mode, txt, word);
end  % rspec_gate


% =========================================================================
%  THE GATES
% =========================================================================
function [ok, txt] = gate_points(file, points, base, n_mc)
[names, T] = read_csv_text(file);
n_pt = size(points, 1);
want = zeros(n_pt * n_mc, 8);
for s = 1:n_pt
    rows          = (s - 1) * n_mc + (1:n_mc).';
    want(rows, 1:4) = repmat(points(s, :), n_mc, 1);
    want(rows, 5)   = points(s, 3) / points(s, 4);
    want(rows, 6)   = base;
    want(rows, 7)   = (1:n_mc).';
    want(rows, 8)   = base + (1:n_mc).';
end
if size(T, 1) ~= size(want, 1)
    ok  = false;
    txt = sprintf('rows %d, expected %d', size(T, 1), size(want, 1));
    return
end
got   = numbers(names, T, {'sweep_value', 'SNR_dB', 'B_hz', 'K_s', 'Delta_f_hz', ...
                           'mc_seed_base', 'mc_idx', 'mc_seed'});
n_bad = sum(any(got ~= want, 2));
ok    = (n_bad == 0);
txt   = sprintf('rows %d, sweep points %d, seed base %d, rows not as registered %d', ...
                size(T, 1), n_pt, base, n_bad);
end


function [ok, txt] = gate_switches(file, sw)
[names, T] = read_csv_text(file);
got   = numbers(names, T, {'sw_bpd_atoms', 'sw_psomp_norm', 'sw_clkl_rules', ...
                           'sw_range_rule', 'sw_bw_fixed_Ks', 'sw_second_start', ...
                           'sw_loop_scan'});
want  = repmat(reshape(sw, 1, []), size(got, 1), 1);
n_bad = sum(any(got ~= want, 2));
ok    = (n_bad == 0);
txt   = sprintf('rows %d, codes expected %s, rows that differ %d', ...
                size(T, 1), mat2str(reshape(sw, 1, [])), n_bad);
end


function [ok, txt] = gate_scenes(files, n_mc)
ref   = {};
n_bad = 0;
n_cmp = 0;
for i = 1:numel(files)
    [names, T] = read_csv_text(files{i});
    G = T(:, [column(names, 'mc_seed'), column(names, 'theta_true_deg'), ...
              column(names, 'r_true_m')]);
    assert(mod(size(G, 1), n_mc) == 0, ...
        'file %d: the number of rows is not a multiple of %d', i, n_mc);
    if i == 1
        ref = G(1:n_mc, :);
    end
    want  = repmat(ref, size(G, 1) / n_mc, 1);
    n_bad = n_bad + sum(any(~strcmp(G, want), 2));
    n_cmp = n_cmp + size(G, 1);
end
ok  = (n_bad == 0) && (n_cmp > 0);
txt = sprintf(['files %d, rows %d, rows whose seed or scene is not the one of the first ' ...
    'point %d'], numel(files), n_cmp, n_bad);
end


function [ok, txt] = gate_equal(file_1, key_1, file_2, key_2, cols, n_rows)
[n1, T1] = read_csv_text(file_1);
[n2, T2] = read_csv_text(file_2);
if ischar(cols)
    cols = intersect(n1, n2, 'stable');
    skip = strcmp(cols, 'sweep_value') | strncmp(cols, 'sw_', 3) | contains(cols, 'runtime_s');
    cols = cols(~skip);
end
r1 = pick(n1, T1, key_1);
r2 = pick(n2, T2, key_2);
if numel(r1) ~= n_rows || numel(r2) ~= n_rows
    ok  = false;
    txt = sprintf('rows selected %d and %d, expected %d', numel(r1), numel(r2), n_rows);
    return
end
n_cell = 0;
n_bad  = 0;
first  = '';
for j = 1:numel(cols)
    same   = strcmp(T1(r1, column(n1, cols{j})), T2(r2, column(n2, cols{j})));
    n_cell = n_cell + numel(same);
    n_bad  = n_bad + sum(~same);
    if isempty(first) && any(~same)
        first = [', first in column ', cols{j}];
    end
end
ok  = (n_bad == 0) && (n_cell > 0);
txt = sprintf('columns %d, cells compared as text %d, cells that differ %d%s', ...
              numel(cols), n_cell, n_bad, first);
end


function [ok, txt] = gate_rules(file, pre, lim, need_box)
[names, T] = read_csv_text(file);
val  = @(name) numbers(names, T, {[pre, name]});
n    = size(T, 1);
L    = [val('L_A'), val('L_B'), val('L_C')];
A_in = (val('A_in_box') == 1);
zero = (val('zero_power') == 1);
sel  = [val('sel_free'), val('sel_box'), val('sel_start')];
ret  = val('sel_ret');
want = zeros(n, 3);
for i = 1:n
    want(i, 1) = choose(L(i, :), [true, true, true], zero(i));
    want(i, 2) = choose(L(i, :), [A_in(i), true, true], zero(i));
    want(i, 3) = choose(L(i, :), [false, true, true], zero(i));
end
rule  = numbers(names, T, {'sw_range_rule'});          % 0 free, 1 box, 2 start
named = sel(sub2ind([n, 3], (1:n).', rule + 1));
r_st  = 1 ./ min(lim(4), max(lim(3), 1 ./ val('start_r_m')));   % clamped as in the driver
cand_th = [val('scan_theta_deg'), val('scan_theta_deg'), val('start_theta_deg')];
cand_r  = [val('scan_r_m'), r_st, r_st];
r_ret   = val('ret_r_m');
v = false(n, 8);
v(:, 1) = val('ls_acc') ~= 0 | val('ms_ls_acc') ~= 0;
v(:, 2) = any(sel ~= want, 2);
v(:, 3) = ret ~= named;
v(:, 4) = zero & ret ~= 3;
th_ret  = val('ret_theta_deg');
for i = 1:n
    if any(ret(i) == [1, 2, 3])
        v(i, 5) = ~near(th_ret(i), cand_th(i, ret(i)), 1e-12) ...
               || ~near(r_ret(i),  cand_r(i, ret(i)),  1e-12);
    else
        v(i, 5) = true;
    end
end
v(:, 6) = in_box(val('scan_r_m'), lim) ~= A_in | in_box(r_ret, lim) ~= (val('ret_in_box') == 1);
v(:, 7) = need_box & ~in_box(r_ret, lim);
v(:, 8) = (val('stop_code') == 3) ~= (val('ls_fail') == 1);
c   = sum(v, 1);
ok  = (n > 0) && all(c == 0);
txt = sprintf(['rows %d, chain %s; rows with an accepted failed search %d, a selection not ' ...
    'as the rule %d, a label not of the switched form %d, zero power without the start %d, ' ...
    'a returned pair not the candidate %d, a box flag not as recomputed %d, a returned ' ...
    'range outside the box %d, a stop code against the count %d'], n, pre, c);
end


function [ok, txt] = gate_cta(file, cta, n_rows)
[n1, T1]   = read_csv_text(file);
[n2, T2]   = read_csv_text(cta);
k1         = numbers(n1, T1, {'SNR_dB', 'mc_seed'});
k2         = numbers(n2, T2, {'SNR_dB', 'mc_seed'});
[hit, pos] = ismember(k1, k2, 'rows');
n_twice    = size(k2, 1) - size(unique(k2, 'rows'), 1);
a          = T1(hit, [column(n1, 'music_theta_deg'), column(n1, 'music_r_m')]);
b          = T2(pos(hit), [column(n2, 'theta_hat_deg'), column(n2, 'r_hat_m')]);
n_bad      = sum(any(~strcmp(a, b), 2));
ok  = (size(T1, 1) == n_rows) && all(hit) && (n_twice == 0) && (n_bad == 0);
txt = sprintf(['rows %d of %d expected, without a partner %d, keys met twice in the ' ...
    'reference %d, rows whose two texts differ %d'], ...
    size(T1, 1), n_rows, sum(~hit), n_twice, n_bad);
end


function [ok, txt] = gate_filled(file)
[names, T] = read_csv_text(file);
bad   = cellfun(@isempty, T) | strcmp(T, 'NaN') | strcmp(T, 'Inf') | strcmp(T, '-Inf');
which_c = find(any(bad, 1));
first = '';
if ~isempty(which_c)
    first = [', first in column ', names{which_c(1)}];
end
ok  = ~any(bad(:));
txt = sprintf('rows %d, columns %d, cells without a finite number %d in %d rows%s', ...
              size(T, 1), size(T, 2), sum(bad(:)), sum(any(bad, 2)), first);
end


function [ok, txt] = gate_method(file_1, file_2, method, n_rows)
[n1, T1] = read_csv_text(file_1);
[n2, T2] = read_csv_text(file_2);
if ~isequal(n1, n2)
    ok  = false;
    txt = 'the headers of the two files differ';
    return
end
r1   = strcmp(T1(:, column(n1, 'method')), method);
r2   = strcmp(T2(:, column(n2, 'method')), method);
if sum(r1) ~= n_rows || sum(r2) ~= n_rows
    ok  = false;
    txt = sprintf('rows of %s: %d and %d, expected %d', method, sum(r1), sum(r2), n_rows);
    return
end
cols = ~(strcmp(n1, 'timestamp') | strcmp(n1, 'runtime_s'));
same = strcmp(T1(r1, cols), T2(r2, cols));
ok   = all(same(:));
txt  = sprintf('rows of %s %d, columns %d, cells that differ %d', ...
               method, n_rows, sum(cols), sum(~same(:)));
end


function [ok, txt] = gate_subset(file_1, file_2, n_rows)
[n1, T1]   = read_csv_text(file_1);
[n2, T2]   = read_csv_text(file_2);
[hit, pos] = ismember(numbers(n1, T1, {'SNR_dB', 'mc_seed'}), ...
                      numbers(n2, T2, {'SNR_dB', 'mc_seed'}), 'rows');
n_bad = 0;
for j = 1:numel(n2)
    n_bad = n_bad + sum(~strcmp(T1(hit, column(n1, n2{j})), T2(pos(hit), j)));
end
ok  = (size(T1, 1) == n_rows) && all(hit) && (n_bad == 0);
txt = sprintf(['rows %d of %d expected, without a partner %d, columns %d, cells that ' ...
    'differ %d'], size(T1, 1), n_rows, sum(~hit), numel(n2), n_bad);
end


% =========================================================================
%  HELPERS
% =========================================================================
function s = choose(L, adm, zero)
%CHOOSE  The rule of wb_clkl_driver.m written a second time: the first minimum
%  in the order C (3), B (2), A (1) over the admitted ones; C at zero power.
s    = 3;
best = Inf;
if zero
    return
end
for k = [3, 2, 1]
    if adm(k) && L(k) < best
        best = L(k);
        s    = k;
    end
end
end


function tf = near(x, y, rel)
%NEAR  True if x equals y up to the relative tolerance; false for NaN. The
%  driver forms a range as 1/(1/r), which may move the last digit.
tf = abs(x - y) <= rel * abs(y);
end


function tf = in_box(r, lim)
%IN_BOX  The box of the driver, with its relative margin of 1e-9.
tf = (r >= lim(1) * (1 - 1e-9)) & (r <= lim(2) * (1 + 1e-9));
end


function r = pick(names, T, key)
%PICK  Rows whose column key{1} has the value key{2}; all rows for {}.
if isempty(key)
    r = (1:size(T, 1)).';
else
    r = find(str2double(T(:, column(names, key{1}))) == key{2});
end
end


function V = numbers(names, T, cols)
%NUMBERS  The columns cols as doubles, rows x numel(cols).
V = zeros(size(T, 1), numel(cols));
for j = 1:numel(cols)
    V(:, j) = str2double(T(:, column(names, cols{j})));
end
end


function j = column(names, name)
%COLUMN  Index of the one column with that name.
j = find(strcmp(names, name));
assert(numel(j) == 1, 'column %s does not stand exactly once in the header', name);
end


function [names, T] = read_csv_text(file)
%READ_CSV_TEXT  Header names (1 x c) and the fields (n x c), all as text.
txt   = strrep(fileread(file), char(13), '');
lines = regexp(txt, '\n', 'split');
lines = lines(~cellfun(@isempty, lines));
assert(numel(lines) >= 2, 'no data rows in %s', file);
names = regexp(lines{1}, ',', 'split');
F     = regexp(lines(2:end), ',', 'split');
n_f   = cellfun(@numel, F);
assert(all(n_f == numel(names)), '%d rows of %s do not have the %d fields of the header', ...
    sum(n_f ~= numel(names)), file, numel(names));
T     = vertcat(F{:});
end
