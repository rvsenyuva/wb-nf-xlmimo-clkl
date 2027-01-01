function verdict = choice_stats(stage, a5_dir, rgam_dir, out_dir)
%CHOICE_STATS  One of 100 random combiners, chosen by the range bound at the
%  carrier or by the wideband range bound: two averages for each of 7 cells.
%
%  New file; no existing file is changed. It reads stored results only: it
%  simulates nothing and computes no bound. Origin: paperC-lab, session CHSEL
%  of 2027-01-01. Never parsed or run by its writer.
%
%  verdict = choice_stats(stage, a5_dir, rgam_dir, out_dir)
%    stage     'SMOKE'  every gate, a planted error for each gate, and the
%                       whole calculation on made-up numbers
%              'RUN'    the gates, then the seven cells
%    a5_dir    folder with t53_draws_20260928_102949.csv   (read only)
%    rgam_dir  folder with rgam_draws_20261227_221804.csv  (read only)
%    out_dir   an existing folder for the output; no file is overwritten
%    verdict   true if every gate passed
%
%  What is read. Each row of the two files is one draw of a combiner W with
%  constant-modulus entries and independent uniform phases, with two
%  Cramer-Rao bounds of the range of one path, both variances in m^2:
%    a   the range bound at the carrier: every alpha_k set to one
%    b   the wideband range bound: every subcarrier at its own frequency
%  A cell is one configuration (M antennas, N_RF chains) with n draws:
%    primary                 M = 64,  N_RF = 8                 n = 2213
%    L1_n04 to L1_n32        M = 256, N_RF = 4, 8, 16, 32      n = 10000 each
%    L4_A, L4_B              configurations I (M = 448, N_RF = 23) and
%                            II (M = 576, N_RF = 7)            n = 40000 each
%
%  What is formed. Let B = 10*log10(b), in dB. Every set of 100 different
%  draws of a cell is taken as equally likely.
%    loss   in a set, take the draw with the smallest a; by how much does its
%           B exceed the smallest B of the set? The mean over all sets.
%    gain   by how much does the smallest B of a set lie below the mean of B
%           over the set? The mean over all sets.
%
%  How. Number the n draws by rising a (or b). The draw of rank i is the
%  smallest of a set of m with probability w_i = C(n-i, m-1)/C(n, m), so both
%  means are sums over the ranks with these weights and no set is drawn. If
%  two draws have the same value, the one that comes first in the file comes
%  first. The mean over all sets of the mean of B is the mean of B.
%  Intervals: 95 percent percentile bootstrap over the draws of a cell, 2000
%  resamples, one fixed seed for each cell.
%
%  The gates look at the files, the columns and the formula. No gate looks at
%  a value of loss or gain.
%
%  Output, in out_dir, with the time of the start in the name:
%    choice_stats_<time>.csv     one row for each cell, full precision
%    choice_console_<time>.txt   the console
%  Base product only. 7-bit ASCII.

% ---- what is read and how ------------------------------------------------
SET    = 100;               % draws in a set
N_BOOT = 2000;              % resamples
LIM.col  = 1e-9;            % dB
LIM.sum  = 1e-12;
LIM.enum = 1e-12;           % dB
% K: 10*log10(a/(K*b)) is the stored check column. In the first file a and b
% both hold all 16 subcarriers; in the second a holds one subcarrier and b all
% 16. A constant factor leaves the ranks as they are and adds the same number
% to every B, so it cancels in loss and gain. Only the gate G-COL needs it.
F = struct( ...
    'dir',  {a5_dir, rgam_dir}, ...
    'name', {'t53_draws_20260928_102949.csv', 'rgam_draws_20261227_221804.csv'}, ...
    'sha',  {'86c9d3fb46bb7198bc4b710cf536d297e9d937d599b0011d1adf4ec280f4dae1', ...
             '3972b1d03eab8bd17dea4df2b10205722d393423dfe2afecd55bcb66bb94a1f4'}, ...
    'key',  {'leg', 'cell'}, ...
    'a',    {'V_r_nb_fj', 'V_carrier'}, ...
    'b',    {'V_r_wb_fj', 'V_band'}, ...
    'g',    {'B_fj_dB', 'Gamma_dB'}, ...
    'K',    {1, 16});
C = struct( ...
    'name', {'primary', 'L1_n04', 'L1_n08', 'L1_n16', 'L1_n32', 'L4_A', 'L4_B'}, ...
    'file', {1, 2, 2, 2, 2, 2, 2}, ...
    'key',  {'R2', 'L1_n04', 'L1_n08', 'L1_n16', 'L1_n32', 'L4_A', 'L4_B'}, ...
    'M',    {64, 256, 256, 256, 256, 448, 576}, ...
    'nrf',  {8, 4, 8, 16, 32, 23, 7}, ...
    'n',    {2213, 10000, 10000, 10000, 10000, 40000, 40000}, ...
    'seed', {101202701, 101202702, 101202703, 101202704, 101202705, 101202706, 101202707});
SEED_MADE_UP = 101202790;   % stage SMOKE only; the next two belong to its two cells

% ---- start ---------------------------------------------------------------
assert(any(strcmp(stage, {'SMOKE', 'RUN'})), 'choice_stats: stage must be SMOKE or RUN');
assert(exist(out_dir, 'dir') == 7, 'choice_stats: no folder %s', out_dir);
is_run = strcmp(stage, 'RUN');
ts     = datestr(now, 'yyyymmdd_HHMMSS');
f_con  = fullfile(out_dir, ['choice_console_' ts '.txt']);
f_out  = fullfile(out_dir, ['choice_stats_' ts '.csv']);
assert(exist(f_con, 'file') ~= 2 && exist(f_out, 'file') ~= 2, ...
    'choice_stats: output of %s exists', ts);
diary(f_con);
diary_off = onCleanup(@() diary('off'));
t0 = tic;
fprintf('CHOICE_STATS stage %s, tag %s\n', stage, ts);
fprintf('version %s | computer %s | folder %s\n', version, computer, pwd);

% ---- gates: seeds, formula, files ----------------------------------------
ok = false(1, 0);
ok = loc_gate(ok, 'G-SEED', 'seeds of the seven cells', loc_seed_off([C.seed]), 0);
ok = loc_gate(ok, 'G-ENUM', '9 made-up draws, all 126 sets of 4', loc_enum_off(4, false), LIM.enum);
for i = 1:numel(F)
    ok = loc_gate(ok, 'G-HASH', F(i).name, loc_hash_off(fullfile(F(i).dir, F(i).name), F(i).sha), 0);
end

% ---- reading, and the gates of each cell ---------------------------------
D = cell(1, numel(C));      % for each cell: draw, a, b, check column
W = cell(1, numel(C));      % for each cell: the weights of the ranks
if all(ok)
    for i = 1:numel(F)
        [T, h] = loc_read(fullfile(F(i).dir, F(i).name));
        key = cellstr(loc_col(T, h, F(i).key));
        V = [loc_col(T, h, 'draw'), loc_col(T, h, F(i).a), ...
             loc_col(T, h, F(i).b), loc_col(T, h, F(i).g)];
        for c = find([C.file] == i)
            D{c} = V(strcmp(key, C(c).key), :);
        end
    end
    [ok, W] = loc_gate_cells(ok, C, D, [F.K], SET, LIM);
end

% ---- stage SMOKE: made-up cells take the place of the real ones ----------
if all(ok) && ~is_run
    [C, D] = loc_made_up(SEED_MADE_UP, [F.K]);
    [ok, W] = loc_gate_cells(ok, C, D, [F.K], SET, LIM);
    ok = loc_plants(ok, C(2), D{2}, [F.K], W{2}, LIM, fullfile(out_dir, ['choice_made_up_' ts]));
end

% ---- loss and gain -------------------------------------------------------
if all(ok)
    row = cell(1, numel(C));
    for c = 1:numel(C)
        a = D{c}(:,2);
        b = D{c}(:,3);
        [Ba, Bb, ra, rb] = loc_order(a, b);
        [loss, gain] = loc_pair(Ba, Bb, W{c});
        [L, G] = loc_resample(Ba, Bb, ra, rb, W{c}, N_BOOT, C(c).seed);
        cl = loc_ends(L);
        cg = loc_ends(G);
        row{c} = sprintf('%s,%d,%d,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d,%d,%d', ...
            C(c).name, C(c).M, C(c).nrf, C(c).n, SET, loss, cl(1), cl(2), gain, cg(1), cg(2), ...
            loc_equal(a), loc_equal(b), C(c).seed);
        fprintf('cell %s done, %.1f s\n', C(c).name, toc(t0));
    end
    head = ['cell,M,N_RF,draws,set_size,loss_dB,loss_lo_dB,loss_hi_dB,' ...
            'gain_dB,gain_lo_dB,gain_hi_dB,equal_a,equal_b,seed'];
    fid = fopen(f_out, 'w');
    assert(fid > 0, 'choice_stats: cannot write %s', f_out);
    fprintf(fid, '%s\n', head);
    fprintf('%s\n', head);
    for c = 1:numel(C)
        fprintf(fid, '%s\n', row{c});
        fprintf('%s\n', row{c});
    end
    fclose(fid);
    fprintf('CHOICE_STATS %s: COMPLETE | cells %d | sets of %d | resamples %d | %.1f s\n', ...
        stage, numel(C), SET, N_BOOT, toc(t0));
end

% ---- verdict -------------------------------------------------------------
verdict = all(ok);
fprintf('verdicts of stage %s: %d of %d pass\n', stage, sum(ok), numel(ok));
if verdict
    fprintf('CHOICE_STATS GATES: ALL PASS\n');
else
    fprintf('CHOICE_STATS GATES: FAIL. NO VALUE OF THIS RUN IS USED\n');
end
end

% =========================================================================
%  LOSS AND GAIN
% =========================================================================
function w = loc_weights(n, m)
% w(i) = C(n-i, m-1)/C(n, m), i = 1..n, from rank 1 on:
% w(1) = m/n and w(i+1)/w(i) = (n-i-m+1)/(n-i). Zero from rank n-m+2 on.
i = (1:n-1).';
w = (m/n)*cumprod([1; (n-i-m+1)./(n-i)]);
end

function [Ba, Bb, ra, rb] = loc_order(a, b)
% B = 10*log10(b) by rising a (Ba) and by rising b (Bb); ra and rb are the
% ranks of the draws. sort keeps the order of the file for equal values.
n = numel(a);
B = 10*log10(b);
[~, oa] = sort(a);
[~, ob] = sort(b);
ra = zeros(n, 1);
rb = zeros(n, 1);
ra(oa) = (1:n).';
rb(ob) = (1:n).';
Ba = B(oa);
Bb = B(ob);
end

function [loss, gain] = loc_pair(Ba, Bb, w)
best = w.'*Bb;              % mean over the sets of the smallest B
loss = w.'*Ba - best;
gain = mean(Bb) - best;
end

function [L, G] = loc_resample(Ba, Bb, ra, rb, w, n_boot, seed)
% One resample takes n draws with replacement, a and b of a draw together.
n = numel(w);
L = zeros(n_boot, 1);
G = zeros(n_boot, 1);
rng(seed, 'twister');
for k = 1:n_boot
    q = randi(n, n, 1);
    [L(k), G(k)] = loc_pair(Ba(sort(ra(q))), Bb(sort(rb(q))), w);
end
end

function e = loc_ends(x)
% ends of the 95 percent percentile interval: of 2000 values the 50th and 1950th
x = sort(x);
n = numel(x);
e = [x(n/40), x(n - n/40)];
end

function k = loc_equal(x)
% number of draws whose value an earlier draw of the cell already has
k = numel(x) - numel(unique(x));
end

% =========================================================================
%  GATES: each compares one number with a limit
% =========================================================================
function ok = loc_gate(ok, name, where, x, limit)
pass = x <= limit;
ok(end+1) = pass;
fprintf('GATE  %-6s %-36s %.3e, limit %.0e: %s\n', name, where, x, limit, loc_word(pass, 'PASS', 'FAIL'));
end

function ok = loc_plant(ok, name, where, x, limit)
% a planted error must exceed the limit
caught = ~(x <= limit);
ok(end+1) = caught;
fprintf('PLANT %-6s %-36s %.3e, limit %.0e: %s\n', name, where, x, limit, loc_word(caught, 'caught', 'NOT CAUGHT'));
end

function s = loc_word(x, yes, no)
s = no;
if x
    s = yes;
end
end

function [ok, W] = loc_gate_cells(ok, C, D, K, m, LIM)
W = cell(1, numel(C));
for c = 1:numel(C)
    V = D{c};
    W{c} = loc_weights(C(c).n, m);
    ok = loc_gate(ok, 'G-ROWS', C(c).name, loc_rows_off(V, C(c).n), 0);
    ok = loc_gate(ok, 'G-COL', C(c).name, loc_col_off(V, K(C(c).file)), LIM.col);
    ok = loc_gate(ok, 'G-SUM', C(c).name, abs(sum(W{c}) - 1), LIM.sum);
end
end

function x = loc_rows_off(V, n)
% 0 if the draws are 1 to n, each once, and every bound is finite and positive
x = double(~isequal(sort(V(:,1)), (1:n).'));
x = x + sum(~(isfinite(V(:,2)) & V(:,2) > 0)) + sum(~(isfinite(V(:,3)) & V(:,3) > 0));
end

function x = loc_col_off(V, K)
% largest difference from the stored check column, dB
y = abs(10*log10(V(:,2)./(K*V(:,3))) - V(:,4));
x = max([0; y]);
if ~all(isfinite(y))
    x = Inf;
end
end

function x = loc_seed_off(s)
x = numel(s) - numel(unique(s));
end

function x = loc_hash_off(f, want)
% 0 if the file is there and has this SHA-256
x = 1;
if exist(f, 'file') == 2 && strcmpi(loc_sha256(f), want)
    x = 0;
end
end

function x = loc_enum_off(m, wrong_bound)
% Nine made-up draws: loss and gain of sets of 4, every set one by one,
% against the sums over the ranks. a and b rank the draws differently, and
% draws 2 and 4 have the same a. m is the set size given to the sums (4; the
% planted error is 5); wrong_bound gives them b in place of a.
a = [5; 3; 8; 3; 9; 1; 7; 2; 6];
b = [2.0; 4.1; 1.3; 0.7; 3.3; 2.9; 0.9; 5.2; 1.1];
B = 10*log10(b);
Q = nchoosek(1:9, 4);
n_sets = size(Q, 1);
loss = 0;
gain = 0;
for s = 1:n_sets
    q = Q(s,:).';
    [~, c] = min(a(q));     % the first one if two are equal
    best = min(B(q));
    loss = loss + (B(q(c)) - best)/n_sets;
    gain = gain + (mean(B(q)) - best)/n_sets;
end
if wrong_bound
    a = b;
end
[Ba, Bb] = loc_order(a, b);
[loss2, gain2] = loc_pair(Ba, Bb, loc_weights(9, m));
x = max([abs(loss2 - loss), abs(gain2 - gain), abs(n_sets - 126)]);
end

% =========================================================================
%  STAGE SMOKE: made-up numbers and planted errors
% =========================================================================
function [C, D] = loc_made_up(seed, K)
% Two cells of 500 draws, one on the scale of each file. They mean nothing.
n = 500;
C = struct('name', {'made_up_1', 'made_up_2'}, 'file', {1, 2}, 'key', {'-', '-'}, ...
    'M', {0, 0}, 'nrf', {0, 0}, 'n', {n, n}, 'seed', {seed + 1, seed + 2});
D = cell(1, 2);
rng(seed, 'twister');
for c = 1:2
    a = exp(0.3*randn(n, 1));
    b = a.*exp(0.2*randn(n, 1))/K(c);
    a(7) = a(3);
    g = 10*log10(a) - 10*log10(b) - 10*log10(K(c));
    D{c} = [(1:n).', a, b, g];
end
end

function ok = loc_plants(ok, C, V, K, w, LIM, stem)
% one or two planted errors for each gate; V is the second made-up cell
abc = 'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad';
loc_put([stem '_1.txt'], 'abc');
loc_put([stem '_2.txt'], 'abd');
ok = loc_gate(ok, 'G-HASH', 'a file with the text abc', loc_hash_off([stem '_1.txt'], abc), 0);
ok = loc_plant(ok, 'G-HASH', 'one letter changed', loc_hash_off([stem '_2.txt'], abc), 0);
ok = loc_plant(ok, 'G-HASH', 'the file is missing', loc_hash_off([stem '_3.txt'], abc), 0);
X = V;
X(9,1) = 8;
ok = loc_plant(ok, 'G-ROWS', 'a draw twice, one missing', loc_rows_off(X, C.n), 0);
ok = loc_plant(ok, 'G-ROWS', 'the last row missing', loc_rows_off(V(1:end-1,:), C.n), 0);
X = V;
X(11,3) = 0;
ok = loc_plant(ok, 'G-ROWS', 'a bound of zero', loc_rows_off(X, C.n), 0);
X = V;
X(12,2) = NaN;
ok = loc_plant(ok, 'G-COL', 'a bound that is no number', loc_col_off(X, K(2)), LIM.col);
X = V;
X(13,4) = X(13,4) + 1e-8;
ok = loc_plant(ok, 'G-COL', 'a check value off by 1e-8 dB', loc_col_off(X, K(2)), LIM.col);
ok = loc_plant(ok, 'G-COL', 'the factor of the other file', loc_col_off(V, K(1)), LIM.col);
ok = loc_plant(ok, 'G-SUM', 'rank 1 left out', abs(sum(w(2:end)) - 1), LIM.sum);
ok = loc_plant(ok, 'G-ENUM', 'the weights of sets of 5', loc_enum_off(5, false), LIM.enum);
ok = loc_plant(ok, 'G-ENUM', 'b in place of a', loc_enum_off(4, true), LIM.enum);
ok = loc_plant(ok, 'G-SEED', 'a seed twice', loc_seed_off([1 2 3 4 5 6 1]), 0);
end

function loc_put(f, s)
fid = fopen(f, 'w');
assert(fid > 0, 'choice_stats: cannot write %s', f);
fprintf(fid, '%s', s);
fclose(fid);
end

% =========================================================================
%  FILES: as in diagnostics/e3_table/e3_table4.m
% =========================================================================
function [T, h] = loc_read(f)
% a CSV file as a table, and the names of its header line
fid = fopen(f, 'r');
h = strsplit(strtrim(fgetl(fid)), ',');
fclose(fid);
T = readtable(f, 'Delimiter', ',', 'ReadVariableNames', true, 'VariableNamingRule', 'preserve');
end

function x = loc_col(T, h, name)
k = find(strcmp(h, name));
assert(numel(k) == 1, 'choice_stats: column %s found %d times', name, numel(k));
x = T{:, k};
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
    assert(st == 0, 'choice_stats: no way to hash %s', f);
    h = lower(regexprep(regexp(out, '[0-9a-fA-F ]{64,}', 'match', 'once'), '\s', ''));
end
end
