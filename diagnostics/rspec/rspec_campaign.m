function ok = rspec_campaign(stage, C, part, attempt)
%RSPEC_CAMPAIGN  The stages of the campaign of task RSPEC, called by its run sheet.
%
%  ok = rspec_campaign('smoke', C)                short calls and planted errors
%  ok = rspec_campaign('old',   C)                old switches against run A0
%  ok = rspec_campaign('part',  C, part)          one of the parts 1 to 12
%  ok = rspec_campaign('stats', C)                tables over the four blocks
%  ok = rspec_campaign(stage, C, part, attempt)   the same in a new folder
%
%  C, made by the path block of the run sheet:
%    repo_root    root of the code repository
%    lab_root     root of paperC-lab; its files are only read
%    range_rule   'box' or 'start', the form returned as WB-CL-KL: a decision of
%                 the author. Any other value stops every stage
%    path_report  path report of this session, copied beside the outputs
%    prerun       transcript of the check step of today, copied as well
%
%  Parts: for the blocks of scenes 1000, 4000000, 4010000 and 4020000, in this
%  order, the sweeps (a) SNR, (b) bandwidth with 25 MHz spacing and (c) bandwidth
%  with 16 tones. Part 1 is a1000, part 2 is b1000, part 12 is c4020000.
%
%  Every stage and part writes to its own folder results/paperC_RSPEC_<name> of
%  the code repository and refuses a folder that holds files. What was
%  interrupted is run again from its beginning with attempt = 2, in the folder
%  <name>_t2. 'old' needs 'smoke' passed, a part needs 'old', (b) needs (a) and
%  (c) needs (b) of the same block, 'stats' needs all twelve parts.
%
%  The last lines are RSPEC-RESULT with PASS or FAIL; a FAIL prints RSPEC-HALT.
%  No statistic of an estimate is printed here. The lines '[MC]   Done' of
%  run_monte_carlo_paperC.m hold some: they are not read during the run.
%
%  Not run by the session that wrote it (N6).

% ---- files of record, only read --------------------------------------------
runs = fullfile(C.lab_root, 'runs');
REF  = struct( ...
    'a0_trials', fullfile(runs, '2026-11-18_NEW5PL_A0', 'outputs', 'mc_snr_trials_20261118_175159.csv'), ...
    'a0_sweep',  fullfile(runs, '2026-11-18_NEW5PL_A0', 'outputs', 'mc_snr_sweep_20261118_175159.csv'), ...
    'cta',       fullfile(runs, '2026-10-31_CTA', 'outputs', 'ctA_trials_20261031_131304.csv'), ...
    'new4',      fullfile(runs, '2026-10-18_NEW4', 'outputs', 'new4_pertrial_20261018_105319.csv'), ...
    'bw',        fullfile(C.repo_root, 'results', 'paperC_phase35_fig8b_bw_r020_N600', ...
                          'mc_bandwidth_sweep_20260529_210446.csv'));

% ---- settings of the campaign ----------------------------------------------
BASES = [1000, 4000000, 4010000, 4020000];        % scenes: mc_seed = base + (1:n_mc)
FULL  = struct( ...
    'root',      fullfile(C.repo_root, 'results'), ...
    'prefix',    'paperC_RSPEC_', ...
    'rule',      C.range_rule, ...
    'n_mc',      600, ...
    'snr',       -5:2.5:25, ...                   % dB, sweep (a)
    'bw',        (100:100:800) * 1e6, ...         % Hz, sweeps (b) and (c)
    'nboot',     2000, ...
    'boot_seed', 4030001);

if nargin < 3
    part = 0;
end
if nargin < 4
    attempt = 1;
end
ok   = false;
name = stage;
t0   = tic;
tag  = datestr(now, 'yyyymmdd_HHMMSS');
try
    assert(any(strcmp(stage, {'smoke', 'old', 'part', 'stats'})), 'unknown stage %s.', stage);
    assert(any(strcmp(C.range_rule, {'box', 'start'})), ...
        'C.range_rule is not set: it is a decision of the author, box or start.');
    if strcmp(stage, 'part')
        assert(any(part == 1:12), 'the number of a part is 1 to 12.');
        sweeps = 'abc';
        sweep  = sweeps(mod(part - 1, 3) + 1);
        base   = BASES(ceil(part / 3));
        name   = sprintf('%s%d', sweep, base);
    end
    out = new_folder(FULL, name, attempt);
    diary(fullfile(out, sprintf('rspec_console_%s_%s.txt', name, tag)));
    fprintf('=== RSPEC %s, attempt %d, tag %s, range rule %s, opened %s ===\n', ...
        name, attempt, tag, C.range_rule, datestr(now, 'yyyy-mm-dd HH:MM:SS'));
    copyfile(C.path_report, fullfile(out, sprintf('path_report_%s.txt', tag)));
    copyfile(C.prerun, fullfile(out, sprintf('rspec_prerun_%s.txt', tag)));
    switch stage
        case 'smoke'
            SHORT        = FULL;
            SHORT.root   = out;                   % folders inside the smoke folder
            SHORT.prefix = '';
            SHORT.n_mc   = 12;
            SHORT.snr    = [10, 25];
            SHORT.bw     = [100, 400, 800] * 1e6;
            SHORT.nboot  = 200;
            ok = do_smoke(SHORT, REF, tag);
        case 'old'
            done_folder(FULL, 'smoke');
            [ok, whole] = do_old(FULL, REF, out);
            ok = ok && whole;
        case 'part'
            done_folder(FULL, 'old');
            ok = do_part(FULL, REF, sweep, base, out, tag);
        case 'stats'
            for b = BASES
                done_folder(FULL, sprintf('a%d', b));
                done_folder(FULL, sprintf('b%d', b));
                done_folder(FULL, sprintf('c%d', b));
            end
            ok = do_stats(FULL, 'a', BASES, out, tag);
            ok = do_stats(FULL, 'b', BASES, out, tag) && ok;
            ok = do_stats(FULL, 'c', BASES, out, tag) && ok;
    end
    if ok
        mark_passed(out, name, tag, C.range_rule);
    end
catch ME
    ok = false;
    fprintf('RSPEC-HALT: %s\n', ME.message);
    for i = 1:min(numel(ME.stack), 4)
        fprintf('  in %s, line %d\n', ME.stack(i).name, ME.stack(i).line);
    end
end
word = 'PASS';
if ~ok
    word = 'FAIL';
    fprintf('RSPEC-HALT: %s did not pass. Run nothing further and report.\n', name);
end
fprintf('RSPEC-RESULT %s [tag %s, %.0f s]: %s\n', name, tag, toc(t0), word);
fprintf('=== RSPEC %s ended %s ===\n', name, datestr(now, 'yyyy-mm-dd HH:MM:SS'));
diary('off');
end  % rspec_campaign


% =========================================================================
%  THE STAGES
% =========================================================================
function ok = do_smoke(S, REF, tag)
%DO_SMOKE  Every new line and every gate once, before any long call. The block
%  4090000 stands for a new block of scenes: no new seed of the campaign is used.
BASE_2 = 4090000;
v      = [];                                      % one entry per check, 1 as expected
plants = new_folder(S, 'plants', 1);

% ---- the parser: a file with an open bracket, then the files of the patch --
fid = fopen(fullfile(plants, 'rspec_broken.m'), 'w');
assert(fid ~= -1, 'cannot write into %s.', plants);
fprintf(fid, 'function y = rspec_broken(x)\ny = (x + 1;\nend\n');
fclose(fid);
addpath(plants);
fprintf('PLANT, both lines must read FAIL or name an error:\n');
v(end+1) = ~can_be_read({'rspec_broken'});
rmpath(plants);
v(end+1) = can_be_read({'run_monte_carlo_paperC', 'bpd_baseline', 'wb_psomp', ...
    'wb_clkl_driver', 'rspec_gate', 'rspec_known', 'rspec_plant', 'rspec_selftest', ...
    'rspec_bounds', 'rspec_stats', 'rspec_campaign'});
assert(v(end) == 1, 'a file of the patch cannot be read; nothing else was started.');

P0 = logged_params('snr', 1000);
v(end+1) = rspec_known(P0, false);
v(end+1) = rspec_known(P0, true);

% ---- the text gate of T-63 on files of record and on changed copies --------
bad_t  = fullfile(plants, 'a0_trials_changed.csv');
bad_s  = fullfile(plants, 'a0_sweep_changed.csv');
rspec_plant(REF.a0_trials, bad_t, 7000, {'theta_B4_deg', '#last'});
rspec_plant(REF.a0_sweep,  bad_s, 30,   {'RMSE_r_m', '#last'});
v(end+1) = t63_g3_gate(REF.a0_trials, REF.a0_trials, 'trials', [13, 600]);
v(end+1) = t63_g3_gate(REF.a0_sweep,  REF.a0_sweep,  'sweep',  [13, 5]);
fprintf('PLANT, must read FAIL: ');
v(end+1) = ~t63_g3_gate(bad_t, REF.a0_trials, 'trials', [13, 600]);
fprintf('PLANT, must read FAIL: ');
v(end+1) = ~t63_g3_gate(bad_s, REF.a0_sweep, 'sweep', [13, 5]);
v(end+1) = rspec_gate('method', 'SMOKE-BW-FILE', REF.bw, REF.bw, 'WB-DL-OMP', 8);

% ---- undefined sets of switches are refused before a file is written -------
bad = {'bw_fixed_Ks', 16; 'clkl_rules', 'v1'; 'bpd_atoms', 'indirect'; ...
       'dump_stages', false; 'clkl_start', 'music'};
for i = 1:size(bad, 1)
    P = new_params('a', 1000, S.rule);
    P.(bad{i, 1}) = bad{i, 2};
    v(end+1) = is_refused(P, new_folder(S, sprintf('refused%d', i), 1), bad{i, 1}); %#ok<AGROW>
end

% ---- old switches: both kinds of sweep -------------------------------------
d = new_folder(S, 'old', 1);
fprintf('Short call: the lines G3-T and G3 must read FAIL here, because rows are missing:\n');
[tf, whole] = do_old(S, REF, d);
v(end+1) = tf && ~whole;
mark_passed(d, 'old', tag, 'free');               % for the calls below only
F0 = files_of(d, 'snr');
d  = new_folder(S, 'old_b', 1);
P  = logged_params('bandwidth', 1000);
P.dump_stages = true;
run_monte_carlo_paperC(P, 'bandwidth', 400e6, S.n_mc, d);
Fb = files_of(d, 'bandwidth');
v(end+1) = rspec_gate('equal', 'SMOKE-OLD-B', F0.stages, {'SNR_dB', 10}, ...
    Fb.stages, {'B_hz', 400e6}, '*', S.n_mc);

% ---- the parts in small ----------------------------------------------------
parts = {'a', 1000; 'b', 1000; 'c', 1000; 'a', BASE_2};
for i = 1:size(parts, 1)
    name = sprintf('%s%d', parts{i, 1}, parts{i, 2});
    d    = new_folder(S, name, 1);
    v(end+1) = do_part(S, REF, parts{i, 1}, parts{i, 2}, d, tag); %#ok<AGROW>
    mark_passed(d, name, tag, S.rule);            % for the calls below only
end

% ---- the bounds and the gates on wrong values ------------------------------
A = files_of(done_folder(S, 'a1000'), 'snr');
B = files_of(done_folder(S, 'b1000'), 'bandwidth');
D = files_of(done_folder(S, 'c1000'), 'bandwidth');
[P, codes] = new_params('a', 1000, S.rule);
for plant = {'SCENE', 'VALID', 'COND', 'REF'}
    [tf, failed] = rspec_bounds(P, S.snr, 1000, S.n_mc, A.stages, REF.new4, ...
        fullfile(plants, 'bounds_changed.csv'), plant{1});
    v(end+1) = ~tf && isequal(failed, plant); %#ok<AGROW>
end
bad_t = fullfile(plants, 'a1000_trials_changed.csv');
rspec_plant(A.trials, bad_t, 2, {'r_true_m', '#last'});
try
    fprintf('PLANT, the gate CTA-G03 must read FAIL:\n');
    run_comparator(P, S.snr, S.n_mc, bad_t, plants, 'changed');
    v(end+1) = 0;
catch ME
    v(end+1) = contains(ME.message, 'G-03');
end
[~, ~, points] = points_of(S, 'a', P);
T = struct('a', A.stages, 'b', B.stages, 'c', D.stages, 'a_sweep', A.sweep, ...
    'old_dump', F0.trials, 'ref_dump', REF.a0_trials, 'cta', A.cta, ...
    'points_a', points, 'base', 1000, 'n_mc', S.n_mc, ...
    'n_old', numel(S.snr) * S.n_mc, 'sw_a', codes, 'lim', limits_of(P));
v(end+1) = rspec_selftest(T, plants);

% ---- the tables ------------------------------------------------------------
d = new_folder(S, 'stats', 1);
v(end+1) = do_stats(S, 'a', [1000, BASE_2], d, tag);
v(end+1) = do_stats(S, 'b', 1000, d, tag);
v(end+1) = do_stats(S, 'c', 1000, d, tag);

ok   = all(v == 1);
word = 'PASS';
list = '';
if ~ok
    word = 'FAIL';
    list = sprintf(', number %d', find(v ~= 1));
end
fprintf('RSPEC-SMOKE [checks %d, not as expected %d%s]: %s\n', ...
    numel(v), sum(v ~= 1), list, word);
end


function [ok, whole] = do_old(R, REF, out)
%DO_OLD  The patched code with every switch at its old value; the stage log is on.
%  ok: the gates that hold for any part of the rows of run A0. whole: the text
%  gate of T-63 on both files, which needs every row, and the rule gate, which
%  has to say FAIL because the old rules accept failed searches.
P = logged_params('snr', 1000);
P.dump_stages = true;
t0 = tic;
run_monte_carlo_paperC(P, 'snr', R.snr, R.n_mc, out);
fprintf('RSPEC-TIME old switches: %.1f s for %d points of %d trials\n', ...
    toc(t0), numel(R.snr), R.n_mc);
F = files_of(out, 'snr');
[~, ~, points] = points_of(R, 'a', P);
ok = rspec_gate('points',   'G-OLD-POINTS',   F.stages, points, 1000, R.n_mc);
ok = rspec_gate('switches', 'G-OLD-SWITCHES', F.stages, [0, 0, 1, 0, 0, 0, 0]) && ok;
ok = rspec_gate('subset',   'G-OLD-ROWS', F.trials, REF.a0_trials, numel(R.snr) * R.n_mc) && ok;
whole = t63_g3_gate(F.trials, REF.a0_trials, 'trials', [numel(R.snr), R.n_mc]);
whole = t63_g3_gate(F.sweep,  REF.a0_sweep,  'sweep',  [numel(R.snr), 5]) && whole;
whole = ~rspec_gate('rules', 'G-RULES on the old rules, must read FAIL:', ...
                    F.stages, 'c1_', limits_of(P), true) && whole;
end


function ok = do_part(R, REF, sweep, base, out, tag)
%DO_PART  One sweep over one block of scenes, then its gates and side files.
lab = sprintf('%s%d', sweep, base);
E   = struct();                                   % files of the part before it
if sweep == 'a' && base == 1000
    E = files_of(done_folder(R, 'old'), 'snr');
elseif sweep == 'b'
    E = files_of(done_folder(R, sprintf('a%d', base)), 'snr');
elseif sweep == 'c'
    E = files_of(done_folder(R, sprintf('b%d', base)), 'bandwidth');
end
[P, codes]          = new_params(sweep, base, R.rule);
[type, vec, points] = points_of(R, sweep, P);
lim   = limits_of(P);
n_pt  = numel(vec);
n_row = n_pt * R.n_mc;

t0 = tic;
run_monte_carlo_paperC(P, type, vec, R.n_mc, out);
fprintf('RSPEC-TIME %s: %.1f s for %d points of %d trials\n', lab, toc(t0), n_pt, R.n_mc);
F = files_of(out, type);

ok = rspec_gate('points',   ['G-POINTS-', lab],   F.stages, points, base, R.n_mc);
ok = rspec_gate('switches', ['G-SWITCHES-', lab], F.stages, codes) && ok;
ok = rspec_gate('rules',    ['G-RULES-', lab],    F.stages, 'c1_', lim, true) && ok;
rspec_gate('filled', ['FLAG-FILLED-', lab], F.stages);          % a flag: stops nothing
switch sweep
    case 'a'
        ok    = rspec_gate('rules', ['G-RULES2-', lab], F.stages, 'c2_', lim, false) && ok;
        files = {F.stages};
        ref_b = '';
        if base == 1000
            files = {E.stages, F.stages};
            ref_b = REF.new4;
            ok = rspec_gate('equal', ['G-DLOMP-', lab], E.stages, {}, F.stages, {}, ...
                            {'B5_theta_deg', 'B5_r_m'}, n_row) && ok;
            ok = rspec_gate('method', ['G-DLOMP-SUM-', lab], F.sweep, E.sweep, ...
                            'WB-DL-OMP', n_pt) && ok;
            ok = rspec_gate('cta', ['G-CTA-REF-', lab], F.stages, REF.cta, n_row) && ok;
        end
        ok   = rspec_gate('scenes', ['G-SCENES-', lab], files, R.n_mc) && ok;
        Q    = run_comparator(P, vec, R.n_mc, F.trials, out, tag);
        ok   = Q.ok && ok;
        ok   = rspec_gate('cta', ['G-CTA-', lab], F.stages, Q.fn_trials, n_row) && ok;
        t0   = tic;
        ok   = rspec_bounds(P, vec, base, R.n_mc, F.stages, ref_b, ...
                            fullfile(out, sprintf('rspec_bounds_%s.csv', tag)), '') && ok;
        fprintf('RSPEC-TIME %s: bounds %.1f s\n', lab, toc(t0));
    case 'b'
        ok = rspec_gate('scenes', ['G-SCENES-', lab], {E.stages, F.stages}, R.n_mc) && ok;
        ok = rspec_gate('equal', ['G-MEET-', lab], E.stages, {'SNR_dB', 10}, ...
                        F.stages, {'B_hz', 400e6}, '*', R.n_mc) && ok;
        if base == 1000 && R.n_mc == 600
            rspec_gate('method', ['FLAG-DLOMP-PRINTED-', lab], F.sweep, REF.bw, ...
                       'WB-DL-OMP', n_pt);        % a flag: stops nothing
        end
    case 'c'
        ok = rspec_gate('scenes', ['G-SCENES-', lab], {E.stages, F.stages}, R.n_mc) && ok;
        ok = rspec_gate('equal', ['G-MEET-', lab], E.stages, {'B_hz', 400e6}, ...
                        F.stages, {'B_hz', 400e6}, '*', R.n_mc) && ok;
end
end


function Q = run_comparator(P, vec, n_mc, dump, out, tag)
%RUN_COMPARATOR  The comparator on the scenes of dump, with the settings of the
%  run of record: RUN_SHEET_CTA.md of paperC-lab.
pool = gcp('nocreate');
assert(~isempty(pool), 'there is no parallel pool; run the path block again.');
cfg  = struct('stage', 'RUN', 'npar', pool.NumWorkers, 'N_CAND', 6, 'K_COARSE', 8, ...
              'setup_expect', {{'1.0631', '4.2525', '0.117578', '1.88125'}});
Q    = ctA_sweep_paperC(P, vec, n_mc, dump, out, tag, cfg);
end


function ok = do_stats(R, sweep, bases, out, tag)
%DO_STATS  The tables of one sweep over the blocks of scenes bases.
[P, codes]   = new_params(sweep, bases(1), R.rule);
[type, ~, ~] = points_of(R, sweep, P);
n  = numel(bases);
st = cell(1, n);
sw = cell(1, n);
bo = {};
ok = true;
for i = 1:n
    lab   = sprintf('%s%d', sweep, bases(i));
    F     = files_of(done_folder(R, lab), type);
    st{i} = F.stages;
    sw{i} = F.sweep;
    if sweep == 'a'
        bo{i} = F.bounds; %#ok<AGROW>
    end
    ok = rspec_gate('switches', ['G-SWITCHES-', lab], F.stages, codes) && ok;
end
ok = rspec_stats(sweep, st, sw, bo, [P.u_min, P.u_max], ...
    fullfile(out, sprintf('rspec_stats_%s_%s.csv', sweep, tag)), R.nboot, R.boot_seed) && ok;
end


% =========================================================================
%  PARAMETERS
% =========================================================================
function P = logged_params(mode, base)
%LOGGED_PARAMS  The struct P of the logged runs: the expressions of
%  RUN_SHEET_T63.md L408-419 of paperC-lab. No RSPEC switch is set.
P = setup_production_P_v4(mode, 'full');
if ~isfield(P, 'r_RD')
    P.r_RD = 2 * ((P.M - 1) * P.d_ant)^2 / P.lambda_c;
end
P.r_hi_fac = 0.20;
P.u_min    = 1 / (P.r_hi_fac * P.r_RD * P.u_margin);
P.u_max    = 1 / (P.r_lo_fac * P.r_RD / P.u_margin);
P.use_riviello_snr_axis = false;
P.use_quadriga_channel  = false;
P.dump_trials  = true;
P.mc_seed_base = base;
end


function [P, codes] = new_params(sweep, base, rule)
%NEW_PARAMS  The repaired chain for the sweep 'a', 'b' or 'c'. codes are the
%  values expected in the sw_ columns of its stage file.
mode = 'bandwidth';
if sweep == 'a'
    mode = 'snr';
end
P = logged_params(mode, base);
P.bpd_atoms         = 'direct';                   % R-1
P.psomp_norm        = 'per_tone';                 % R-2
P.clkl_rules        = 'v2';                       % R-3
P.clkl_range_rule   = rule;                       % R-4, a decision of the author
P.bw_fixed_Ks       = 0;                          % R-6
P.clkl_second_start = 'none';                     % R-7
P.clkl_loop_scan    = true;                       % R-7, variant (ii) of T-64
P.dump_stages       = true;                       % R-8
if sweep == 'a'
    P.clkl_second_start = 'music';
elseif sweep == 'c'
    P.bw_fixed_Ks = 16;
end
codes = [1, 1, 2, find(strcmp(rule, {'free', 'box', 'start'})) - 1, ...
         P.bw_fixed_Ks, double(sweep == 'a'), 1];
end


function [type, vec, points] = points_of(R, sweep, P)
%POINTS_OF  Sweep type and values for run_monte_carlo_paperC.m, and the rows
%  [sweep_value, SNR_dB, B_hz, K_s] that its stage file has to hold.
if sweep == 'a'
    type   = 'snr';
    vec    = R.snr;
    points = [vec(:), vec(:), repmat([P.B, P.K_s], numel(vec), 1)];
else
    type  = 'bandwidth';
    vec   = R.bw;
    tones = vec(:) / 25e6;
    if sweep == 'c'
        tones(:) = 16;
    end
    points = [vec(:), repmat(P.snr_fixed, numel(vec), 1), vec(:), tones];
end
end


function lim = limits_of(P)
%LIMITS_OF  The range box [m] and the u box [1/m] of the driver.
lim = [P.r_lo_fac * P.r_RD, P.r_hi_fac * P.r_RD, P.u_min, P.u_max];
end


% =========================================================================
%  CHECKS OF THE SMOKE STAGE
% =========================================================================
function ok = can_be_read(names)
%CAN_BE_READ  Every changed or new file is accepted by the parser.
n_bad = 0;
for i = 1:numel(names)
    n_in  = -1;
    n_msg = 0;
    n_syn = 0;
    txt   = 'read';
    try
        n_in  = nargin(names{i});                 % loads the file
        m     = checkcode(which(names{i}));
        n_msg = numel(m);
        for j = 1:n_msg
            t     = lower(m(j).message);
            n_syn = n_syn + double(contains(t, 'parse error') || contains(t, 'invalid syntax'));
        end
    catch ME
        txt   = strrep(ME.message, char(10), ' ');
        n_syn = n_syn + 1;
    end
    fprintf('G-PARSE [%s: inputs %d, messages of the analyzer %d, syntax errors %d, %s]\n', ...
        names{i}, n_in, n_msg, n_syn, txt);
    n_bad = n_bad + double(n_syn > 0);
end
ok   = (n_bad == 0);
word = 'FAIL';
if ok
    word = 'PASS';
end
fprintf('G-PARSE [files %d, files with a syntax error %d]: %s\n', numel(names), n_bad, word);
end


function tf = is_refused(P, out, name)
%IS_REFUSED  True if the switches of P are refused and no file is written.
tf  = false;
txt = 'accepted';
try
    run_monte_carlo_paperC(P, 'snr', 10, 1, out);
catch ME
    tf  = contains(ME.message, 'rspec_switches');
    txt = ME.message;
end
d    = dir(out);
tf   = tf && all([d.isdir]);
word = 'FAIL';
if tf
    word = 'PASS';
end
fprintf('G-REFUSED [P.%s: %s]: %s\n', name, txt, word);
end


% =========================================================================
%  FOLDERS AND FILES
% =========================================================================
function out = new_folder(R, name, attempt)
%NEW_FOLDER  The folder of a stage or part; one that holds files is refused.
if attempt > 1
    name = sprintf('%s_t%d', name, attempt);
end
out = fullfile(R.root, [R.prefix, name]);
if ~isfolder(out)
    mkdir(out);
end
d = dir(out);
assert(all([d.isdir]), 'the folder %s holds files already.', out);
end


function out = done_folder(R, name)
%DONE_FOLDER  The folder of the attempt that passed.
for k = 1:9
    out = fullfile(R.root, [R.prefix, name]);
    if k > 1
        out = sprintf('%s_t%d', out, k);
    end
    if ~isempty(dir(fullfile(out, 'rspec_passed_*.txt')))
        return
    end
end
error('rspec_campaign: %s has not passed yet; it has to run first.', name);
end


function mark_passed(out, name, tag, rule)
%MARK_PASSED  The file that lets the next stage start.
fid = fopen(fullfile(out, sprintf('rspec_passed_%s_%s.txt', name, tag)), 'w');
assert(fid ~= -1, 'cannot write into %s.', out);
fprintf(fid, 'RSPEC %s passed, tag %s, range rule %s\n', name, tag, rule);
fclose(fid);
end


function F = files_of(folder, type)
%FILES_OF  The files of one call; type is 'snr' or 'bandwidth'.
F = struct('sweep',  one_file(folder, ['mc_', type, '_sweep_*.csv']), ...
           'trials', one_file(folder, ['mc_', type, '_trials_*.csv']), ...
           'stages', one_file(folder, ['mc_', type, '_stages_*.csv']), ...
           'cta', '', 'bounds', '');
if ~isempty(dir(fullfile(folder, 'rspec_bounds_*.csv')))
    F.cta    = one_file(folder, 'ctA_trials_*.csv');
    F.bounds = one_file(folder, 'rspec_bounds_*.csv');
end
end


function f = one_file(folder, pattern)
d = dir(fullfile(folder, pattern));
assert(numel(d) == 1, 'the folder %s holds %d files %s, expected 1.', folder, numel(d), pattern);
f = fullfile(folder, d(1).name);
end
