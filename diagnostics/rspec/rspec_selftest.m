function ok = rspec_selftest(F, out_dir)
%RSPEC_SELFTEST  Every gate is shown a file with one wrong value (task RSPEC).
%
%  ok = rspec_selftest(F, out_dir)
%
%  For each planted error the gate reads the unchanged file first and has to
%  say PASS, then a copy with one wrong row (rspec_plant.m) and has to say FAIL.
%  The copies stay in out_dir. Fields of F:
%    a, b, c     stage files of the smoke calls of the sweeps (a), (b) and (c),
%                one block of scenes; b and c share the point of 400 MHz
%    a_sweep     sweep file of the smoke call of sweep (a)
%    old_dump    per-trial dump of the smoke call with the old switches
%    ref_dump    per-trial dump of run A0
%    cta         ctA_trials file of the scenes of a
%    points_a    n x 4: sweep_value, SNR_dB, B_hz, K_s of the rows of a
%    base, n_mc  block of scenes of a, b and c
%    n_old       number of rows of old_dump
%    sw_a        1 x 7: codes of the switches of a
%    lim         [r_lo, r_hi, u_min, u_max]
%
%  The gates of rspec_bounds.m and the groups of rspec_known.m have planted
%  calls of their own. No toolbox. Not run by the session that wrote it (N6).

n_pt  = size(F.points_a, 1);
n_a   = n_pt * F.n_mc;
row_b = first_row(F.c, 'B_hz', 400e6);
k400  = {'B_hz', 400e6};
g_points = @(l, f) rspec_gate('points',   l, f, F.points_a, F.base, F.n_mc);
g_switch = @(l, f) rspec_gate('switches', l, f, F.sw_a);
g_scenes = @(l, f) rspec_gate('scenes',   l, {F.a, f}, F.n_mc);
g_equal  = @(l, f) rspec_gate('equal',    l, F.b, k400, f, k400, '*', F.n_mc);
g_rules  = @(l, f) rspec_gate('rules',    l, f, 'c1_', F.lim, true);
g_cta    = @(l, f) rspec_gate('cta',      l, f, F.cta, n_a);
g_filled = @(l, f) rspec_gate('filled',   l, f);
g_method = @(l, f) rspec_gate('method',   l, F.a_sweep, f, 'WB-DL-OMP', n_pt);
g_subset = @(l, f) rspec_gate('subset',   l, f, F.ref_dump, F.n_old);
g_stats  = @(l, f) stats_call(l, f, F, out_dir);
r_dl  = first_row(F.a_sweep, 'method', 'WB-DL-OMP');
r_bpd = first_row(F.a_sweep, 'method', 'WB-BPD');

%        name                 file         row           changes                    gate
plants = { ...
    'seed',                   F.a,         2,            {'mc_seed', '#next'},       g_points; ...
    'switch code',            F.a,         2,            {'sw_range_rule', '9'},     g_switch; ...
    'scene',                  F.c,         F.n_mc + 2,   {'r_true_m', '#last'},      g_scenes; ...
    'WB-DL-OMP estimate',     F.c,         row_b,        {'B5_r_m', '#last'},        g_equal; ...
    'accepted search',        F.a,         1,            {'c1_ls_acc', '1'},         g_rules; ...
    'accepted in the screen', F.a,         1,            {'c1_ms_ls_acc', '1'},      g_rules; ...
    'box flag',               F.a,         1,            {'c1_ret_in_box', '0'},     g_rules; ...
    'returned range',         F.a,         1,            {'c1_ret_r_m', '8.5'},      g_rules; ...
    'selection',              F.a,         1,            {'c1_sel_box', '0'},        g_rules; ...
    'returned label',         F.a,         1,            {'c1_sel_ret', '0'},        g_rules; ...
    'zero power',             F.a,         1,            {'c1_zero_power', '1'; ...
                                                          'c1_sel_ret', '2.5'},      g_rules; ...
    'failed searches',        F.a,         1,            {'c1_ls_fail', '#next'},    g_rules; ...
    'comparator',             F.a,         2,            {'music_r_m', '#last'},     g_cta; ...
    'missing number',         F.a,         2,            {'c2_loop_r_m', 'NaN'},     g_filled; ...
    'summary of WB-DL-OMP',   F.a_sweep,   r_dl,         {'RMSE_r_m', '#last'},      g_method; ...
    'old chain',              F.old_dump,  2,            {'r_B4_m', '#last'},        g_subset; ...
    'summary of WB-BPD',      F.a_sweep,   r_bpd,        {'RMSE_r_m', '9'},          g_stats};
n_pl    = size(plants, 1);
n_right = 0;
for i = 1:n_pl
    name = plants{i, 1};
    gate = plants{i, 5};
    [~, stem, ext] = fileparts(plants{i, 2});
    file = fullfile(out_dir, sprintf('plant_%02d_%s%s', i, stem, ext));
    try
        good = gate(sprintf('unchanged, plant %d (%s)', i, name), plants{i, 2});
        rspec_plant(plants{i, 2}, file, plants{i, 3}, plants{i, 4});
        bad  = gate(sprintf('PLANT %d (%s), must read FAIL', i, name), file);
        n_right = n_right + double(good && ~bad);
    catch ME
        fprintf('plant %d (%s) not evaluated: %s\n', i, name, strrep(ME.message, char(10), ' '));
    end
end
ok   = (n_right == n_pl);
word = 'FAIL';
if ok
    word = 'PASS';
end
fprintf('RSPEC-SELFTEST [planted errors %d, unchanged file PASS and copy FAIL %d]: %s\n', ...
    n_pl, n_right, word);
end  % rspec_selftest


function tf = stats_call(label, sweep_csv, F, out_dir)
%STATS_CALL  The check of rspec_stats.m on one block; its line follows the label.
fprintf('%s:\n', label);
tf = rspec_stats('a', {F.a}, {sweep_csv}, {}, F.lim(3:4), ...
    fullfile(out_dir, 'plant_stats.csv'), 200, 1);
end


function r = first_row(file, col, value)
%FIRST_ROW  Number of the first data row whose column col holds value.
txt   = strrep(fileread(file), char(13), '');
lines = regexp(txt, '\n', 'split');
lines = lines(~cellfun(@isempty, lines));
names = regexp(lines{1}, ',', 'split');
j     = find(strcmp(names, col));
assert(numel(j) == 1, 'rspec_selftest: column %s does not stand exactly once in %s.', col, file);
for r = 1:numel(lines) - 1
    f = regexp(lines{r + 1}, ',', 'split');
    if (ischar(value) && strcmp(f{j}, value)) || (~ischar(value) && str2double(f{j}) == value)
        return
    end
end
error('rspec_selftest: no row of %s holds the value looked for in column %s.', file, col);
end
