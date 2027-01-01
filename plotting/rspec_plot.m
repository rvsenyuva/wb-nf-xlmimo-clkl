function passed = rspec_plot(stats_dir, out_dir)
%RSPEC_PLOT  Draws Figs. 1 to 3 (range and angle error against SNR, range NMSE
%  against bandwidth) from three stored statistics tables.
%
%  passed = rspec_plot(stats_dir, out_dir)
%
%  stats_dir  folder that holds the three tables listed below
%  out_dir    existing folder that receives the three PDF files
%  passed     true if every check passed and the three files were written
%
%  Drawn:
%    Fig. 1  RMSE of range against SNR, logarithmic axis: WB-BPD, WB-P-SOMP,
%            WB-CL-KL, WB-DL-OMP, the MUSIC-type comparator, the full-array CRB
%            (observation x) and the compressed-domain CRB (observation y)
%    Fig. 2  NMSE of range against bandwidth, two panels: WB-BPD, WB-P-SOMP,
%            WB-CL-KL, WB-DL-OMP
%    Fig. 3  RMSE of angle against SNR, logarithmic axis: the curves of Fig. 1
%  The compressed-domain CRB is not a bound for WB-CL-KL as implemented.
%  The 95 percent intervals that the tables also hold are not drawn.
%
%  Tables read (their SHA-256 are checked before anything is drawn):
%    rspec_stats_a_20261228_222732.csv   Figs. 1 and 3
%    rspec_stats_b_20261228_222732.csv   Fig. 2, panel (a)
%    rspec_stats_c_20261228_222732.csv   Fig. 2, panel (b)
%  Scenes: only the rows with scenes = all are read. Each of these rows is over
%  2400 scenes, which is checked.
%
%  Nothing is computed here: every plotted number is a number of a table. The
%  only operation on a value is the change of the bandwidth unit from Hz to MHz.
%
%  Files written into out_dir: rspec_fig8a_rmse_r_snr.pdf,
%  rspec_fig8b_nmse_r_bw.pdf and rspec_fig9a_rmse_theta_snr.pdf. An existing
%  file is never overwritten.
%
%  Base product only; written for release R2025b.
%  Origin: paperC-lab, sessions/2027-01-01_PLOT, after DECISIONS_PLOT.md.

if nargin ~= 2 || ~ischar(stats_dir) || isempty(stats_dir) || ~ischar(out_dir) || isempty(out_dir)
    error('rspec_plot:usage', 'rspec_plot(stats_dir, out_dir): two non-empty character vectors are required.');
end
passed = false;

% the three tables, their SHA-256, and the names of the three output files
STATS_FILE = {'rspec_stats_a_20261228_222732.csv', ...
              'rspec_stats_b_20261228_222732.csv', ...
              'rspec_stats_c_20261228_222732.csv'};
STATS_SHA  = {'811961cb464061546d3ad9196282b72d624f3ecc8a370af77541c489105d6a91', ...
              'ffc8bedcac2fbc809158e82e03aba6a84a6a637652978d973ac7366951e33ee8', ...
              '74551874a1d456a2207bd36cd91363a8dba074bae214193e9e1e0a2ab8c4a719'};
PDF_BASE   = {'fig8a_rmse_r_snr', 'fig8b_nmse_r_bw', 'fig9a_rmse_theta_snr'};

% the curves, as the column 'curve' of the tables names them
BW_CURVES  = {'WB-BPD', 'WB-P-SOMP', 'WB-CL-KL', 'WB-DL-OMP'};
SNR_CURVES = {'WB-BPD', 'WB-P-SOMP', 'WB-CL-KL', 'WB-DL-OMP', ...
              'comparator', 'full-array CRB', 'trial-matched CRB'};

% fixed y windows; a value outside its window stops the program
YWIN_R     = [1e-3 1];      % Fig. 1, m
YWIN_NMSE  = [-50 -10];     % Fig. 2, dB, both panels
YWIN_THETA = [2e-4 1];      % Fig. 3, deg

% =========================================================================
%  Checks: output folder, output files, SHA-256 of the tables
% =========================================================================
res = false(1, 0);
res(end + 1) = loc_check(isfolder(out_dir), ['output folder exists: ' out_dir]);
out_file = cell(1, 3);
for i = 1:3
    out_file{i} = fullfile(out_dir, ['rspec_' PDF_BASE{i} '.pdf']);
    res(end + 1) = loc_check(~isfile(out_file{i}), ['no file yet at ' out_file{i}]);
end
in_file = cell(1, 3);
for i = 1:3
    in_file{i} = fullfile(stats_dir, STATS_FILE{i});
    ok = isfile(in_file{i}) && strcmp(loc_sha256(in_file{i}), STATS_SHA{i});
    res(end + 1) = loc_check(ok, ['SHA-256 of ' in_file{i}]);
end
if ~all(res)
    fprintf('RSPEC_PLOT VERDICT: FAIL\n');
    return
end

% =========================================================================
%  Checks: the columns, found by name in the header line
% =========================================================================
NEED = {'curve', 'scenes', 'n_scenes', 'n_used', 'SNR_dB', 'B_hz', ...
        'theta_rms_deg', 'r_rms_m', 'nmse_r_dB'};
hdr  = cell(1, 3);
body = cell(1, 3);
for i = 1:3
    [hdr{i}, body{i}] = loc_read_table(in_file{i});
    ok = true;
    for j = 1:numel(NEED)
        ok = ok && sum(strcmp(hdr{i}, NEED{j})) == 1;
    end
    res(end + 1) = loc_check(ok, ['each column used stands once in the header of ' STATS_FILE{i}]);
end
if ~all(res)
    fprintf('RSPEC_PLOT VERDICT: FAIL\n');
    return
end

% =========================================================================
%  Checks: the rows and values of every curve of every panel
% =========================================================================
[snr_r, y_r, res_1] = loc_panel(hdr{1}, body{1}, SNR_CURVES, 'SNR_dB', 'r_rms_m', 13, YWIN_R, true, 'Fig. 1');
[bw_a, y_a, res_2a] = loc_panel(hdr{2}, body{2}, BW_CURVES, 'B_hz', 'nmse_r_dB', 8, YWIN_NMSE, false, 'Fig. 2 (a)');
[bw_b, y_b, res_2b] = loc_panel(hdr{3}, body{3}, BW_CURVES, 'B_hz', 'nmse_r_dB', 8, YWIN_NMSE, false, 'Fig. 2 (b)');
[snr_t, y_t, res_3] = loc_panel(hdr{1}, body{1}, SNR_CURVES, 'SNR_dB', 'theta_rms_deg', 13, YWIN_THETA, true, 'Fig. 3');
res = [res, res_1, res_2a, res_2b, res_3];
if ~all(res)
    fprintf('RSPEC_PLOT VERDICT: FAIL\n');
    return
end

% =========================================================================
%  Drawing: all three figures first, then the three files
% =========================================================================
fig = gobjects(1, 3);
fig(1) = loc_figure1(snr_r, y_r, YWIN_R);
fig(2) = loc_figure2(bw_a / 1e6, y_a, bw_b / 1e6, y_b, YWIN_NMSE);   % Hz -> MHz
fig(3) = loc_figure3(snr_t, y_t, YWIN_THETA);
for i = 1:3
    print(fig(i), '-dpdf', '-painters', out_file{i});
    fprintf('rspec_plot: wrote %s\n', out_file{i});
end
passed = true;
fprintf('RSPEC_PLOT VERDICT: PASS (3 figures, %d checks)\n', numel(res));
end

% =========================================================================
%  One function a figure
% =========================================================================
function fig = loc_figure1(snr, y, ywin)
% Fig. 1: RMSE of range. WB-P-SOMP carries its markers on the points of WB-CL-KL.
fig = loc_snr_figure(snr, y, ywin, 'RMSE$_r$ [m]', 1:3:numel(snr));
end

function fig = loc_figure2(bw_a, y_a, bw_b, y_b, ywin)
% Fig. 2: range NMSE against bandwidth (MHz), two panels side by side, one
% legend in one row below both. Positions are in centimeters.
FIG_W = 16.4;
FIG_H = 6.6;
fig = loc_new_figure(FIG_W, FIG_H);
[ax_a, h] = loc_bw_panel(fig, [1.35 1.65 6.65 4.70], bw_a, y_a, ywin, '(a)');
loc_bw_panel(fig, [9.55 1.65 6.65 4.70], bw_b, y_b, ywin, '(b)');
% the legend belongs to the left axes and is centered under the whole figure
leg = legend(ax_a, h, {'WB-BPD', 'WB-P-SOMP', 'WB-CL-KL', 'WB-DL-OMP'}, ...
    'Interpreter', 'latex', ...
    'FontSize',    7.15, ...
    'NumColumns',  4, ...
    'Box',         'on', ...
    'Units',       'centimeters');
drawnow;
leg_w = leg.Position(3);
leg_h = leg.Position(4);
leg.Position = [(FIG_W - leg_w) / 2, 0.10, leg_w, leg_h];
end

function fig = loc_figure3(snr, y, ywin)
% Fig. 3: RMSE of angle. WB-P-SOMP carries its markers on points of its own.
fig = loc_snr_figure(snr, y, ywin, 'RMSE$_\theta$ [deg]', 3:3:numel(snr));
end

% =========================================================================
%  Shared helpers
% =========================================================================
function fig = loc_snr_figure(snr, y, ywin, ylab, idx_psomp)
% one column figure, error against SNR; the columns of y are WB-BPD,
% WB-P-SOMP, WB-CL-KL, WB-DL-OMP, comparator, full-array CRB, compressed CRB
st = loc_style();
n_pts = numel(snr);
fig = loc_new_figure(8.8, 8.5);
ax = axes('Parent', fig, ...
          'Units', 'normalized', ...
          'Position', [0.13 0.37 0.84 0.59]);
hold(ax, 'on');
h = gobjects(1, 8);
% WB-BPD: markers on the points between those of WB-CL-KL, so that the two
% curves can be told apart where they meet
h(1) = semilogy(ax, snr, y(:, 1), '-o', ...
    'Color', st.c_bpd, 'LineWidth', st.lw_std, ...
    'MarkerSize', st.ms_std, 'MarkerFaceColor', 'none', ...
    'MarkerEdgeColor', st.c_bpd, 'MarkerIndices', 2:3:n_pts);
h(2) = semilogy(ax, snr, y(:, 2), '-s', ...
    'Color', st.c_somp, 'LineWidth', st.lw_std, ...
    'MarkerSize', st.ms_std, 'MarkerFaceColor', st.c_somp, ...
    'MarkerEdgeColor', st.c_somp, 'MarkerIndices', idx_psomp);
h(3) = semilogy(ax, snr, y(:, 3), '-d', ...
    'Color', st.c_clkl, 'LineWidth', st.lw_clkl, ...
    'MarkerSize', st.ms_clkl, 'MarkerFaceColor', st.c_clkl, ...
    'MarkerEdgeColor', st.c_clkl, 'MarkerIndices', 1:3:n_pts);
h(4) = semilogy(ax, snr, y(:, 4), '-^', ...
    'Color', st.c_dlomp, 'LineWidth', st.lw_std, ...
    'MarkerSize', st.ms_std, 'MarkerFaceColor', 'none', ...
    'MarkerEdgeColor', st.c_dlomp, 'MarkerIndices', 1:3:n_pts);
h(5) = semilogy(ax, snr, y(:, 5), '-v', ...
    'Color', st.c_music, 'LineWidth', st.lw_std, ...
    'MarkerSize', st.ms_std, 'MarkerFaceColor', 'none', ...
    'MarkerEdgeColor', st.c_music, 'MarkerIndices', 1:3:n_pts);
h(6) = semilogy(ax, snr, y(:, 6), '--', ...
    'Color', st.c_crb, 'LineWidth', st.lw_crb);
h(7) = semilogy(ax, snr, y(:, 7), '-.', ...
    'Color', st.c_crb, 'LineWidth', st.lw_crb);
% an empty line object (no line, no marker, no data) whose legend row carries the note
h(8) = plot(ax, NaN, NaN, 'LineStyle', 'none', 'Marker', 'none');
hold(ax, 'off');

% the SNR axis over all 13 points, with 1 dB of margin at each end
ax.XLim   = [-6 26];
ax.XTick  = -5:5:25;
ax.YScale = 'log';
ax.YLim   = ywin;
loc_axes_style(ax, 8);
xlabel(ax, 'SNR [dB]', 'Interpreter', 'latex', 'FontSize', 9);
ylabel(ax, ylab, 'Interpreter', 'latex', 'FontSize', 9);

leg = legend(ax, h, ...
    {'WB-BPD', 'WB-P-SOMP', 'WB-CL-KL', 'WB-DL-OMP', 'MUSIC-type', ...
     'full-array CRB (observation x)', ...
     'compressed-domain CRB (observation y);', ...
     'not a bound for WB-CL-KL as implemented'}, ...
    'Interpreter', 'latex', ...
    'FontSize',    6.5, ...
    'NumColumns',  1, ...
    'Box',         'on', ...
    'Units',       'normalized');

% the legend below the axes; the axes give up height if it does not fit
drawnow;
ax_pos = ax.Position;
leg_h  = leg.Position(4);
gap    = 0.10;
if ax_pos(2) - gap - leg_h < 0.01
    ax.Position = [ax_pos(1), 0.01 + leg_h + gap, ax_pos(3), ax_pos(2) + ax_pos(4) - (0.01 + leg_h + gap)];
    ax_pos = ax.Position;
end
leg_bottom = max(ax_pos(2) - gap - leg_h, 0.01);
leg.Position = [ax_pos(1), leg_bottom, ax_pos(3), leg_h];
end

function [ax, h] = loc_bw_panel(fig, pos, bw, y, ywin, letter)
% one panel of Fig. 2; the columns of y are WB-BPD, WB-P-SOMP, WB-CL-KL,
% WB-DL-OMP. Text is a tenth larger than in the one column figures.
st = loc_style();
n_pts = numel(bw);
ax = axes('Parent', fig, ...
          'Units', 'centimeters', ...
          'Position', pos);
hold(ax, 'on');
h = gobjects(1, 4);
% WB-CL-KL and WB-BPD carry their markers on alternate points, so that the two
% curves can be told apart where they meet
h(1) = plot(ax, bw, y(:, 1), '-o', ...
    'Color', st.c_bpd, 'LineWidth', st.lw_std, ...
    'MarkerSize', st.ms_std, 'MarkerFaceColor', 'none', ...
    'MarkerEdgeColor', st.c_bpd, 'MarkerIndices', 2:2:n_pts);
h(2) = plot(ax, bw, y(:, 2), '-s', ...
    'Color', st.c_somp, 'LineWidth', st.lw_std, ...
    'MarkerSize', st.ms_std, 'MarkerFaceColor', st.c_somp, ...
    'MarkerEdgeColor', st.c_somp, 'MarkerIndices', 1:n_pts);
h(3) = plot(ax, bw, y(:, 3), '-d', ...
    'Color', st.c_clkl, 'LineWidth', st.lw_clkl, ...
    'MarkerSize', st.ms_clkl, 'MarkerFaceColor', st.c_clkl, ...
    'MarkerEdgeColor', st.c_clkl, 'MarkerIndices', 1:2:n_pts);
h(4) = plot(ax, bw, y(:, 4), '-^', ...
    'Color', st.c_dlomp, 'LineWidth', st.lw_std, ...
    'MarkerSize', st.ms_std, 'MarkerFaceColor', 'none', ...
    'MarkerEdgeColor', st.c_dlomp, 'MarkerIndices', 1:n_pts);
hold(ax, 'off');

ax.XLim   = [50 850];
ax.XTick  = 100:100:800;
ax.YScale = 'linear';
ax.YLim   = ywin;
loc_axes_style(ax, 8.8);
xlabel(ax, '$B$ [MHz]', 'Interpreter', 'latex', 'FontSize', 9.9);
ylabel(ax, 'NMSE$_r$ [dB]', 'Interpreter', 'latex', 'FontSize', 9.9);
text(ax, 0.02, 0.97, letter, 'Units', 'normalized', ...
    'Interpreter', 'latex', 'FontSize', 9.9, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
end

function st = loc_style()
% colors, line widths and marker sizes
st.c_bpd   = [0.0000 0.4470 0.7410];   % blue
st.c_somp  = [0.8500 0.3250 0.0980];   % orange
st.c_clkl  = [0.6350 0.0780 0.1840];   % crimson
st.c_dlomp = [0.4660 0.6740 0.1880];   % green
st.c_music = [0.4940 0.1840 0.5560];   % purple
st.c_crb   = [0.0000 0.0000 0.0000];   % black
st.lw_std  = 1.5;
st.lw_clkl = 2.0;
st.lw_crb  = 1.0;
st.ms_std  = 8;
st.ms_clkl = 9;
end

function fig = loc_new_figure(fig_w, fig_h)
% a figure whose paper is the figure itself; sizes in centimeters
fig = figure('Units', 'centimeters', ...
             'Position', [2 2 fig_w fig_h], ...
             'PaperUnits', 'centimeters', ...
             'PaperSize',  [fig_w fig_h], ...
             'PaperPosition', [0 0 fig_w fig_h], ...
             'Color', 'w');
end

function loc_axes_style(ax, font_size)
% font, ticks, box and grid of an axes
ax.FontSize = font_size;
ax.FontName = 'Times New Roman';
ax.TickLabelInterpreter = 'latex';
ax.XMinorTick = 'off';
ax.YMinorTick = 'on';
ax.Box = 'on';
grid(ax, 'on');
ax.GridAlpha = 0.25;
ax.GridLineStyle = ':';
end

function ok = loc_check(ok, txt)
% prints one line for one check
if ok
    fprintf('PASS %s\n', txt);
else
    fprintf('FAIL %s\n', txt);
end
end

function [x, y, res] = loc_panel(hdr, body, curves, xname, yname, n_pts, ywin, islog, tag)
% the rows with scenes = all of every curve of one panel, in the order of the
% file, with their checks; x is common to the curves, y holds one column a curve
N_SCENES = 2400;
i_curve  = loc_colname(hdr, 'curve');
i_scenes = loc_colname(hdr, 'scenes');
i_nsc    = loc_colname(hdr, 'n_scenes');
i_nus    = loc_colname(hdr, 'n_used');
i_x      = loc_colname(hdr, xname);
i_y      = loc_colname(hdr, yname);
x = [];
y = nan(n_pts, numel(curves));
res = false(1, numel(curves));
for k = 1:numel(curves)
    sel = strcmp(body(:, i_curve), curves{k}) & strcmp(body(:, i_scenes), 'all');
    xk  = str2double(body(sel, i_x));
    yk  = str2double(body(sel, i_y));
    nsc = str2double(body(sel, i_nsc));
    nus = str2double(body(sel, i_nus));
    why = '';
    if numel(xk) ~= n_pts
        why = sprintf('%d rows, %d required', numel(xk), n_pts);
    elseif ~all(isfinite(xk)) || ~all(diff(xk) > 0)
        why = 'x is not ascending with each value once';
    elseif ~isempty(x) && ~isequal(xk, x)
        why = 'x differs from that of the first curve of the panel';
    elseif ~all(nsc == N_SCENES) || ~all(nus == N_SCENES)
        why = sprintf('n_scenes or n_used is not %d', N_SCENES);
    elseif ~all(isfinite(yk))
        why = 'a value is not finite';
    elseif islog && ~all(yk > 0)
        why = 'a value is not positive on a logarithmic axis';
    elseif ~all(yk >= ywin(1) & yk <= ywin(2))
        why = 'a value lies outside the y window';
    end
    if isempty(why)
        if isempty(x)
            x = xk;
        end
        y(:, k) = yk;
        msg = sprintf('%d rows, %s ascending from %g to %g, %d scenes, %s inside [%g, %g]', ...
            n_pts, xname, xk(1), xk(end), N_SCENES, yname, ywin(1), ywin(2));
    else
        msg = why;
    end
    res(k) = loc_check(isempty(why), sprintf('%s, %s: %s', tag, curves{k}, msg));
end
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
    assert(st == 0, 'rspec_plot: no way to hash %s', f);
    h = lower(regexprep(regexp(out, '[0-9a-fA-F ]{64,}', 'match', 'once'), '\s', ''));
end
end

function [hdr, body] = loc_read_table(path)
% a CSV table read as text: one header line, then the rows; the fields of a
% row are split at commas outside double quotes
txt = fileread(path);
L = regexp(txt, '\r?\n', 'split');
L = L(~cellfun(@isempty, L));
hdr = loc_split_csv_line(L{1});
body = cell(numel(L) - 1, numel(hdr));
for i = 2:numel(L)
    f = loc_split_csv_line(L{i});
    if numel(f) ~= numel(hdr)
        error('rspec_plot:csv', '%s: row %d has %d fields, the header has %d.', path, i, numel(f), numel(hdr));
    end
    body(i - 1, :) = f;
end
end

function f = loc_split_csv_line(s)
% the fields of one CSV line; a double-quoted field may hold commas and doubled quotes
f = {};
cur = '';
inq = false;
i = 1;
n = numel(s);
while i <= n
    c = s(i);
    if inq
        if c == '"'
            if i < n && s(i + 1) == '"'
                cur(end + 1) = '"';
                i = i + 1;
            else
                inq = false;
            end
        else
            cur(end + 1) = c;
        end
    else
        if c == '"'
            inq = true;
        elseif c == ','
            f{end + 1} = cur;
            cur = '';
        else
            cur(end + 1) = c;
        end
    end
    i = i + 1;
end
f{end + 1} = cur;
end

function j = loc_colname(hdr, name)
% the index of the one column whose name is name
k = find(strcmp(hdr, name));
if numel(k) ~= 1
    error('rspec_plot:col', 'column %s: %d found, one required.', name, numel(k));
end
j = k;
end
