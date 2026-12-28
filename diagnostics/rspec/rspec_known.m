function ok = rspec_known(P0, planted)
%RSPEC_KNOWN  Known answers of the changed code on inputs without noise (RSPEC).
%
%  ok = rspec_known(P0, planted)
%
%  P0       parameter struct of the SNR sweep as the run sheet builds it: 400
%           MHz, 16 tones, one path, range box set. The RSPEC switches in it are
%           not used.
%  planted  false: the test. true: the same groups with the switches exchanged
%           (old for new, new for old), so EVERY group must read FAIL; ok is
%           then true if none of them passed and none broke off.
%
%  The branches that a normal trial meets seldom or never are reached here on
%  purpose: zero power, a line search without a step, equal minima, a scan range
%  outside the box. Every input is a function of a seed; scene and combiner of
%  a seed are drawn in the order of wb_channel_gen_ofdm_nf.m (angle, range,
%  phases). No file is written and no Monte Carlo trial is run.
%
%  The expected values come from the C port of the chain (task RSPEC, program
%  rspec_known.c, P-CALC). They were chosen so that twenty relative
%  perturbations of size 1e-9 of every covariance entry changed none of them.
%
%  One verdict line per group, KA-1 to KA-9, then one for the whole call. ok is
%  true if all of them pass. No toolbox. Not run by the session that wrote it
%  (N6).

t0 = tic;
P0 = without_switches(P0);
P0.rspec_planted = logical(planted);              % read in this file only
names = {'zero power gives the start', ...
         'a line search without a step is not accepted', ...
         'equal minima give the start', ...
         'the three range rules', ...
         'WB-BPD, atoms scaled per tone', ...
         'WB-P-SOMP, score divided per tone', ...
         'the scan seeded from the main loop', ...
         'old values, logging and both rule sets agree', ...
         'undefined switch values are refused'};
groups = {@ka_zero_power, @ka_failed_search, @ka_equal_minima, @ka_range_rule, ...
          @ka_bpd_atoms, @ka_psomp_score, @ka_loop_scan, @ka_identity, @ka_refused};
n_pass = 0;
n_err  = 0;
head   = 'RSPEC-KNOWN';
if planted
    head = 'PLANT, must read FAIL: RSPEC-KNOWN';
end
for i = 1:numel(groups)
    f = groups{i};
    try
        c   = f(P0);                              % one logical entry per check
        tf  = ~isempty(c) && all(c);
        txt = sprintf('checks %d, wrong %d', numel(c), sum(~c));
        if ~tf && ~isempty(c)
            txt = sprintf('%s, first wrong check %d', txt, find(~c, 1));
        end
    catch ME
        tf  = false;
        txt = ['not evaluated: ', strrep(ME.message, char(10), ' ')];
        n_err = n_err + 1;
    end
    fprintf('%s KA-%d [%s; %s]: %s\n', head, i, names{i}, txt, verdict_word(tf));
    n_pass = n_pass + double(tf);
end
if planted
    ok = (n_pass == 0) && (n_err == 0);
    fprintf(['RSPEC-KNOWN-PLANTS [groups %d, groups that passed with the switches ' ...
        'exchanged %d, groups not evaluated %d]: %s\n'], ...
        numel(groups), n_pass, n_err, verdict_word(ok));
else
    ok = (n_pass == numel(groups));
    fprintf('RSPEC-KNOWN-ALL [groups %d, passed %d]: %s\n', numel(groups), n_pass, verdict_word(ok));
end
fprintf('RSPEC-KNOWN elapsed %.1f s\n', toc(t0));
end  % rspec_known


function word = verdict_word(tf)
word = 'FAIL';
if tf
    word = 'PASS';
end
end


% =========================================================================
%  THE GROUPS: each returns a row of logical values, one per check
% =========================================================================
function c = ka_zero_power(P)
%  R_k = W'W - 0.5 d_k d_k' / (d_k' (W'W)^-1 d_k): no positive power fits.
%        seed      scan angle [deg]  scan range [m]
T = [9100002, 46.1780104712, 2.3702459016; ...
     9100004, 40.9424083770, 2.7804807692; ...
     9100006, 57.0680628272, 2.2591406250];
c = [];
for i = 1:size(T, 1)
    [th0, r0, W] = scene(T(i, 1), P);
    G = W' * W;
    R = cell(P.K_s, 1);
    for k = 1:P.K_s
        d_k  = atom(th0, r0, k, W, P);
        A    = G - 0.5 * (d_k * d_k') / real(d_k' * (G \ d_k));
        R{k} = (A + A') / 2;
    end
    [e, q] = drive(R, W, th0, r0, P, 'v1', 'free');
    g      = q.stage;
    c = [c, e(3) == 0, g.zero_power == 1, g.n_min == 3, g.sel_ret == 1, ...
         same(e(1) * 180/pi, T(i, 2)), same(e(2), T(i, 3))]; %#ok<AGROW>
    form = {'box', 'start'};
    for j = 1:2
        [e, q] = drive(R, W, th0, r0, P, 'v2', form{j});
        g      = q.stage;
        c = [c, e(3) == 0, g.zero_power == 1, g.n_min == 3, g.sel_ret == 3, ...
             same(e(1), th0), same(e(2), r0), ...
             g.stop_code == 3, g.ls_fail == 1, g.ls_acc == 0, g.ms_ls_acc == 0]; %#ok<AGROW>
    end
end
end


function c = ka_failed_search(P)
%  With a decrease that no step can meet, every line search fails.
P.ls_sigma = 1e12;
seeds = [9100005, 9100011];
c = [];
for i = 1:2
    [th0, ~, W] = scene(seeds(i), P);
    R      = pair_cov(th0, 1.5, 25, W, P);
    [~, q] = drive(R, W, th0, 2.5, P, 'v1', 'free');
    g      = q.stage;
    c = [c, g.ls_fail >= 1, g.ls_acc == g.ls_fail, ...
         g.ms_ls_fail >= 4, g.ms_ls_acc == g.ms_ls_fail]; %#ok<AGROW>
    [e, q] = drive(R, W, th0, 2.5, P, 'v2', 'box');
    g      = q.stage;
    c = [c, g.ls_fail == 1, g.ls_acc == 0, g.ms_ls_fail == 4, g.ms_ls_acc == 0, ...
         g.stop_code == 3, q.n_iter == 1, ~q.converged, e(3) == 1, ...
         g.L_loop_end == g.L_loop_start]; %#ok<AGROW>
end
end


function c = ka_equal_minima(P)
%  Angle box and u box of the scan shrunk to the start: A, B and C are one point.
seeds = [9100001, 9100002];
c = [];
for i = 1:2
    [th0, r0, W] = scene(seeds(i), P);
    R = pair_cov(th0, r0, 25, W, P);
    Q = P;
    Q.theta_lo = th0;
    Q.theta_hi = th0;
    Q.u_min    = 1 / r0;
    Q.u_max    = 1 / r0;
    want = [1, 3, 3];
    rule = {'v1', 'free'; 'v2', 'box'; 'v2', 'start'};
    for j = 1:3
        [e, q] = drive(R, W, th0, r0, Q, rule{j, 1}, rule{j, 2});
        g      = q.stage;
        c = [c, g.n_min == 3, g.zero_power == 0, g.sel_free == 3, g.sel_box == 3, ...
             g.sel_start == 3, g.sel_ret == want(j), same(e(1), th0), same(e(2), r0)]; %#ok<AGROW>
    end
end
end


function c = ka_range_rule(P)
%  One path at the angle of the seed and the range r_d, 25 dB; the start has the
%  same angle and the range r_s. Labels: 1 = A, 2 = B, 3 = C.
%        seed     r_d  r_s  scan angle [deg] scan range [m] free box start
T = [9100025, 6.0, 4.0, 32.1465968586, 8.5050000000, 1, 3, 3; ...
     9100002, 6.0, 4.0, 52.8795811518, 4.3813636364, 1, 2, 2; ...
     9100041, 6.0, 4.0, 44.5026178010, 4.8195000000, 1, 3, 3; ...
     9100005, 1.5, 2.5, 34.4502617801, 2.1579850746, 1, 1, 3; ...
     9100018, 1.5, 2.5, 35.0785340314, 1.2464224138, 1, 1, 2; ...
     9100011, 1.5, 2.5, 34.8691099476, 2.6775000000, 2, 2, 2; ...
     9100010, 1.5, 2.5, 28.3769633508, 8.5050000000, 3, 3, 3];
box  = [P.r_lo_fac, P.r_hi_fac] * P.r_RD;
rule = {'v1', 'free'; 'v2', 'box'; 'v2', 'start'};
c = [];
for i = 1:size(T, 1)
    [th0, ~, W] = scene(T(i, 1), P);
    R    = pair_cov(th0, T(i, 2), 25, W, P);
    r_s  = T(i, 3);
    in   = double(T(i, 5) >= box(1) && T(i, 5) <= box(2));
    c_th = [T(i, 4), T(i, 4), th0 * 180/pi];      % the candidates A, B, C
    c_r  = [T(i, 5), r_s, r_s];
    for j = 1:3
        [e, q] = drive(R, W, th0, r_s, P, rule{j, 1}, rule{j, 2});
        g      = q.stage;
        s      = T(i, 5 + j);
        c = [c, same(g.scan_theta_deg, T(i, 4)), same(g.scan_r_m, T(i, 5)), ...
             g.A_in_box == in, g.start_in_box == 1, ...
             g.sel_free == T(i, 6), g.sel_box == T(i, 7), g.sel_start == T(i, 8), ...
             g.sel_ret == s, same(e(1) * 180/pi, c_th(s)), same(e(2), c_r(s))]; %#ok<AGROW>
    end
end
end


function c = ka_bpd_atoms(P)
%  One path at a node of the grid, 800 MHz and 16 tones, one snapshot.
%     node (angle, range)   node that the look-up form returns
T = [  1,   1,    1,   1; ...
     128, 128,  128, 128; ...
      40,  90,   40,  90; ...
     100,  20,  100,  20; ...
      64, 127,   64, 128];
P    = at_bandwidth(P, 800e6, 16);
s_lo = sin(P.theta_lo);
s_hi = sin(P.theta_hi);
box  = [P.r_lo_fac, P.r_hi_fac] * P.r_RD;
c = [];
for i = 1:size(T, 1)
    th = asin(s_lo + (T(i, 1) - 1) * (s_hi - s_lo) / (P.G_theta - 1));
    r  = box(1) + (T(i, 2) - 1) * (box(2) - box(1)) / (P.G_r - 1);
    X  = zeros(P.M, 1, P.K_s);
    for k = 1:P.K_s
        X(:, 1, k) = sqrt(P.M) * wb_nf_fresnel_steer(th, 1 / r, P.alpha_k_vec(k), P);
    end
    P.bpd_atoms = exchanged(P, 'direct', 'lookup');
    [th_e, r_e, ~, q] = bpd_baseline(X, P);
    c = [c, q.na_picked(1) == T(i, 1), q.nd_picked(1) == T(i, 2), ...
         same(th_e(1), th), same(r_e(1), r)]; %#ok<AGROW>
    P.bpd_atoms = exchanged(P, 'lookup', 'direct');
    [~, ~, ~, q] = bpd_baseline(X, P);
    c = [c, q.na_picked(1) == T(i, 3), q.nd_picked(1) == T(i, 4)]; %#ok<AGROW>
end
end


function c = ka_psomp_score(P)
%  One path at an atom of the grid, no noise, 800 MHz and 16 tones.
%     atom   atom that the undivided score returns with the two combiners
T = [   1,     2,    1; ...
      200,   196, 1022; ...
      517,   529,  670; ...
      780,   783,  784; ...
     1024,  1022, 1022];
P = at_bandwidth(P, 800e6, 16);
c = [];
for j = 1:2
    [th0, r0, W] = scene(9100000 + j, P);
    [~, ~, q]    = wb_psomp(pair_cov(th0, r0, Inf, W, P), W, P);
    th = q.theta_all;
    r  = q.r_all;
    c  = [c, q.Q_total == 1024]; %#ok<AGROW>
    for i = 1:size(T, 1)
        s = T(i, 1);
        R = pair_cov(th(s), r(s), Inf, W, P);
        P.psomp_norm = exchanged(P, 'per_tone', 'none');
        [th_e, r_e, q] = wb_psomp(R, W, P);
        c = [c, q.selected(1) == s, same(th_e(1), th(s)), same(r_e(1), r(s))]; %#ok<AGROW>
        P.psomp_norm = exchanged(P, 'none', 'per_tone');
        [~, ~, q] = wb_psomp(R, W, P);
        c = [c, q.selected(1) == T(i, 1 + j)]; %#ok<AGROW>
    end
end
end


function c = ka_loop_scan(P)
%  The scan seeded from the end of the main loop (variant (ii) of T-64).
P.clkl_loop_scan = ~P.rspec_planted;
[th0, ~, W] = scene(9100041, P);
R      = pair_cov(th0, 6.0, 25, W, P);
[~, q] = drive(R, W, th0, 4.0, P, 'v2', 'box');
g      = q.stage;                                 % the loop has left the start
c = [same(g.scan_theta_deg,  44.5026178010), same(g.scan_r_m,  4.8195000000), ...
     same(g.lscan_theta_deg, 44.7120418848), same(g.lscan_r_m, 8.5050000000), ...
     isfinite(g.L_A_lscan), isfinite(g.L_B_lscan)];
P.ls_sigma        = 1e12;                         % the loop stays at the start:
P.use_multi_start = false;                        % both scans are one scan
seeds = [9100005, 9100012];
for i = 1:2
    [th0, ~, W] = scene(seeds(i), P);
    R      = pair_cov(th0, 1.5, 25, W, P);
    [~, q] = drive(R, W, th0, 2.5, P, 'v2', 'box');
    g      = q.stage;
    c = [c, g.lscan_theta_deg == g.scan_theta_deg, g.lscan_r_m == g.scan_r_m, ...
         abs(g.L_A_lscan - g.L_A) <= 1e-9 * abs(g.L_A), ...
         abs(g.L_B_lscan - g.L_B) <= 1e-9 * abs(g.L_B)]; %#ok<AGROW>
end
end


function c = ka_identity(P)
%  P comes without any RSPEC switch: that call is the one of the old code. In
%  these two inputs no line search fails, so both rule sets run the same loop.
%  Planted: the first call gets a covariance that differs by 1e-9.
seeds = [9100005, 9100011];
c = [];
for i = 1:2
    [th0, ~, W] = scene(seeds(i), P);
    R = pair_cov(th0, 1.5, 25, W, P);
    R0    = R;
    R0{1} = R{1} * (1 + 1e-9 * double(P.rspec_planted));
    [th, r, p, N0, q0] = wb_clkl_driver(R0, W, th0, 2.5, 1, P);
    [e1, q1] = drive(R, W, th0, 2.5, P, 'v1', 'free');
    [e2, q2] = drive(R, W, th0, 2.5, P, 'v2', 'box');
    Q = P;
    Q.clkl_rules      = 'v2';
    Q.clkl_range_rule = 'box';
    [th3, r3, p3, N3, q3] = wb_clkl_driver(R, W, th0, 2.5, 1, Q);
    c = [c, isequal([th, r, p, N0], e1), isequal(q0.L_PhaseD, q1.L_PhaseD), ...
         isequal(q0.L_hist, q1.L_hist), isequal([th3, r3, p3, N3], e2), ...
         ~isfield(q0, 'stage'), ~isfield(q3, 'stage'), ...
         q1.stage.ls_fail == 0, q1.stage.ms_ls_fail == 0, ...
         isequal(q1.L_PhaseD, q2.L_PhaseD), isequal(q1.L_hist, q2.L_hist)]; %#ok<AGROW>
end
end


function c = ka_refused(P)
%  A value that is not defined, or a pair of values that do not go together.
%  Planted: values that are defined.
[th0, r0, W] = scene(9100005, P);
R = pair_cov(th0, r0, 25, W, P);
X = ones(P.M, 1, P.K_s);
Q = P;
Q.clkl_rules      = 'v1';
Q.clkl_range_rule = exchanged(P, 'box', 'free');
c = refused(@() wb_clkl_driver(R, W, th0, r0, 1, Q), 'goes with');
Q.clkl_rules      = 'v2';
Q.clkl_range_rule = exchanged(P, 'free', 'box');
c = [c, refused(@() wb_clkl_driver(R, W, th0, r0, 1, Q), 'goes with')];
Q.clkl_rules      = exchanged(P, 'v3', 'v2');
Q.clkl_range_rule = 'box';
c = [c, refused(@() wb_clkl_driver(R, W, th0, r0, 1, Q), 'clkl_rules')];
Q = P;
Q.bpd_atoms = exchanged(P, 'Direct', 'direct');
c = [c, refused(@() bpd_baseline(X, Q), 'bpd_atoms')];
Q = P;
Q.psomp_norm = exchanged(P, 'after_sum', 'none');
c = [c, refused(@() wb_psomp(R, W, Q), 'psomp_norm')];
end


% =========================================================================
%  HELPERS
% =========================================================================
function [e, info] = drive(R, W, th0, r0, P, rules, form)
%DRIVE  One call with the stage log; e = [angle rad, range m, power, noise level].
%  Planted: 'v1' runs in the place of 'v2' and the other way round.
if P.rspec_planted
    if strcmp(rules, 'v1')
        rules = 'v2';
        form  = 'box';
    else
        rules = 'v1';
        form  = 'free';
    end
end
P.clkl_rules      = rules;
P.clkl_range_rule = form;
P.dump_stages     = true;
[th, r, p, N0, info] = wb_clkl_driver(R, W, th0, r0, 1, P);
e = [th, r, p, N0];
end


function v = exchanged(P, v, other)
%EXCHANGED  The value v; the other one in the planted call.
if P.rspec_planted
    v = other;
end
end


function P = without_switches(P)
%WITHOUT_SWITCHES  P without any RSPEC switch, so that the defaults act.
f = {'bpd_atoms', 'psomp_norm', 'clkl_rules', 'clkl_range_rule', 'bw_fixed_Ks', ...
     'clkl_second_start', 'clkl_loop_scan', 'dump_stages'};
for i = 1:numel(f)
    if isfield(P, f{i})
        P = rmfield(P, f{i});
    end
end
end


function P = at_bandwidth(P, B, K_s)
%AT_BANDWIDTH  The tones of a point of the bandwidth sweep of the producer.
P.B           = B;
P.K_s         = K_s;
P.Delta_f     = P.B / P.K_s;
P.k_indices   = (-(P.K_s/2) : (P.K_s/2 - 1)).';
P.alpha_k_vec = 1 + P.k_indices * P.Delta_f / P.fc;
P.K           = P.K_s;
end


function [th, r, W] = scene(seed, P)
%SCENE  Angle [rad], range [m] and combiner of a seed, in the generator's order.
rng(seed, 'twister');
box = [P.r_lo_fac, P.r_hi_fac] * P.r_RD;
th  = P.theta_lo + (P.theta_hi - P.theta_lo) * rand(1, 1);
r   = box(1) + (box(2) - box(1)) * rand(1, 1);
phi = 2*pi * rand(P.M, P.N_RF);
W   = (1/sqrt(P.M)) * exp(1j * phi);
end


function d_k = atom(th, r, k, W, P)
%ATOM  Compressed atom of the pair (th, r) at tone k.
d_k = W' * (sqrt(P.M) * wb_nf_fresnel_steer(th, 1 / r, P.alpha_k_vec(k), P));
end


function R = pair_cov(th, r, snr_dB, W, P)
%PAIR_COV  Covariance of one path of power 1 per tone; snr_dB = Inf: no noise.
R = cell(P.K_s, 1);
for k = 1:P.K_s
    d_k  = atom(th, r, k, W, P);
    A    = d_k * d_k' + 10^(-snr_dB / 10) * (W' * W);
    R{k} = (A + A') / 2;
end
end


function tf = same(x, y)
%SAME  Equal to 1e-8 in the unit given (deg, rad or m); nodes are far coarser.
tf = abs(x - y) <= 1e-8;
end


function tf = refused(f, word)
%REFUSED  True if the call raises an error whose message holds the word.
tf = false;
try
    f();
catch ME
    tf = contains(ME.message, word);
end
end
