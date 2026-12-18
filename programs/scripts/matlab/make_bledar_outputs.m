function make_bledar_outputs(root)
%MAKE_BLEDAR_OUTPUTS Paper tables and figures of the BLEDAR model test with
%   GNSS aiding (run_bledar_models.sh): 3-sigma growth in the GNSS outages
%   for the six models (GTSAM, Brossard, Ours, Van Loan, LIEKF, ESKF).
%   make_bledar_outputs()       uses /Volumes/T9/TAES/bledar_models_v2
%   make_bledar_outputs(root)   uses another result folder
%
%   Reads root/hz<rate>_t<t0>_len<len>/<model>.csv and writes:
%     root/summary.tsv: for each case and model, the 3-sigma at the outage
%       start and end (horizontal and down position, horizontal velocity,
%       yaw) and the position error at the end;
%     root/paper/tables/bledar_gnss_hz<rate>.tex: the longest outage of each
%       window;
%     root/paper/figures/bledar_gnss_growth_hz<rate>.{pdf,png}: 3-sigma and
%       error over the longest outage of each window;
%     root/paper/figures/bledar_gnss_ratio.{pdf,png}: 3-sigma at the outage
%       end over Van Loan, against the outage length;
%   and, for the runs without outage (root/hz<rate>_full, FULL=1):
%     root/paper/tables/bledar_gnss_full_hz<rate>.tex: from T_STATS s, the
%       RMSE, the median 3-sigma and the fraction of samples with the error
%       outside 3-sigma;
%     root/paper/tables/bledar_gnss_dune_hz<rate>.tex: from T_STATS s, the
%       RMS difference to DUNE of the velocity and attitude and the fraction
%       of samples with the difference outside 3-sigma;
%     root/paper/tables/bledar_gnss_pos_hz<rate>.tex: horizontal and down
%       position RMSE and mean NEES (diagonal N and E), over the flight from
%       T_STATS s and inside the longest outages (three windows pooled);
%     root/paper/figures/bledar_gnss_full_hz<rate>.{pdf,png}: 3-sigma of
%       each model and the error of Ours over the flight.
%   Errors: position against RTK (run_bledar); velocity and attitude
%   against the DUNE autopilot (RTK has no velocity or attitude), with the
%   DUNE yaw offset removed as in plot_bledar_ml.m. DUNE is an estimate, not
%   ground truth: its roll and pitch differ from ours by about 1 deg.
%   Then copy to Overleaf with sync_sims_to_overleaf.sh bledar.
if nargin < 1, root = '/Volumes/T9/TAES/bledar_models_v2'; end
set(0, 'DefaultFigureVisible', 'off');
M = struct('key', {'gtsam', 'brossard', 'ours', 'vanloan', 'liekf', 'eskf'}, ...
           'label', {'GTSAM', 'Brossard', 'Ours', 'Van Loan', 'LIEKF', 'ESKF'}, ...
           'style', {'-', '-', '--', ':', '-', '--'});
phase = containers.Map({815, 1050, 1110}, {'descent', 'hover', 'manoeuvre'});
dune = read_dune();

[S, data] = summarise(root, M, dune);
writetable(S, fullfile(root, 'summary.tsv'), 'FileType', 'text', 'Delimiter', '\t');
fprintf('wrote %s\n', fullfile(root, 'summary.tsv'));
tables = fullfile(root, 'paper', 'tables');
figures = fullfile(root, 'paper', 'figures');
for hz = unique(S.hz)'
    write_table(S(S.hz == hz, :), hz, M, phase, tables);
    plot_growth(data, S(S.hz == hz, :), hz, M, phase, ...
                fullfile(figures, sprintf('bledar_gnss_growth_hz%d', hz)));
end
plot_ratio(S, M, fullfile(figures, 'bledar_gnss_ratio'));
for c = dir(fullfile(root, 'hz*_full'))'
    hz = sscanf(c.name, 'hz%d');
    F = cell(1, numel(M));
    for k = 1:numel(M)
        F{k} = vs_dune(readtable(fullfile(root, c.name, [M(k).key '.csv'])), dune);
    end
    write_full_table(F, hz, M, tables);
    write_dune_table(F, hz, M, tables);
    write_pos_table(F, data, S(S.hz == hz, :), hz, M, tables);
    plot_full(F, M, fullfile(figures, sprintf('bledar_gnss_full_hz%d', hz)));
end
fprintf('Done. Paper files in %s; copy them with sync_sims_to_overleaf.sh bledar.\n', root);
end

% ------------------------------------------------------------------------
function ref = read_dune()
%READ_DUNE DUNE autopilot state (export_dune_state.m, SentiBoard time), with
%   the constant DUNE yaw offset of +2.31 deg removed (plot_bledar_ml.m).
D = readtable(['/Users/ghms/ws/ntnu/parnav/ieee_fusion_cs_df_data/aiding_proper/' ...
               'dune_state.csv']);
ref = struct('t', D.time, 'vel_n', D.vn, 'vel_e', D.ve, 'vel_d', D.vd, ...
             'roll', D.roll, 'pitch', D.pitch, 'yaw', unwrap(D.yaw) - deg2rad(2.31));
end

function d = vs_dune(d, ref)
%VS_DUNE Put estimate - DUNE in the velocity and attitude error columns
%   (zero in the run_bledar output: RTK has no velocity or attitude). NaN
%   outside the DUNE time span.
for c = {'vel_n', 'vel_e', 'vel_d'}
    d.(strrep(c{1}, '_', '_err_')) = d.(c{1}) - interp1(ref.t, ref.(c{1}), d.t, 'linear', NaN);
end
for c = {'roll', 'pitch', 'yaw'}
    d.(['att_err_' c{1}]) = angle(exp(1i * (d.(c{1}) - ...
        interp1(ref.t, ref.(c{1}), d.t, 'linear', NaN))));
end
end

function [S, data] = summarise(root, M, dune)
cases = dir(fullfile(root, 'hz*_t*_len*'));
S = table();
data = containers.Map();
for c = cases'
    tok = str2double(regexp(c.name, 'hz(\d+)_t(\d+)_len(\d+)', 'tokens', 'once'));
    [hz, t0, len] = deal(tok(1), tok(2), tok(3));
    for m = M
        d = vs_dune(readtable(fullfile(root, c.name, [m.key '.csv'])), dune);
        data(sprintf('%d_%d_%d_%s', hz, t0, len, m.key)) = d;
        a = quant(d(find(d.t < t0, 1, 'last'), :));
        b = quant(d(find(d.t < t0 + len, 1, 'last'), :));
        S = [S; table(hz, t0, len, string(m.key), a.pos_h, a.pos_d, a.vel_h, a.yaw, ...
            b.pos_h, b.pos_d, b.vel_h, b.roll, b.yaw, b.err_h, b.err_d, b.err_vh, ...
            b.err_roll, b.err_yaw, 'VariableNames', ...
            {'hz', 't0', 'len', 'model', 'pos_h_start', 'pos_d_start', 'vel_h_start', ...
             'yaw_start', 'pos_h_end', 'pos_d_end', 'vel_h_end', 'roll_end', 'yaw_end', ...
             'err_h_end', 'err_d_end', 'err_vh_end', 'err_roll_end', 'err_yaw_end'})]; %#ok<AGROW>
    end
end
end

function q = quant(r)
%QUANT 3-sigma (horizontal and down; angles in deg) and errors of one row:
%   position against RTK, velocity and attitude against DUNE (vs_dune).
q.pos_h = hypot(r.sig3_pos_n, r.sig3_pos_e);  q.pos_d = r.sig3_pos_d;
q.vel_h = hypot(r.sig3_vel_n, r.sig3_vel_e);  q.yaw = rad2deg(r.sig3_yaw);
q.roll = rad2deg(r.sig3_roll);
q.err_h = hypot(r.pos_err_n, r.pos_err_e);    q.err_d = abs(r.pos_err_d);
q.err_vh = hypot(r.vel_err_n, r.vel_err_e);
q.err_roll = abs(rad2deg(r.att_err_roll));    q.err_yaw = abs(rad2deg(r.att_err_yaw));
end

function write_table(S, hz, M, phase, folder)
%WRITE_TABLE The longest outage of each window: a row group for each window.
len = max(S.len);
cols = {'pos_h_start', 'pos_h_end', 'pos_d_end', 'err_h_end', 'err_d_end', ...
        'vel_h_end', 'err_vh_end', 'roll_end', 'err_roll_end', 'yaw_end', 'err_yaw_end'};
fmts = {'%.2f', '%.0f', '%.1f', '%.1f', '%.2f', '%.1f', '%.2f', '%.2f', '%.2f', '%.2f', '%.2f'};
header = {['Window & Model & $3\sigma_{p,h}$ start & $3\sigma_{p,h}$ & $3\sigma_{p,d}$ & ' ...
           '$e_{p,h}$ & $e_{p,d}$ & $3\sigma_{v,h}$ & $e_{v,h}$ & $3\sigma_\phi$ & $e_\phi$ & ' ...
           '$3\sigma_\psi$ & $e_\psi$ \\']
          ' & & [m] & [m] & [m] & [m] & [m] & [m/s] & [m/s] & [deg] & [deg] & [deg] & [deg] \\'};
body = {};
wins = unique(S.t0)';
for w = wins
    if w ~= wins(1), body{end + 1} = '\midrule'; end %#ok<AGROW>
    for k = 1:numel(M)
        r = S(S.t0 == w & S.len == len & S.model == M(k).key, :);
        cells = cellfun(@(c, f) sprintf(f, r.(c)), cols, fmts, 'UniformOutput', false);
        first = '';
        if k == 1
            first = sprintf('\\multirow{%d}{*}{%d s (%s)}', numel(M), w, phase(w));
        end
        body{end + 1} = [strjoin([{first, M(k).label}, cells], ' & ') ' \\']; %#ok<AGROW>
    end
end
caption = sprintf(['BLEDAR flight with GNSS aiding, IMU at %d Hz, one %d s GNSS outage ' ...
    'in each window: horizontal position $3\\sigma$ before the outage, and at its end ' ...
    'the $3\\sigma$ and the absolute error of the horizontal and down position (against ' ...
    'RTK), the horizontal velocity, the roll and the yaw (against the DUNE autopilot ' ...
    'estimate, which is not ground truth).'], hz, len);
tex_write(folder, sprintf('bledar_gnss_hz%d.tex', hz), tex_table(caption, ...
    sprintf('tab:bledar_gnss_hz%d', hz), ['ll' repmat('c', 1, numel(cols))], header, body, true));
end

function plot_growth(data, S, hz, M, phase, base)
%PLOT_GROWTH Rows: windows; columns: horizontal position, horizontal
%   velocity and yaw: 3-sigma of each model and the absolute error of Ours
%   (position against RTK, velocity and yaw against DUNE).
P = pp_style();
len = max(S.len);
wins = unique(S.t0)';
[fig, tl] = pp_figure(P, numel(wins), 3, P.fig_width, 260 * numel(wins));
h = gobjects(1, numel(M) + 1);
for i = 1:numel(wins)
    t0 = wins(i);
    ax = gobjects(1, 3);
    for j = 1:3
        ax(j) = nexttile(tl);
        pp_axes(ax(j), P);
    end
    for k = 1:numel(M)
        d = data(sprintf('%d_%d_%d_%s', hz, t0, len, M(k).key));
        d = d(d.t >= t0 - 5 & d.t <= t0 + len + 5, :);
        q = quant(d);
        y = {q.pos_h, q.vel_h, q.yaw};
        c = pp_line_color(P, M(k).label, k);
        for j = 1:3
            [tt, yy] = pp_decimate(d.t - t0, y{j}, P.max_points);
            h(k) = plot(ax(j), tt, yy, M(k).style, 'Color', c, 'LineWidth', P.line_w_main);
        end
    end
    d = data(sprintf('%d_%d_%d_ours', hz, t0, len));
    d = d(d.t >= t0 - 5 & d.t <= t0 + len + 5, :);
    q = quant(d);
    y = {max(q.err_h, 1e-3), max(q.err_vh, 1e-3), q.err_yaw};
    for j = 1:3
        [tt, yy] = pp_decimate(d.t - t0, y{j}, P.max_points);
        h(end) = plot(ax(j), tt, yy, 'k-', 'LineWidth', P.line_w_sigma);
    end
    set(ax(1:2), 'YScale', 'log');
    set(ax(1), 'YLim', [0.1 3000], 'YTick', 10.^(-1:3));
    set(ax(2), 'YLim', [0.01 100], 'YTick', 10.^(-2:2));
    for j = 1:3
        pp_shade_outages(ax(j), [0 len], P);
    end
    ylabel(ax(1), sprintf('%d s (%s)', t0, phase(t0)), 'Interpreter', 'latex');
    if i == 1
        title(ax(1), 'Hor. position: $3\sigma$, error [m]', 'Interpreter', 'latex');
        title(ax(2), 'Hor. velocity: $3\sigma$, error [m/s]', 'Interpreter', 'latex');
        title(ax(3), 'Yaw: $3\sigma$, error [deg]', 'Interpreter', 'latex');
    end
    if i == numel(wins)
        for j = 1:3
            xlabel(ax(j), 'Time from outage start [s]', 'Interpreter', 'latex');
        end
    end
end
pp_legend(tl, h, [{M.label}, {'$|$error$|$ (Ours; RTK, DUNE)'}], P, numel(h));
pp_export(fig, base);
end

function plot_ratio(S, M, base)
%PLOT_RATIO 3-sigma at the outage end over Van Loan (mean of the windows),
%   against the outage length; rows: IMU rates.
P = pp_style();
rates = sort(unique(S.hz), 'descend')';
keys = {'pos_h_end', 'vel_h_end', 'yaw_end'};
names = {'Hor. position', 'Hor. velocity', 'Yaw'};
[fig, tl] = pp_figure(P, numel(rates), 3, P.fig_width, 280 * numel(rates));
h = gobjects(1, numel(M));
for i = 1:numel(rates)
    R = S(S.hz == rates(i), :);
    ref = R(R.model == "vanloan", :);
    lens = unique(R.len)';
    for j = 1:3
        ax = nexttile(tl);
        pp_axes(ax, P);
        for k = 1:numel(M)
            r = zeros(size(lens));
            for n = 1:numel(lens)
                a = sortrows(R(R.model == M(k).key & R.len == lens(n), :), 't0');
                b = sortrows(ref(ref.len == lens(n), :), 't0');
                r(n) = mean(a.(keys{j}) ./ b.(keys{j}));
            end
            h(k) = plot(ax, lens, r, [M(k).style 'o'], 'MarkerSize', 4, ...
                        'Color', pp_line_color(P, M(k).label, k), 'LineWidth', P.line_w_main);
        end
        if i == 1
            title(ax, names{j}, 'Interpreter', 'latex');
        end
        if j == 1
            ylabel(ax, sprintf('%d Hz: mean $\\sigma/\\sigma_\\mathrm{VL}$', rates(i)), ...
                   'Interpreter', 'latex');
        end
        if i == numel(rates)
            xlabel(ax, 'Outage length [s]', 'Interpreter', 'latex');
        end
    end
end
pp_legend(tl, h, {M.label}, P, numel(h));
pp_export(fig, base);
end

function t = t_stats()
%T_STATS Start of the full-run statistics [s] (take-off at about 250 s).
t = 300;
end

function write_full_table(F, hz, M, folder)
%WRITE_FULL_TABLE RMSE, median 3-sigma and the fraction of samples outside
%   3-sigma, from t_stats(), for each model.
header = {['Model & RMSE$_{p,h}$ & RMSE$_{p,d}$ & $3\sigma_{p,h}$ & $3\sigma_{p,d}$ & ' ...
           '$3\sigma_{v,h}$ & $3\sigma_\psi$ & out$_{p,n}$ & out$_{p,e}$ & out$_{p,d}$ \\']
          ' & [m] & [m] & [m] & [m] & [m/s] & [deg] & [\%] & [\%] & [\%] \\'};
body = cell(numel(M), 1);
for k = 1:numel(M)
    d = F{k}(F{k}.t >= t_stats(), :);
    q = quant(d);
    out = @(e, s) 100 * mean(abs(d.(e)) > d.(s));
    v = [sqrt(mean(q.err_h .^ 2)), sqrt(mean(q.err_d .^ 2)), median(q.pos_h), ...
         median(q.pos_d), median(q.vel_h), median(q.yaw), out('pos_err_n', 'sig3_pos_n'), ...
         out('pos_err_e', 'sig3_pos_e'), out('pos_err_d', 'sig3_pos_d')];
    body{k} = [strjoin([{M(k).label}, compose('%.2f', v)], ' & ') ' \\'];
end
caption = sprintf(['BLEDAR flight with GNSS aiding and no outage, IMU at %d Hz, from ' ...
    '%d s: RMSE of the horizontal and down position against RTK, median $3\\sigma$, ' ...
    'and the fraction of samples with the position error outside $3\\sigma$.'], hz, t_stats());
tex_write(folder, sprintf('bledar_gnss_full_hz%d.tex', hz), tex_table(caption, ...
    sprintf('tab:bledar_gnss_full_hz%d', hz), 'lccccccccc', header, body, true));
end

function write_dune_table(F, hz, M, folder)
%WRITE_DUNE_TABLE Velocity and attitude against DUNE, from t_stats(): RMS
%   difference and the fraction of samples with the difference outside
%   3-sigma, for each model.
ax = {'vel_err_n', 'sig3_vel_n'; 'vel_err_e', 'sig3_vel_e'; 'vel_err_d', 'sig3_vel_d'; ...
      'att_err_roll', 'sig3_roll'; 'att_err_pitch', 'sig3_pitch'; 'att_err_yaw', 'sig3_yaw'};
scale = [1 1 1 180 / pi 180 / pi 180 / pi];
header = {['Model & \multicolumn{6}{c}{RMS difference to DUNE} & ' ...
           '\multicolumn{6}{c}{Outside $3\sigma$ [\%]} \\']
          '\cmidrule(lr){2-7} \cmidrule(lr){8-13}'
          [' & $v_n$ & $v_e$ & $v_d$ & $\phi$ & $\theta$ & $\psi$ & ' ...
           '$v_n$ & $v_e$ & $v_d$ & $\phi$ & $\theta$ & $\psi$ \\']
          ' & [m/s] & [m/s] & [m/s] & [deg] & [deg] & [deg] & & & & & & \\'};
body = cell(numel(M), 1);
for k = 1:numel(M)
    d = F{k}(F{k}.t >= t_stats(), :);
    rms = zeros(1, 6);  out = zeros(1, 6);
    for a = 1:6
        e = d.(ax{a, 1});
        rms(a) = scale(a) * sqrt(mean(e .^ 2, 'omitnan'));
        out(a) = 100 * mean(abs(e(~isnan(e))) > d.(ax{a, 2})(~isnan(e)));
    end
    body{k} = [strjoin([{M(k).label}, compose('%.2f', rms), compose('%.1f', out)], ' & ') ' \\'];
end
caption = sprintf(['BLEDAR flight with GNSS aiding and no outage, IMU at %d Hz, from ' ...
    '%d s: velocity and attitude against the DUNE autopilot estimate (DUNE yaw offset ' ...
    'of 2.31$^\\circ$ removed). DUNE is not ground truth: its roll and pitch differ ' ...
    'from ours by about 1$^\\circ$, so the attitude values are only indicative.'], hz, t_stats());
tex_write(folder, sprintf('bledar_gnss_dune_hz%d.tex', hz), tex_table(caption, ...
    sprintf('tab:bledar_gnss_dune_hz%d', hz), ['l' repmat('c', 1, 12)], header, body, true));
end

function plot_full(F, M, base)
%PLOT_FULL 3-sigma of each model over the flight: horizontal and down
%   position and velocity, roll and yaw; with the absolute error of Ours
%   (position against RTK, velocity and attitude against DUNE).
P = pp_style();
names = {'Hor. position [m]', 'Down position [m]', 'Hor. velocity [m/s]', ...
         'Down velocity [m/s]', 'Roll [deg]', 'Yaw [deg]'};
sig = @(d) {hypot(d.sig3_pos_n, d.sig3_pos_e), d.sig3_pos_d, hypot(d.sig3_vel_n, d.sig3_vel_e), ...
            d.sig3_vel_d, rad2deg(d.sig3_roll), rad2deg(d.sig3_yaw)};
err = @(d) {hypot(d.pos_err_n, d.pos_err_e), abs(d.pos_err_d), hypot(d.vel_err_n, d.vel_err_e), ...
            abs(d.vel_err_d), abs(rad2deg(d.att_err_roll)), abs(rad2deg(d.att_err_yaw))};
[fig, tl] = pp_figure(P, 3, 2, P.fig_width, 780);
h = gobjects(1, numel(M) + 1);
ours = F{strcmp({M.key}, 'ours')};
e = err(ours);
for j = 1:6
    ax = nexttile(tl);
    pp_axes(ax, P, names{j});
    for k = 1:numel(M)
        s = sig(F{k});
        [tt, yy] = pp_decimate(F{k}.t, s{j}, P.max_points);
        h(k) = plot(ax, tt, yy, M(k).style, 'Color', pp_line_color(P, M(k).label, k), ...
                    'LineWidth', P.line_w_main);
    end
    if j <= 2
        [tt, yy] = pp_decimate(ours.t, max(e{j}, 1e-3), P.max_points);
        set(ax, 'YScale', 'log', 'YLim', [1e-3 10], 'YTick', 10.^(-3:1));
    else
        [tt, yy] = pp_decimate(ours.t, e{j}, P.max_points);
        ylim(ax, [0 inf]);
    end
    h(end) = plot(ax, tt, yy, 'k-', 'LineWidth', P.line_w_sigma);
    xlim(ax, [ours.t(1) ours.t(end)]);
    if j > 4, xlabel(ax, 'Time [s]', 'Interpreter', 'latex'); end
end
pp_legend(tl, h, [strcat({M.label}, ' $3\sigma$'), ...
                  {'$|$error$|$ (Ours; position: RTK, rest: DUNE)'}], P, 4);
pp_export(fig, base);
end

function write_pos_table(F, data, S, hz, M, folder)
%WRITE_POS_TABLE Horizontal and down position RMSE (against RTK) and mean
%   NEES for each model: over the flight without outage from t_stats(), and
%   inside the longest outage of each window (the windows pooled). NEES
%   from the per-axis 3-sigma: NEES_h = (e_n/s_n)^2 + (e_e/s_e)^2 (2 dof,
%   the N-E correlation ignored), NEES_d = (e_d/s_d)^2 (1 dof).
len = max(S.len);
wins = unique(S.t0)';
body = cell(numel(M), 1);
for k = 1:numel(M)
    d = F{k}(F{k}.t >= t_stats(), :);
    o = cell(1, numel(wins));
    for i = 1:numel(wins)
        w = data(sprintf('%d_%d_%d_%s', hz, wins(i), len, M(k).key));
        o{i} = w(w.t >= wins(i) & w.t < wins(i) + len, :);
    end
    v = [pos_stats(d), pos_stats(vertcat(o{:}))];
    body{k} = [strjoin([{M(k).label}, compose('%.2f', v)], ' & ') ' \\'];
end
header = {['Model & \multicolumn{4}{c}{Flight from ' sprintf('%d', t_stats()) ' s} & ' ...
           '\multicolumn{4}{c}{' sprintf('%d', len) ' s outages} \\']
          '\cmidrule(lr){2-5} \cmidrule(lr){6-9}'
          [' & RMSE$_h$ [m] & RMSE$_d$ [m] & NEES$_h$ & NEES$_d$ & ' ...
           'RMSE$_h$ [m] & RMSE$_d$ [m] & NEES$_h$ & NEES$_d$ \\']};
caption = sprintf(['BLEDAR flight with GNSS aiding, IMU at %d Hz: horizontal and down ' ...
    'position RMSE against RTK and mean NEES, over the flight without outage and inside ' ...
    'the %d s GNSS outages (the %d windows pooled). NEES from the per-axis covariance ' ...
    '(N-E correlation ignored); expected value 2 (horizontal) and 1 (down).'], ...
    hz, len, numel(wins));
tex_write(folder, sprintf('bledar_gnss_pos_hz%d.tex', hz), tex_table(caption, ...
    sprintf('tab:bledar_gnss_pos_hz%d', hz), 'lcccccccc', header, body, true));
end

function v = pos_stats(d)
%POS_STATS [RMSE_h RMSE_d NEES_h NEES_d] of the rows of d.
z = @(e, s3) (d.(e) ./ (d.(s3) / 3)) .^ 2;
v = [sqrt(mean(d.pos_err_n .^ 2 + d.pos_err_e .^ 2)), sqrt(mean(d.pos_err_d .^ 2)), ...
     mean(z('pos_err_n', 'sig3_pos_n') + z('pos_err_e', 'sig3_pos_e')), ...
     mean(z('pos_err_d', 'sig3_pos_d'))];
end
