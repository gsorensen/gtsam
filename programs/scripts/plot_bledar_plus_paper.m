% plot_bledar_plus_paper.m
% Paper figures and the RMSE table of run_bledar_plus (2026-11-03 data set,
% T9), with the RTK GNSS as the reference.
%
% Reference:
%   position  RTK (moving-base antenna, carrSoln fixed). The estimate is
%             moved to the antenna: p + R_nb l_rear.
%   yaw       RTK dual-antenna heading (an offset of about 3.3 deg to the
%             IMU yaw is not removed). The estimate gives the heading of
%             R_nb b (b = baseline rear -> front in body), as HeadingFactor.
%   roll, pitch  DUNE (the RTK has no roll or pitch).
%
% Output (<root>/paper):
%   figures/bledar_plus_locators.pdf       locators and RTK track, F2 and F4
%                                          (single column)
%   figures/bledar_plus_dop.pdf            HDOP and VDOP, F2, F4, F5 (single
%                                          column)
%   figures/bledar_plus_f<G>_<mode>_err.pdf  error and +-3 sigma, position
%                                          and attitude (double column)
%   figures/bledar_plus_f<G>_err_all.pdf   the same, all cases of group G
%                                          in one figure (double column)
%   tables/bledar_plus_rmse_rtk.tex        RMSE after the handover
% Online calibration of the CS reflectors (flight 4, results/f4_bcn):
%   figures/bledar_plus_f4_bcn_err.pdf     error and +-3 sigma: estimated
%                                          vs surveyed reflectors (double)
%   figures/bledar_plus_f4_bcn_pos.pdf     reflector position error and
%                                          +-3 sigma over time (double)
%   figures/bledar_plus_f4_bcn_plan.pdf    plan view: survey, initial guess
%                                          and final estimate (single column)
%   tables/bledar_plus_bcn_pos.tex         reflector survey, initial guess
%                                          (trilateration) and final estimate
%   tables/bledar_plus_bcn_rmse.tex        navigation RMSE of the three runs
%
% Input: <root>/data/f<F>/*.csv (export_t9_estimation.m) and
% <root>/results/f<F>/est_<mode>.csv (run_bledar_plus.sh).
% Usage: matlab -batch plot_bledar_plus_paper   (root: env ROOT or T9 default)

clear; close all;
root = getenv('ROOT'); if isempty(root); root = '/Volumes/T9/bledar_plus'; end
fig_dir = fullfile(root, 'paper', 'figures'); tab_dir = fullfile(root, 'paper', 'tables');
if ~isfolder(fig_dir); mkdir(fig_dir); end
if ~isfolder(tab_dir); mkdir(tab_dir); end

colour_palette = [
    hex2rgb('#009e73'); % 1 blue green
    hex2rgb('#cc79a7'); % 2 pale violet
    hex2rgb('#0072b2'); % 3 blue
    hex2rgb('#e69f00'); % 4 orange
    hex2rgb('#56b4e9'); % 5 sky blue
    hex2rgb('#d55e00'); % 6 vermillion
    hex2rgb('#f0e442'); % 7 yellow
    hex2rgb('#000000'); % 8 black
];
set(groot, 'defaultAxesFontSize', 8, 'defaultTextInterpreter', 'latex', ...
    'defaultAxesTickLabelInterpreter', 'latex', 'defaultLegendInterpreter', 'latex', ...
    'defaultLineLineWidth', 0.8, 'defaultAxesFontName', 'Times');
W1 = 3.5; W2 = 7.16;                               % IEEE column widths [in]

% Lever arms (old body frame) [m], as run_bledar_plus.cpp
l_rear = [-0.310 0.156 -0.300]; l_front = [0.153 -0.019 -0.302];
b_head = l_front - l_rear;
cs_link_for_anchor = [5 4 2 1 3];

% Cases, as run_bledar_plus.sh: group (results/f<grp>), flight, mode,
% start, handover, end. Flight 4: 4s until the R5 CS stops (560.7 s), 4l the
% full flight with DF+CS on R1.
cases = struct('grp', {'2', '2', '4s', '4s', '4s', '4l', '4l', '4l', '5', '5', '5'}, ...
               'f', {2, 2, 4, 4, 4, 4, 4, 4, 5, 5, 5}, ...
               'mode', {'dfcs', 'dfbaro', 'dfcs', 'cs', 'uwb', 'dfcs', 'cs', 'uwb', 'dfcs', 'cs', 'uwb'}, ...
               't0', {1043, 1043, 236, 236, 236, 236, 236, 236, 107.19, 107.19, 107.19}, ...
               'tho', {1193, 1193, 286, 286, 286, 286, 286, 286, 157.19, 157.19, 157.19}, ...
               't1', {1700, 1700, 561, 561, 561, inf, inf, inf, inf, inf, inf});
grp_name = containers.Map({'2', '4s', '4l', '5'}, {'2', '4 (to 561 s)', '4', '5 (IPT)'});
mode_name = containers.Map({'dfcs', 'dfbaro', 'cs', 'uwb'}, ...
                           {'DF+CS', 'DF+baro', 'CS multilateration', 'UWB multilateration'});
case_name = @(c) [mode_name(c.mode), repmat(' (R1)', 1, strcmp(c.grp, '4l') && strcmp(c.mode, 'dfcs'))];
% DOP sigmas (RTK residual robust std, as run_bledar_plus.sh): az, el [deg], CS [m]
dop_sig = containers.Map({2, 4, 5}, {[0.93 0.92 1.27], [2.91 1.30 1.27], [2.55 1.05 1.30]});

%% Data of each flight
D = struct();
for f = [2 4 5]
    dd = fullfile(root, 'data', sprintf('f%d', f));
    g = readtable(fullfile(dd, 'gnss.csv')); g = g(g.carr == 2, :);
    S.rtk_t = g.time; S.rtk_p = [g.n g.e g.d];
    h = readtable(fullfile(dd, 'head.csv')); S.head_t = h.time;
    S.head = deg2rad(h.heading_deg);
    S.dune = readtable(fullfile(dd, 'dune.csv'));
    a = readtable(fullfile(dd, 'anchors.csv')); S.anchors = [a.n a.e a.d];
    r = readmatrix(fullfile(dd, 'radio.csv')); S.t_rn = r(1:3); S.R_rn = reshape(r(4:12), 3, 3)';
    S.t_takeoff = readmatrix(fullfile(dd, 'meta.csv'));
    D.(sprintf('f%d', f)) = S;
end

%% Figure: locators and RTK track
fig = figure('Units', 'inches', 'Position', [1 1 W1 5.2], 'Color', 'w');
tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for f = [2 4]
    S = D.(sprintf('f%d', f)); c = cases(find([cases.f] == f, 1, 'last'));
    m = S.rtk_t >= c.t0 & S.rtk_t <= c.t1;
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on'); axis(ax, 'equal');
    plot(ax, S.rtk_p(m, 2), S.rtk_p(m, 1), '-', 'Color', colour_palette(8,:), 'LineWidth', 0.5, ...
         'DisplayName', 'RTK GNSS');
    for k = 1:5
        plot(ax, S.anchors(k, 2), S.anchors(k, 1), 'o', 'MarkerSize', 5, 'LineWidth', 1.2, ...
             'Color', colour_palette(k,:), 'MarkerFaceColor', 'w', ...
             'DisplayName', sprintf('UWB %d / R%d', k, cs_link_for_anchor(k)));
    end
    plot(ax, S.t_rn(2), S.t_rn(1), 'kp', 'MarkerSize', 8, 'MarkerFaceColor', colour_palette(7,:), ...
         'DisplayName', 'Ground station (DF)');
    xlabel(ax, 'East [m]'); ylabel(ax, 'North [m]'); title(ax, sprintf('Flight %d', f));
    if f == 2; legend(ax, 'Location', 'southeast', 'FontSize', 6); end
end
exportgraphics(fig, fullfile(fig_dir, 'bledar_plus_locators.pdf'), 'ContentType', 'vector');

%% Figure: HDOP and VDOP along the RTK track (after the handover)
% Multilateration: unit vectors anchor -> drone. DF+CS: d range/dp,
% d az/dp, d el/dp in the radio frame, weighted with
% W = diag(1, (s_cs/s_az)^2, (s_cs/s_el)^2), so that DOP * s_cs is the
% position std of one epoch. As plot_bledar_plus_dop.py.
fig = figure('Units', 'inches', 'Position', [1 1 W1 6.0], 'Color', 'w');
tl = tiledlayout(fig, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for f = [2 4 5]
    S = D.(sprintf('f%d', f)); c = cases(find([cases.f] == f, 1, 'last'));
    sg = dop_sig(f); s_az = deg2rad(sg(1)); s_el = deg2rad(sg(2)); s_cs = sg(3);
    Wd = diag([1, (s_cs / s_az)^2, (s_cs / s_el)^2]);
    m = find(S.rtk_t >= c.tho & S.rtk_t <= c.t1);
    dml = nan(numel(m), 2); ddc = nan(numel(m), 2);
    for i = 1:numel(m)
        p = S.rtk_p(m(i), :);
        H = (p - S.anchors) ./ vecnorm(p - S.anchors, 2, 2);
        Q = inv(H' * H); dml(i, :) = [sqrt(Q(1,1) + Q(2,2)), sqrt(Q(3,3))];
        v = S.R_rn' * (p - S.t_rn)'; r = norm(v); rh = hypot(v(1), v(2));
        J = [v' / r; [-v(2), v(1), 0] / rh^2; [v(1)*v(3)/rh, v(2)*v(3)/rh, -rh] / r^2];
        Hn = J * S.R_rn';
        Q = inv(Hn' * Wd * Hn); ddc(i, :) = [sqrt(Q(1,1) + Q(2,2)), sqrt(Q(3,3))];
    end
    t = S.rtk_t(m) - S.t_takeoff;
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on'); set(ax, 'YScale', 'log');
    plot(ax, t, dml(:,1), '-', 'Color', colour_palette(3,:), 'DisplayName', 'HDOP multilat.');
    plot(ax, t, dml(:,2), '-', 'Color', colour_palette(6,:), 'DisplayName', 'VDOP multilat.');
    plot(ax, t, ddc(:,1), '--', 'Color', colour_palette(3,:), 'DisplayName', 'HDOP DF+CS');
    plot(ax, t, ddc(:,2), '--', 'Color', colour_palette(6,:), 'DisplayName', 'VDOP DF+CS');
    xlim(ax, t([1 end])); ylabel(ax, 'DOP'); title(ax, sprintf('Flight %d', f));
    if f == 5; xlabel(ax, 'Time since take-off [s]'); end
    if f == 2; legend(ax, 'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 6); end
end
exportgraphics(fig, fullfile(fig_dir, 'bledar_plus_dop.pdf'), 'ContentType', 'vector');

%% Errors against the reference, +-3 sigma, RMSE
lbl = {'$\delta p_N$ [m]', '$\delta p_E$ [m]', '$\delta p_D$ [m]', ...
       '$\delta\phi$ [deg]', '$\delta\theta$ [deg]', '$\delta\psi$ [deg]'};
rmse = nan(numel(cases), 8);                       % N E D hor 3D roll pitch yaw
for ci = 1:numel(cases)
    c = cases(ci); S = D.(sprintf('f%d', c.f));
    E = readtable(fullfile(root, 'results', ['f' c.grp], sprintf('est_%s.csv', c.mode)));
    [T, Ev, Sv, rmse(ci, :)] = case_errors(E, S, c.tho, l_rear, b_head);
    R(ci) = struct('T', {T}, 'E', {Ev}, 'S', {Sv});  %#ok<SAGROW>

    fig = figure('Units', 'inches', 'Position', [1 1 W2 3.4], 'Color', 'w');
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:6
        t = T{k} - S.t_takeoff; e = Ev{k}; s = 3 * Sv{k};
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        fill(ax, [t; flipud(t)], [s; -flipud(s)], colour_palette(3,:), 'FaceAlpha', 0.25, ...
             'EdgeColor', 'none', 'DisplayName', '$\pm 3\sigma$');
        plot(ax, t, e, '-', 'Color', colour_palette(6,:), 'LineWidth', 0.6, 'DisplayName', 'Error');
        xline(ax, c.tho - S.t_takeoff, 'k--', 'LineWidth', 0.6, 'HandleVisibility', 'off');
        post = T{k} >= c.tho;
        lim = prctile(abs([e(post); s(post)]), 99.5);
        if isfinite(lim) && lim > 0; ylim(ax, 1.2 * [-lim lim]); end
        xlim(ax, t([1 end])); ylabel(ax, lbl{k});
        if k > 3; xlabel(ax, 'Time since take-off [s]'); end
        if k == 1; legend(ax, 'Location', 'northwest', 'FontSize', 6); end
    end
    exportgraphics(fig, fullfile(fig_dir, sprintf('bledar_plus_f%s_%s_err.pdf', c.grp, c.mode)), ...
                   'ContentType', 'vector');

    fprintf('F%-3s %-4s RMSE: N %.2f E %.2f D %.2f hor %.2f 3D %.2f m, roll %.2f pitch %.2f yaw %.2f deg\n', ...
            c.grp, c.mode, rmse(ci, :));
end

%% Figure: all cases of one flight, error and +-3 sigma (shaded, colour of the case)
mode_col = containers.Map({'dfcs', 'dfbaro', 'cs', 'uwb'}, ...
                          {colour_palette(1,:), colour_palette(4,:), colour_palette(3,:), colour_palette(6,:)});
for g = unique({cases.grp}, 'stable')
    cf = find(strcmp({cases.grp}, g{1})); S = D.(sprintf('f%d', cases(cf(1)).f)); tho = cases(cf(1)).tho;
    fig = figure('Units', 'inches', 'Position', [1 1 W2 3.6], 'Color', 'w');
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:6
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        lim = 0; tl0 = inf; tl1 = -inf;
        hb = gobjects(0); he = gobjects(0);
        for ci = cf                                % bands first, errors on top
            t = R(ci).T{k} - S.t_takeoff; s = 3 * R(ci).S{k};
            ok = isfinite(s); t = t(ok); s = s(ok);
            hb(end+1) = fill(ax, [t; flipud(t)], [s; -flipud(s)], mode_col(cases(ci).mode), ...
                 'FaceAlpha', 0.2, 'EdgeColor', 'none', ...
                 'DisplayName', [case_name(cases(ci)) ' $\pm 3\sigma$']); %#ok<SAGROW>
        end
        for ci = cf
            t = R(ci).T{k} - S.t_takeoff; e = R(ci).E{k}; s = 3 * R(ci).S{k};
            he(end+1) = plot(ax, t, e, '-', 'Color', mode_col(cases(ci).mode), 'LineWidth', 0.6, ...
                 'DisplayName', case_name(cases(ci))); %#ok<SAGROW>
            post = R(ci).T{k} >= tho;
            lim = max(lim, prctile(abs([e(post); s(post)]), 99.5));
            tl0 = min(tl0, t(1)); tl1 = max(tl1, t(end));
        end
        xline(ax, tho - S.t_takeoff, 'k:', 'LineWidth', 0.6, 'HandleVisibility', 'off');
        if k == 1; h_leg = [he hb]; end
        if isfinite(lim) && lim > 0; ylim(ax, 1.2 * [-lim lim]); end
        xlim(ax, [tl0 tl1]); ylabel(ax, lbl{k});
        if k > 3; xlabel(ax, 'Time since take-off [s]'); end
    end
    lg = legend(nexttile(tl, 1), h_leg, 'Orientation', 'horizontal', 'NumColumns', numel(cf), 'FontSize', 7);
    lg.Layout.Tile = 'north';
    exportgraphics(fig, fullfile(fig_dir, ['bledar_plus_f' g{1} '_err_all.pdf']), 'ContentType', 'vector');
end

%% RMSE table (LaTeX, booktabs)
fid = fopen(fullfile(tab_dir, 'bledar_plus_rmse_rtk.tex'), 'w');
fprintf(fid, '%% RMSE after the handover. Position and yaw: RTK; roll, pitch: DUNE.\n');
fprintf(fid, '%% Made by plot_bledar_plus_paper.m\n');
fprintf(fid, '\\ifdefined\\rmsebox\\else\\newsavebox\\rmsebox\\fi\n');
fprintf(fid, '\\sbox\\rmsebox{\\begin{tabular}{llrrrrrrrr}\n\\toprule\n');
fprintf(fid, ' & & \\multicolumn{5}{c}{Position [m]} & \\multicolumn{3}{c}{Attitude [deg]} \\\\\n');
fprintf(fid, '\\cmidrule(lr){3-7}\\cmidrule(lr){8-10}\n');
fprintf(fid, 'Flight & Aiding & N & E & D & Hor. & 3D & Roll & Pitch & Yaw \\\\\n\\midrule\n');
for ci = 1:numel(cases)
    if ci > 1 && ~strcmp(cases(ci).grp, cases(ci-1).grp); fprintf(fid, '\\midrule\n'); end
    fprintf(fid, '%s & %s', grp_name(cases(ci).grp), case_name(cases(ci)));
    fprintf(fid, ' & %.2f', rmse(ci, :)); fprintf(fid, ' \\\\\n');
end
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}}\\usebox{\\rmsebox}\\par\\vspace{2pt}\n');
fprintf(fid, ['\\parbox{\\wd\\rmsebox}{\\footnotesize Position and yaw against RTK, roll ' ...
              'and pitch against DUNE. Yaw includes a constant offset of about 3.3$^\\circ$ ' ...
              'between the RTK dual-antenna heading and the IMU yaw (not removed).}\n']);

fclose(fid);
fprintf('Wrote figures to %s and the table to %s\n', fig_dir, tab_dir);

%% Online calibration of the CS reflectors (flight 4)
% Runs of run_bledar_plus.sh in results/f4_bcn/{est,fix0,fixcal}: GNSS until
% take-off + 60 s, then CS only. est: reflector positions estimated, offsets
% 0. fix0: surveyed reflectors, offsets 0. fixcal: surveyed reflectors,
% calibrated offsets (in-sample).
bdir = fullfile(root, 'results', 'f4_bcn');
if isfolder(fullfile(bdir, 'est'))
    S = D.f4; tho_b = 346.06;
    anchor_of_link = [4 3 5 2 1];                  % Rl is at UWB anchor anchor_of_link(l)
    % run, table name, colour, legend name
    runs = {'est', 'Estimated reflectors, offsets 0', colour_palette(2,:), 'Estimated';
            'fix0', 'Surveyed reflectors, offsets 0', colour_palette(5,:), 'Surveyed, offsets 0';
            'fixcal', 'Surveyed reflectors, calibrated offsets', colour_palette(8,:), 'Surveyed, calibrated'};
    Rb = struct(); rm_b = nan(3, 8);
    for i = 1:3
        E = readtable(fullfile(bdir, runs{i,1}, 'est_cs.csv'));
        [Rb(i).T, Rb(i).E, Rb(i).S, rm_b(i,:)] = case_errors(E, S, tho_b, l_rear, b_head);
        fprintf('F4 reflector calibration %-6s RMSE: 3D %.2f m, yaw %.2f deg\n', runs{i,1}, rm_b(i,5), rm_b(i,8));
    end

    % Navigation error of the three runs
    fig = figure('Units', 'inches', 'Position', [1 1 W2 3.6], 'Color', 'w');
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:6
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        hb = gobjects(0); he = gobjects(0); lim = 0;
        for i = 1:3
            t = Rb(i).T{k} - S.t_takeoff; s = 3 * Rb(i).S{k}; ok = isfinite(s);
            hb(end+1) = fill(ax, [t(ok); flipud(t(ok))], [s(ok); -flipud(s(ok))], runs{i,3}, ...
                 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'DisplayName', [runs{i,4} ' $\pm 3\sigma$']); %#ok<SAGROW>
        end
        for i = 1:3
            t = Rb(i).T{k} - S.t_takeoff; e = Rb(i).E{k}; s = 3 * Rb(i).S{k};
            he(end+1) = plot(ax, t, e, '-', 'Color', runs{i,3}, 'LineWidth', 0.6, 'DisplayName', runs{i,4}); %#ok<SAGROW>
            post = Rb(i).T{k} >= tho_b;
            lim = max(lim, prctile(abs([e(post); s(post)]), 99.5));
        end
        xline(ax, tho_b - S.t_takeoff, 'k:', 'LineWidth', 0.6, 'HandleVisibility', 'off');
        if isfinite(lim) && lim > 0; ylim(ax, 1.2 * [-lim lim]); end
        xlim(ax, [Rb(1).T{k}(1) Rb(1).T{k}(end)] - S.t_takeoff); ylabel(ax, lbl{k});
        if k > 3; xlabel(ax, 'Time since take-off [s]'); end
        if k == 1; h_leg = [he hb]; end
    end
    lg = legend(nexttile(tl, 1), h_leg, 'Orientation', 'horizontal', 'NumColumns', 3, 'FontSize', 7);
    lg.Layout.Tile = 'north';
    exportgraphics(fig, fullfile(fig_dir, 'bledar_plus_f4_bcn_err.pdf'), 'ContentType', 'vector');

    % Reflector position error and +-3 sigma over time
    B = readtable(fullfile(bdir, 'est', 'beacons_cs.csv'));
    fig = figure('Units', 'inches', 'Position', [1 1 W2 2.4], 'Color', 'w');
    tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    ax_lbl = {'$\delta N$ [m]', '$\delta E$ [m]', '$\delta D$ [m]'};
    cols = {'n', 'e', 'd'}; scol = {'s_n', 's_e', 's_d'};
    for k = 1:3
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        hl = gobjects(0);
        for l = 1:5
            b = B(B.link == l, :); t = b.time - S.t_takeoff;
            e = b.(cols{k}) - S.anchors(anchor_of_link(l), k); s = 3 * b.(scol{k});
            fill(ax, [t; flipud(t)], [e + s; flipud(e - s)], colour_palette(l,:), ...
                 'FaceAlpha', 0.12, 'EdgeColor', 'none', 'HandleVisibility', 'off');
            hl(end+1) = plot(ax, t, e, '-', 'Color', colour_palette(l,:), 'LineWidth', 0.8, ...
                 'DisplayName', sprintf('R%d', l)); %#ok<SAGROW>
        end
        yline(ax, 0, 'k-', 'LineWidth', 0.4, 'HandleVisibility', 'off');
        ylabel(ax, ax_lbl{k}); xlabel(ax, 'Time since take-off [s]');
        xlim(ax, [tho_b - S.t_takeoff, max(B.time) - S.t_takeoff]);
        if k == 1; h_leg = hl; end
    end
    lg = legend(nexttile(tl, 1), h_leg, 'Orientation', 'horizontal', 'FontSize', 7);
    lg.Layout.Tile = 'north';
    exportgraphics(fig, fullfile(fig_dir, 'bledar_plus_f4_bcn_pos.pdf'), 'ContentType', 'vector');

    % Initial guess of each reflector: trilateration at the handover
    B0 = readtable(fullfile(bdir, 'est', 'beacons_init_cs.csv'));

    % Plan view: survey, initial guess and final estimate with 3-sigma
    fig = figure('Units', 'inches', 'Position', [1 1 W1 3.2], 'Color', 'w');
    ax = axes(fig); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on'); axis(ax, 'equal');
    m = S.rtk_t >= 236;
    plot(ax, S.rtk_p(m,2), S.rtk_p(m,1), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.4, 'DisplayName', 'RTK track');
    ph = gobjects(3, 1); tab = nan(5, 12);
    for l = 1:5
        b = B(B.link == l, :); tru = S.anchors(anchor_of_link(l), :); c = colour_palette(l,:);
        k0 = find(B0.link == l, 1);
        p0 = [B0.n(k0) B0.e(k0) B0.d(k0)]; p1 = [b.n(end) b.e(end) b.d(end)];
        s1 = 3 * [b.s_n(end) b.s_e(end)];
        a = linspace(0, 2*pi, 60);
        plot(ax, p1(2) + s1(2)*cos(a), p1(1) + s1(1)*sin(a), '-', 'Color', c, 'LineWidth', 0.5, 'HandleVisibility', 'off');
        plot(ax, [tru(2) p0(2) p1(2)], [tru(1) p0(1) p1(1)], ':', 'Color', c, 'HandleVisibility', 'off');
        ph(1) = plot(ax, tru(2), tru(1), 'o', 'Color', c, 'MarkerSize', 6, 'LineWidth', 1.2, 'DisplayName', 'Survey');
        ph(2) = plot(ax, p0(2), p0(1), 'x', 'Color', c, 'MarkerSize', 6, 'LineWidth', 1.2, 'DisplayName', 'Initial guess');
        ph(3) = plot(ax, p1(2), p1(1), '.', 'Color', c, 'MarkerSize', 14, 'DisplayName', 'Final ($3\sigma$)');
        text(ax, tru(2) + 2, tru(1) + 2, sprintf('R%d', l), 'Color', c, 'FontSize', 7);
        tab(l, :) = [tru, p0, norm(p0 - tru), p1, norm(p1 - tru), ...
                     3 * norm([b.s_n(end) b.s_e(end) b.s_d(end)])];
    end
    xlabel(ax, 'East [m]'); ylabel(ax, 'North [m]');
    legend(ax, ph, 'Location', 'southoutside', 'NumColumns', 3, 'FontSize', 6);
    exportgraphics(fig, fullfile(fig_dir, 'bledar_plus_f4_bcn_plan.pdf'), 'ContentType', 'vector');

    % Table: survey, initial guess (trilateration) and final estimate
    fid = fopen(fullfile(tab_dir, 'bledar_plus_bcn_pos.tex'), 'w');
    fprintf(fid, '%% Reflector positions [m], local NED (origin UWB 1). Made by plot_bledar_plus_paper.m\n');
    fprintf(fid, '\\begin{tabular}{lrrrrrrrrrrrr}\n\\toprule\n');
    fprintf(fid, [' & \\multicolumn{3}{c}{Survey} & \\multicolumn{4}{c}{Initial guess} & ' ...
                  '\\multicolumn{5}{c}{Final estimate} \\\\\n']);
    fprintf(fid, '\\cmidrule(lr){2-4}\\cmidrule(lr){5-8}\\cmidrule(lr){9-13}\n');
    fprintf(fid, ['Reflector & N & E & D & N & E & D & $|e|$ & N & E & D & $|e|$ & ' ...
                  '$3\\sigma$ \\\\\n\\midrule\n']);
    for l = 1:5
        fprintf(fid, 'R%d', l); fprintf(fid, ' & %.2f', tab(l, :)); fprintf(fid, ' \\\\\n');
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
    fclose(fid);

    % Table: navigation RMSE of the three runs
    fid = fopen(fullfile(tab_dir, 'bledar_plus_bcn_rmse.tex'), 'w');
    fprintf(fid, '%% Flight 4 CS, handover at take-off + 60 s. Made by plot_bledar_plus_paper.m\n');
    fprintf(fid, '\\begin{tabular}{lrrrrrrrr}\n\\toprule\n');
    fprintf(fid, ' & \\multicolumn{5}{c}{Position [m]} & \\multicolumn{3}{c}{Attitude [deg]} \\\\\n');
    fprintf(fid, '\\cmidrule(lr){2-6}\\cmidrule(lr){7-9}\n');
    fprintf(fid, 'Reflectors & N & E & D & Hor. & 3D & Roll & Pitch & Yaw \\\\\n\\midrule\n');
    for i = 1:3
        fprintf(fid, '%s', runs{i,2}); fprintf(fid, ' & %.2f', rm_b(i, :)); fprintf(fid, ' \\\\\n');
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
    fclose(fid);
end

%% Local functions
function [T, Ev, Sv, rm] = case_errors(E, S, tho, l_rear, b_head)
    % Errors of one run (table E of est_*.csv) against the reference of
    % flight S: position at the GNSS antenna against RTK, roll and pitch
    % against DUNE, yaw (heading of R_nb b) against the RTK heading. T, Ev,
    % Sv: cells of time, error and 1-sigma for pN pE pD roll pitch yaw.
    % rm: RMSE after the handover tho (N E D hor 3D roll pitch yaw).
    te = E.time; eul = [E.roll E.pitch E.yaw];
    pa = [E.pn E.pe E.pd] + rotate_zyx(eul, l_rear);
    m = S.rtk_t >= te(1) & S.rtk_t <= te(end);
    tp = S.rtk_t(m);
    ep = interp1(te, pa, tp) - S.rtk_p(m, :);
    sp = interp1(te, [E.s_pn E.s_pe E.s_pd], tp);
    dn = S.dune; ma = te >= dn.time(1) & te <= dn.time(end);
    ta = te(ma);
    era = rad2deg(wrapToPi(eul(ma, 1:2) - interp1(dn.time, [dn.roll dn.pitch], ta)));
    sra = rad2deg([E.s_roll(ma) E.s_pitch(ma)]);
    bn = rotate_zyx(eul, b_head);
    he = unwrap(atan2(bn(:,2), bn(:,1)));
    mh = S.head_t >= te(1) & S.head_t <= te(end);
    th = S.head_t(mh);
    ey = rad2deg(wrapToPi(interp1(te, he, th) - S.head(mh)));
    sy = rad2deg(interp1(te, E.s_yaw, th));
    T = {tp, tp, tp, ta, ta, th}; Ev = {ep(:,1), ep(:,2), ep(:,3), era(:,1), era(:,2), ey};
    Sv = {sp(:,1), sp(:,2), sp(:,3), sra(:,1), sra(:,2), sy};
    r3 = @(x) sqrt(mean(x.^2, 'omitnan'));
    q = tp >= tho; rm = nan(1, 8);
    rm(1:3) = [r3(ep(q,1)) r3(ep(q,2)) r3(ep(q,3))];
    rm(4) = r3(vecnorm(ep(q,1:2), 2, 2)); rm(5) = r3(vecnorm(ep(q,:), 2, 2));
    q = ta >= tho; rm(6:7) = [r3(era(q,1)) r3(era(q,2))];
    rm(8) = r3(ey(th >= tho));
end

function v = rotate_zyx(eul, l)
    % R_nb * l for each row of eul = [roll pitch yaw] (ZYX), l a 1 x 3 vector.
    cr = cos(eul(:,1)); sr = sin(eul(:,1)); cp = cos(eul(:,2)); sp = sin(eul(:,2));
    cy = cos(eul(:,3)); sy = sin(eul(:,3));
    v = [cy.*cp*l(1) + (cy.*sp.*sr - sy.*cr)*l(2) + (cy.*sp.*cr + sy.*sr)*l(3), ...
         sy.*cp*l(1) + (sy.*sp.*sr + cy.*cr)*l(2) + (sy.*sp.*cr - cy.*sr)*l(3), ...
         -sp*l(1) + cp.*sr*l(2) + cp.*cr*l(3)];
end

function c = hex2rgb(h)
    c = sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
end
