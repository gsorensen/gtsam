% plot_ifac_vel_rate.m
% Velocity and angular rate of the df_flat flight (2025-06-04), in the style
% of the IFAC WC 2026 measurement figure (tiled 3x1, LaTeX, RTK orange).
%
%   Velocity:      RTK NAV-PVT velocity (moving-base antenna, RTK fixed) and
%                  the FUSION estimate (angle-range, no robust).
%   Angular rate:  STIM300 gyro (estimator input, df_flat_data.csv) and the
%                  DUNE EstimatedState p, q, r.
%
% Time axis: estimator time minus its first sample (as the IFAC figures).
% Segments RTK, SEG. 1-3 (edges 0/200/300/415/600 s) are shaded as in the
% IFAC and Calib result plots (alt_plotting_code_no_mekf.m and
% ieee_fusion_calibtration_data_output.m).
% Time offsets: estimator -> Unix 1749028082.16 s (fit of the FUSION position
% to RTK, plot_ifac_calib_ne.m); DUNE -> SentiBoard -0.09 s (fit of the DUNE
% position to RTK, constant position bias removed).
%
% Output: <out>/ifac_velocity.pdf, <out>/ifac_angular_rate.pdf
% Usage:  OUT=<dir> DF_FLAT_CSV=<csv> matlab -batch plot_ifac_vel_rate

clear; close all;
out = getenv('OUT'); csv = getenv('DF_FLAT_CSV');
src  = '/Volumes/T9/20250604_multirotor_drone_test/df_flat/';
dune = '/Volumes/T9/20250604_multirotor_drone_test/dune_logs/090828/mra/matlab/';
cal  = '/Volumes/T9/IEEE FUSION 2026 - Online calibration data/multirotor_test_angle_range_handover_no_robust_';
tau = 1749028082.16; off_dune = -0.09;

colour_palette = [
    hex2rgb('#009e73'); hex2rgb('#cc79a7'); hex2rgb('#0072b2'); hex2rgb('#e69f00');
    hex2rgb('#56b4e9'); hex2rgb('#d55e00'); hex2rgb('#f0e442'); hex2rgb('#000000')];
fs = 13;
seg_edges  = [0, 200, 300, 415, 600];
seg_labels = {'RTK', 'SEG. 1', 'SEG. 2', 'SEG. 3'};
seg_cols   = 0.3 * colour_palette(1:4, :) + 0.7;     % pastel, as get_pastel_palette(.., 0.7)

%% Data
te = readmatrix([cal 'time.csv']); t0 = te(1);
ve = readmatrix([cal 'vel.csv']);
k = 1:20:numel(te); te_d = te(k) - t0; ve_d = ve(k, :);   % 100 Hz is enough to plot

dr = load([src 'drone/sentiboard/combined/matlab_01/sensor_0.mat']); dr = dr.ublox;
carr = cellfun(@(p) bitand(bitshift(double(p.flags), -6), 3), dr.NAV_PVT);
tg = cellfun(@(p) p.timestamp, dr.NAV_PVT) - tau - t0;
vg = 1e-3 * cell2mat(cellfun(@(p) double([p.velN p.velE p.velD]), dr.NAV_PVT(:), 'UniformOutput', false));
m = carr(:) == 2 & tg(:) >= 0 & tg(:) <= te(end) - t0; tg = tg(m); vg = vg(m, :);

o = detectImportOptions(csv); o.SelectedVariableNames = {'t', 'w_m_1', 'w_m_2', 'w_m_3'};
G = readmatrix(csv, o);
n = 20 * floor(size(G, 1) / 20);                          % 20-sample block mean, 100 Hz
w = squeeze(mean(reshape(G(1:n, 2:4), 20, [], 3), 1));
tw = mean(reshape(G(1:n, 1), 20, []), 1)' - t0;

E = load([dune 'EstimatedState.mat']); E = E.EstimatedState;
td = E.timestamp + off_dune - tau - t0;
pqr = [E.p E.q E.r];
md = td >= 0 & td <= te(end) - t0; td = td(md); pqr = pqr(md, :);

%% Velocity
fig1 = figure('Visible', 'off', 'WindowStyle', 'normal', 'Units', 'pixels', 'Position', [100 100 640 576], 'Color', 'w');
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'none');
lab = {'North', 'East', 'Down'};
for i = 1:3
    ax(i) = nexttile; hold on; grid on; %#ok<SAGROW>
    plot(te_d, ve_d(:, i), 'LineWidth', 1.2, 'Color', colour_palette(3,:), 'DisplayName', 'FUSION estimate');
    plot(tg, vg(:, i), 'LineWidth', 2, 'Color', colour_palette(4,:), 'DisplayName', 'RTK');
    set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', fs);
    ylabel(sprintf('%s [m/s]', lab{i}), 'Interpreter', 'latex', 'FontSize', fs);
end
finish(ax, fs, seg_edges, seg_labels, seg_cols);
drawnow; fig1.Position = [100 100 640 576]; drawnow;
fprintf('ifac_velocity: %s px\n', mat2str(fig1.Position));
exportgraphics(fig1, fullfile(out, 'ifac_velocity.pdf'), 'ContentType', 'vector');

%% Angular rate
fig2 = figure('Visible', 'off', 'WindowStyle', 'normal', 'Units', 'pixels', 'Position', [100 100 640 576], 'Color', 'w');
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'none');
lab = {'$\omega_x$', '$\omega_y$', '$\omega_z$'};
for i = 1:3
    ax(i) = nexttile; hold on; grid on;
    plot(tw, rad2deg(w(:, i)), 'LineWidth', 0.7, 'Color', colour_palette(3,:), 'DisplayName', 'STIM300 gyro');
    plot(td, rad2deg(pqr(:, i)), 'LineWidth', 1.2, 'Color', colour_palette(4,:), 'DisplayName', 'Autopilot (DUNE)');
    set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', fs);
    ylabel(sprintf('%s [deg/s]', lab{i}), 'Interpreter', 'latex', 'FontSize', fs);
end
finish(ax, fs, seg_edges, seg_labels, seg_cols);
drawnow; fig2.Position = [100 100 640 576]; drawnow;
fprintf('ifac_angular_rate: %s px\n', mat2str(fig2.Position));
exportgraphics(fig2, fullfile(out, 'ifac_angular_rate.pdf'), 'ContentType', 'vector');

% Cross-check of the axes: correlation of STIM and DUNE per axis
wi = interp1(tw, w, td);
for i = 1:3
    c = corrcoef(wi(:, i), pqr(:, i), 'Rows', 'complete');
    fprintf('axis %d: corr(STIM, DUNE) = %.3f\n', i, c(1, 2));
end

function finish(ax, fs, edges, labels, cols)
    set(ax(1:2), 'XTickLabel', []);
    linkaxes(ax, 'x'); xlim(ax(3), [0 600]);
    for i = 1:3
        shade_segments(ax(i), edges, labels, cols, fs, i == 3);
    end
    xlabel(ax(3), 'Time [s]', 'Interpreter', 'latex', 'FontSize', fs);
    lgd = legend(ax(3), 'Interpreter', 'latex', 'FontSize', fs, 'NumColumns', 2);
    lgd.Layout.Tile = 'north';
    lgd.Box = 'off';
end

function shade_segments(ax, edges, labels, cols, fs, show_label)
    % Same shading and labels as add_segment_shading_and_labels (Calib).
    yl = ylim(ax); ylim(ax, yl);
    for s = 1:numel(edges) - 1
        h = patch(ax, edges([s s+1 s+1 s]), yl([1 1 2 2]), cols(s,:), 'EdgeColor', 'none', ...
                  'FaceAlpha', 0.30, 'HandleVisibility', 'off');
        uistack(h, 'bottom');
        if show_label
            text(ax, mean(edges(s:s+1)), yl(1) + 0.03 * diff(yl), labels{s}, ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                 'Interpreter', 'latex', 'FontSize', max(10, round(fs * 1.1)), ...
                 'FontWeight', 'bold', 'Color', [0.45 0.45 0.45]);
        end
    end
end

function rgb = hex2rgb(h)
    rgb = sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
end
