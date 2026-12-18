% plot_ifac_estimates.m
% Position and attitude estimates of the df_flat flight (2025-06-04) against
% the reference, without robust weighting (thesis update of the IFAC
% "nt_estimates" figures). Style as plot_ifac_calib_errors.m.
%
%   FGO:   ins_fgo fa025eb (Calib paper code), angle-range and angle-baro
%          handover, no robust (RUNS).
%   ESKF:  ins_mekf HEAD BLEPARS/MEKF with the H chain-rule fix
%          (dp_r/dx = R_r_n^T) and FGO tuning, radio-frame DF, range and
%          baro (ESKF_RUNS, files <ESKF_VARIANT>_<range|baro>_..._*.csv).
%
% References (as plot_ifac_calib_errors.m): position RTK from df_flat
% (Up = -Down); roll, pitch DUNE; yaw RTK dual-antenna heading.
%
% Output: <out>/ifac_est_pos.pdf, <out>/ifac_est_att.pdf
% Usage:  RUNS=<dir> ESKF_RUNS=<dir> ESKF_VARIANT=<jac|both> OUT=<dir> ...
%         DF_FLAT_CSV=<csv> matlab -batch plot_ifac_estimates

clear; close all;
runs = getenv('RUNS'); eskf = getenv('ESKF_RUNS'); eskf_var = getenv('ESKF_VARIANT');
out = getenv('OUT'); csv = getenv('DF_FLAT_CSV');
src  = '/Volumes/T9/20250604_multirotor_drone_test/df_flat/';
dune = '/Volumes/T9/20250604_multirotor_drone_test/dune_logs/090828/mra/matlab/';
tau = 1749028082.16; off_dune = -0.09;
dec = 20;                                   % 2 kHz -> 100 Hz

colour_palette = [
    hex2rgb('#009e73'); hex2rgb('#cc79a7'); hex2rgb('#0072b2'); hex2rgb('#e69f00');
    hex2rgb('#56b4e9'); hex2rgb('#d55e00'); hex2rgb('#f0e442'); hex2rgb('#000000')];
fs = 13;
seg.edges  = [0, 200, 300, 415, 600];
seg.labels = {'RTK', 'SEG. 1', 'SEG. 2', 'SEG. 3'};
seg.cols   = 0.3 * colour_palette(1:4, :) + 0.7;

%% Estimates (time from the estimator start, 100 Hz)
fgo = @(c) sprintf('multirotor_test_%s_handover_no_robust_', c);
C = {   % label, colour, reader
    'FGO: BLE+Range',  colour_palette(1, :), @() read_fgo(runs, fgo('angle_range'), dec)
    'ESKF: BLE+Range', colour_palette(5, :), @() read_eskf(eskf, [eskf_var '_range_multirotor_test_mekf_angle_range_handover_no_robust_'], dec)
    'FGO: BLE+Baro',   colour_palette(2, :), @() read_fgo(runs, fgo('angle_baro'), dec)
    'ESKF: BLE+Baro',  colour_palette(4, :), @() read_eskf(eskf, [eskf_var '_baro_multirotor_test_mekf_angle_baro_handover_no_robust_'], dec)};
X = cellfun(@(f) f(), C(:, 3), 'UniformOutput', false);
t0 = X{1}.t0;

%% References
o = detectImportOptions(csv);
o.SelectedVariableNames = {'t', 'z_gnss_ned_1', 'z_gnss_ned_2', 'z_gnss_ned_3', 'gnss_meas_idx'};
G = readmatrix(csv, o); G = G(G(:, 5) ~= 0 & G(:, 1) >= t0, :);
gt_pos = struct('t', G(:, 1) - t0, 'x', G(:, 2:4) .* [1 1 -1]);

ted = X{1}.t;
E = load([dune 'EstimatedState.mat']); E = E.EstimatedState;
rp = interp1(E.timestamp + off_dune - tau - t0, [E.phi E.theta], ted, 'linear', nan);
rv = load([src 'drone/sentiboard/combined/matlab_01/sensor_4.mat']); rv = rv.ublox;
R = rv.NAV_RELPOSNED; ok = cellfun(@(p) bitand(double(p.flags), 256) > 0, R);
th = cellfun(@(p) p.timestamp, R(ok)) - tau - t0; hh = deg2rad(cellfun(@(p) 1e-5 * double(p.relPosHeading), R(ok)));
b = [0.153 -0.019 -0.302] - [-0.310 0.156 -0.300];       % rover - moving base, body
yr = interp1(th(:), unwrap(hh(:)), ted, 'linear', nan) - atan2(b(2), b(1));
yr(abs(interp1(th(:), th(:), ted, 'nearest', nan) - ted) > 1.5) = nan;
gt_att = struct('t', ted, 'x', rad2deg(wrapToPi([rp yr])));

%% Figures
lab_pos = {'North [m]', 'East [m]', 'Up [m]'};
lab_att = {'Roll [deg]', 'Pitch [deg]', 'Yaw [deg]'};
est_figure(gt_pos, cellfun(@(x) struct('t', x.t, 'x', x.pos .* [1 1 -1]), X, 'UniformOutput', false), ...
           C(:, 1), C(:, 2), lab_pos, fullfile(out, 'ifac_est_pos.pdf'), fs, seg, 0.73);
est_figure(gt_att, cellfun(@(x) struct('t', x.t, 'x', rad2deg(wrapToPi(x.att))), X, 'UniformOutput', false), ...
           C(:, 1), C(:, 2), lab_att, fullfile(out, 'ifac_est_att.pdf'), fs, seg, 0.66);

%% Functions
function X = read_fgo(dir, prefix, dec)
    t = readmatrix(fullfile(dir, [prefix 'time.csv'])); k = 1:dec:numel(t);
    p = readmatrix(fullfile(dir, [prefix 'pos.csv'])); a = readmatrix(fullfile(dir, [prefix 'att.csv']));
    X = struct('t0', t(1), 't', t(k) - t(1), 'pos', p(k, :), 'att', a(k, :));
end

function X = read_eskf(dir, prefix, dec)
    % ins_mekf writes the states as 3xN
    t = readmatrix(fullfile(dir, [prefix 'time.csv'])); k = 1:dec:numel(t);
    p = readmatrix(fullfile(dir, [prefix 'pos.csv']))'; a = readmatrix(fullfile(dir, [prefix 'att.csv']))';
    X = struct('t0', t(1), 't', t(k) - t(1), 'pos', p(k, :), 'att', a(k, :));
end

function est_figure(gt, S, labels, cols, ylab, fname, fs, seg, hw)
    % hw: height/width ratio of the old thesis figure
    fig = figure('Visible', 'off', 'WindowStyle', 'normal', 'Units', 'pixels', ...
                 'Position', [100 100 640 round(hw * 640)], 'Color', 'w');
    tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'none');
    for i = 1:3
        ax(i) = nexttile; hold on; grid on; %#ok<AGROW>
        plot(gt.t, gt.x(:, i), 'k-', 'LineWidth', 2, 'DisplayName', 'GT\quad');
        for j = 1:numel(S)
            plot(S{j}.t, S{j}.x(:, i), '-', 'Color', cols{j}, 'LineWidth', 1.2, ...
                 'DisplayName', [labels{j} '\quad']);       % \quad: gap to the next entry
        end
        set(ax(i), 'TickLabelInterpreter', 'latex', 'FontSize', fs);
        ylabel(ax(i), ylab{i}, 'Interpreter', 'latex', 'FontSize', fs);
    end
    set(ax(1:2), 'XTickLabel', []);
    linkaxes(ax, 'x'); xlim(ax(3), [0 600]);
    for i = 1:3, shade_segments(ax(i), seg, fs, i == 3); end
    xlabel(ax(3), 'Time [s]', 'Interpreter', 'latex', 'FontSize', fs);
    if ~endsWith(fname, '_att.pdf')            % attitude figures have no legend
        lgd = legend(ax(1), 'Interpreter', 'latex', 'FontSize', fs, 'NumColumns', 3);
        lgd.Layout.Tile = 'north'; lgd.Box = 'off'; lgd.ItemTokenSize = [15 18];
    end
    drawnow; fig.Position = [100 100 640 round(hw * 640)]; drawnow;
    exportgraphics(fig, fname, 'ContentType', 'vector');
    close(fig);
end

function shade_segments(ax, seg, fs, show_label)
    % Same shading and labels as add_segment_shading_and_labels (Calib).
    yl = ylim(ax); ylim(ax, yl);
    for s = 1:numel(seg.edges) - 1
        h = patch(ax, seg.edges([s s+1 s+1 s]), yl([1 1 2 2]), seg.cols(s, :), 'EdgeColor', 'none', ...
                  'FaceAlpha', 0.30, 'HandleVisibility', 'off');
        uistack(h, 'bottom');
        if show_label
            text(ax, mean(seg.edges(s:s+1)), yl(1) + 0.03 * diff(yl), seg.labels{s}, ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                 'Interpreter', 'latex', 'FontSize', max(10, round(fs * 1.1)), ...
                 'FontWeight', 'bold', 'Color', [0.45 0.45 0.45]);
        end
    end
end

function rgb = hex2rgb(h)
    rgb = sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
end
