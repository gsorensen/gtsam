% plot_ifac_calib_errors.m
% Estimation error and +/-3 sigma of the df_flat flight (2025-06-04), for the
% thesis. Style as plot_ifac_vel_rate.m (tiled 3x1, LaTeX, legend in the
% north tile without a box, segments RTK and SEG. 1-3 shaded).
%
% Runs: ins_fgo multirotor_test / multirotor_test_twoway, rerun after the
% frame fix. Position sigma is in NED (R P R^T) and attitude sigma in ZYX
% Euler angles (T P T^T); the published runs gave both in the body frame.
% Code: ins_fgo fa025eb (Calib paper) for all runs, also the IFAC figures.
% The IFAC paper figures came from older code (other tuning).
%
%   IFAC:   ifac_err_{pos,vel,att}_{range,baro}.pdf  ESKF NT, FGO GM, FGO TK
%           (thesis Figs. 5.5, 5.6; position as Up). ESKF: ins_mekf 6b5bb7f
%           (H chain rule, angle wrap), FGO tuning, radio-frame DF, natural
%           test k = 3.841; attitude sigma converted to Euler in the runner.
%   Calib:  calib_err_pos_<tok>_{warm,cold}.pdf  offline + online runs,
%           tok = no_robust, tukey_m, geman_mcclure (as the Calib paper)
%
% References:
%   Position  RTK position in df_flat_data.csv (the GNSS factor input; the
%             estimator uses it without a lever arm).
%   Velocity  RTK NAV-PVT velocity (moving-base antenna, RTK fixed).
%   Attitude  roll, pitch: DUNE EstimatedState; yaw: RTK dual-antenna heading
%             minus the body azimuth of the antenna baseline.
% Time offsets: estimator -> Unix 1749028082.16 s; DUNE -0.09 s
% (see plot_ifac_calib_ne.m and plot_ifac_vel_rate.m).
%
% Usage: RUNS=<rerun dir> ESKF_RUNS=<dir> OUT=<dir> DF_FLAT_CSV=<csv> matlab -batch plot_ifac_calib_errors

clear; close all;
runs = getenv('RUNS'); out = getenv('OUT'); csv = getenv('DF_FLAT_CSV');
src  = '/Volumes/T9/20250604_multirotor_drone_test/df_flat/';
dune = '/Volumes/T9/20250604_multirotor_drone_test/dune_logs/090828/mra/matlab/';
tau = 1749028082.16; off_dune = -0.09;
dec = 20;                                   % 2 kHz -> 100 Hz for the plots

colour_palette = [
    hex2rgb('#009e73'); hex2rgb('#cc79a7'); hex2rgb('#0072b2'); hex2rgb('#e69f00');
    hex2rgb('#56b4e9'); hex2rgb('#d55e00'); hex2rgb('#f0e442'); hex2rgb('#000000')];
fs = 13;
seg.edges  = [0, 200, 300, 415, 600];
seg.labels = {'RTK', 'SEG. 1', 'SEG. 2', 'SEG. 3'};
seg.cols   = 0.3 * colour_palette(1:4, :) + 0.7;

%% References
te = readmatrix(fullfile(runs, 'multirotor_test_angle_range_handover_no_robust_time.csv'));
t0 = te(1); ted = te(1:dec:end);

o = detectImportOptions(csv);
o.SelectedVariableNames = {'t', 'z_gnss_ned_1', 'z_gnss_ned_2', 'z_gnss_ned_3', 'gnss_meas_idx'};
G = readmatrix(csv, o); G = G(G(:, 5) ~= 0 & G(:, 1) > t0 & G(:, 1) <= te(end), :);
ref.pos = struct('t', G(:, 1), 'x', G(:, 2:4));

dr = load([src 'drone/sentiboard/combined/matlab_01/sensor_0.mat']); dr = dr.ublox;
carr = cellfun(@(p) bitand(bitshift(double(p.flags), -6), 3), dr.NAV_PVT);
tg = cellfun(@(p) p.timestamp, dr.NAV_PVT) - tau;
vg = 1e-3 * cell2mat(cellfun(@(p) double([p.velN p.velE p.velD]), dr.NAV_PVT(:), 'UniformOutput', false));
m = carr(:) == 2 & tg(:) > t0 & tg(:) <= te(end);
ref.vel = struct('t', tg(m), 'x', vg(m, :));

E = load([dune 'EstimatedState.mat']); E = E.EstimatedState;
td = E.timestamp + off_dune - tau;
rp = interp1(td, [E.phi E.theta], ted, 'linear', nan);
rv = load([src 'drone/sentiboard/combined/matlab_01/sensor_4.mat']); rv = rv.ublox;
R = rv.NAV_RELPOSNED; ok = cellfun(@(p) bitand(double(p.flags), 256) > 0, R);
th = cellfun(@(p) p.timestamp, R(ok)) - tau; hh = deg2rad(cellfun(@(p) 1e-5 * double(p.relPosHeading), R(ok)));
b = [0.153 -0.019 -0.302] - [-0.310 0.156 -0.300];       % rover - moving base, body
yr = interp1(th(:), unwrap(hh(:)), ted, 'linear', nan) - atan2(b(2), b(1));
yr(abs(interp1(th(:), th(:), ted, 'nearest', nan) - ted) > 1.5) = nan;
ref.att = struct('t', ted, 'x', [rp yr]);

%% IFAC (thesis Figs. 5.5, 5.6): ESKF NT, FGO GM, FGO TK, range and baro handover
eskf = getenv('ESKF_RUNS');
toks   = {'no_robust', 'tukey_m', 'geman_mcclure'};    % Calib tokens, below
ifac_l = {'ESKF: NT', 'FGO: GM', 'FGO: TK'};
ifac_c = colour_palette([4 2 1], :);
lab.pos = {'North [m]', 'East [m]', 'Up [m]'};
lab.vel = {'North [m/s]', 'East [m/s]', 'Down [m/s]'};
lab.att = {'Roll [deg]', 'Pitch [deg]', 'Yaw [deg]'};
hw = struct('pos', 0.70, 'vel', 0.70, 'att', 0.66);   % old thesis figures
for c = {'range', 'baro'}
    c = c{1}; %#ok<FXSET>
    pre = {[eskf '/nt_' c '_multirotor_test_mekf_angle_' c '_handover_natural_test_'], ...
           [runs '/multirotor_test_angle_' c '_handover_geman_mcclure_'], ...
           [runs '/multirotor_test_angle_' c '_handover_tukey_m_']};
    for q = {'pos', 'vel', 'att'}
        q = q{1}; %#ok<FXSET>
        S = cellfun(@(r) load_run('', r, q, ref.(q), t0, dec), pre, 'UniformOutput', false);
        if strcmp(q, 'pos')                 % Up = -Down (3-sigma unchanged)
            S = cellfun(@(x) setfield(x, 'e', x.e .* [1 1 -1]), S, 'UniformOutput', false); %#ok<SFLD>
        end
        err_figure(S, ifac_l, ifac_c, lab.(q), fullfile(out, ['ifac_err_' q '_' c '.pdf']), fs, seg, hw.(q));
    end
end
lab.pos{3} = 'Down [m]';                    % Calib figures keep Down

%% Calib: offline (IFAC run) and online warm / cold, position
ks.tukey_m = [3.0, 4.6851, 6.0]; ks.geman_mcclure = [0.5, 1.0, 2.0];
for k = 1:numel(toks)
    tok = toks{k};
    if strcmp(tok, 'no_robust')
        on = {'no_robust'}; L = {'Offline', 'Online'};
    else
        c = ks.(tok); on = arrayfun(@(j) sprintf('%s_%d', tok, j), 1:3, 'UniformOutput', false);
        L = [{sprintf('Offline c=%s', kstr(c(2)))}, arrayfun(@(x) sprintf('Online c=%s', kstr(x)), c, 'UniformOutput', false)];
    end
    off = load_run(runs, ['multirotor_test_angle_range_handover_' tok '_'], 'pos', ref.pos, t0, dec);
    for start = {'warm', 'cold'}
        pre = 'multirotor_test_twoway_';
        if strcmp(start{1}, 'cold'), pre = [pre 'cold_start_']; end %#ok<AGROW>
        S = [{off}, cellfun(@(r) load_run(runs, [pre 'angle_range_handover_' r '_'], 'pos', ref.pos, t0, dec), ...
                            on, 'UniformOutput', false)];
        err_figure(S, L, colour_palette(1:numel(S), :), lab.pos, ...
                   fullfile(out, sprintf('calib_err_pos_%s_%s.pdf', tok, start{1})), fs, seg, 0.67);
    end
end

%% Functions
function S = load_run(dir, prefix, q, ref, t0, dec)
    % Error at the reference times and 3-sigma at 100 Hz, attitude in deg.
    t = readmatrix(fullfile(dir, [prefix 'time.csv']));
    x = readmatrix(fullfile(dir, [prefix q '.csv']));
    s = readmatrix(fullfile(dir, [prefix q '_std.csv']));
    if size(x, 1) == 3, x = x'; s = s'; end % ins_mekf writes 3xN
    k = 1:dec:numel(t);
    if strcmp(q, 'att')
        e = rad2deg(wrapToPi(x(k, :) - ref.x));
        S = struct('te', t(k) - t0, 'e', e, 'ts', t(k) - t0, 's3', 3 * rad2deg(s(k, :)));
    else
        [tu, iu] = unique(t);               % time.csv repeats some printed values
        e = interp1(tu, x(iu, :), ref.t, 'nearest') - ref.x;
        S = struct('te', ref.t - t0, 'e', e, 'ts', t(k) - t0, 's3', 3 * s(k, :));
    end
    fprintf('%-60s %s: inside 3 sigma %s %%\n', prefix, q, mat2str(round(100 * inside(S), 1)));
end

function p = inside(S)
    s3 = interp1(S.ts, S.s3, S.te, 'nearest');
    ok = ~isnan(S.e);
    p = sum(abs(S.e) <= s3 & ok, 1) ./ sum(ok, 1);
end

function err_figure(S, labels, cols, ylab, fname, fs, seg, hw)
    % hw: height/width ratio of the old thesis figure
    fig = figure('Visible', 'off', 'WindowStyle', 'normal', 'Units', 'pixels', ...
                 'Position', [100 100 640 round(hw * 640)], 'Color', 'w');
    tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'none');
    for i = 1:3
        ax(i) = nexttile; hold on; grid on; %#ok<AGROW>
        % +/-3 sigma as filled bands in the case colours (thesis style), then
        % the errors on top
        for j = 1:numel(S)
            k = ~isnan(S{j}.s3(:, i)); t = S{j}.ts(k); s3 = S{j}.s3(k, i);
            n = 10 * floor(numel(t) / 10);           % 100 Hz -> 10 Hz, block maximum
            t = t(1:10:n); s3 = max(reshape(s3(1:n), 10, []), [], 1)';
            fill([t; flipud(t)], [s3; -flipud(s3)], cols(j, :), 'FaceAlpha', 0.25, ...
                 'EdgeColor', 'none', 'HandleVisibility', 'off');
        end
        for j = 1:numel(S)
            plot(S{j}.te, S{j}.e(:, i), '-', 'Color', cols(j, :), 'LineWidth', 1.2, ...
                 'DisplayName', [labels{j} '\quad']);   % \quad: gap to the next entry
        end
        % y-limits from the largest 3-sigma or error after the first 5 s, so
        % that the initial prior does not set the scale and no error is cut
        yl = max(cellfun(@(s) max([s.s3(s.ts > 5, i); abs(s.e(s.te > 5, i))]), S)) * 1.05 * [-1 1];
        ylim(ax(i), yl);
        set(ax(i), 'TickLabelInterpreter', 'latex', 'FontSize', fs);
        ylabel(ax(i), ylab{i}, 'Interpreter', 'latex', 'FontSize', fs);
    end
    set(ax(1:2), 'XTickLabel', []);
    linkaxes(ax, 'x'); xlim(ax(3), [0 600]);
    for i = 1:3, shade_segments(ax(i), seg, fs, i == 3); end
    xlabel(ax(3), 'Time [s]', 'Interpreter', 'latex', 'FontSize', fs);
    if ~endsWith(fname, '_att.pdf')            % attitude figures have no legend
        lgd = legend(ax(1), 'Interpreter', 'latex', 'FontSize', fs, 'NumColumns', min(4, numel(S)));
        lgd.Layout.Tile = 'north'; lgd.Box = 'off'; lgd.ItemTokenSize = [15 18];
    end
    drawnow; fig.Position = [100 100 640 round(hw * 640)]; drawnow;
    exportgraphics(fig, fname, 'ContentType', 'vector');
    close(fig);
end

function shade_segments(ax, seg, fs, show_label)
    % Same shading and labels as add_segment_shading_and_labels (Calib).
    yl = ylim(ax);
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

function s = kstr(x)
    s = regexprep(regexprep(sprintf('%.4f', x), '0+$', ''), '\.$', '');
end

function rgb = hex2rgb(h)
    rgb = sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
end
