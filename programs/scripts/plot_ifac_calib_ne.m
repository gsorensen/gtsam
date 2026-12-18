% plot_ifac_calib_ne.m
% North-East plot of the RTK trajectory of the IFAC WC 2026 and FUSION 2026
% (online calibration) experiment, relative to the ground station. Both papers use
% the df_flat flight of 2025-06-04 (T9).
%
% NED origin: mean GNSS position of the ground station (as
% multirotor_log_validation.m, l_gs = 0). Track: drone moving-base antenna
% (NAV-PVT, RTK fixed only), in the estimation window of the papers.
% The estimator time has its own origin. The offset to the SentiBoard time
% is found by a least-squares fit of the FUSION estimate (no robust) to the
% GNSS position; the fit residual is printed.
%
% Blue: position from the DF azimuth/elevation and the RTK range
% (z_bt_ned in df_flat_data.csv, env DF_FLAT_CSV).
%
% Output: <out>/ifac_ne_trajectory.pdf (single column)
% Usage: OUT=<dir> DF_FLAT_CSV=<csv> matlab -batch plot_ifac_calib_ne
%        (default OUT: /Volumes/T9/ifac_calib_thesis/figures)

clear; close all;
fig_dir = getenv('OUT'); if isempty(fig_dir); fig_dir = '/Volumes/T9/ifac_calib_thesis/figures'; end
src = '/Volumes/T9/20250604_multirotor_drone_test/df_flat/';
cal = '/Volumes/T9/IEEE FUSION 2026 - Online calibration data/multirotor_test_angle_range_handover_no_robust_';
csv = getenv('DF_FLAT_CSV');                            % df_flat_data.csv (estimator input)

colour_palette = [
    hex2rgb('#009e73'); hex2rgb('#cc79a7'); hex2rgb('#0072b2'); hex2rgb('#e69f00');
    hex2rgb('#56b4e9'); hex2rgb('#d55e00'); hex2rgb('#f0e442'); hex2rgb('#000000')];
set(groot, 'defaultAxesFontSize', 8, 'defaultTextInterpreter', 'latex', ...
    'defaultAxesTickLabelInterpreter', 'latex', 'defaultLegendInterpreter', 'latex', ...
    'defaultLineLineWidth', 0.8, 'defaultAxesFontName', 'Times');
W1 = 3.5;

%% GNSS: ground station (origin) and drone moving base
gs = load([src 'groundstation/sentiboard/combined/matlab_01/sensor_3.mat']); gs = gs.ublox;
dr = load([src 'drone/sentiboard/combined/matlab_01/sensor_0.mat']); dr = dr.ublox;
llh_gs = cell2mat(cellfun(@(p) [1e-7*double([p.lat; p.lon]); 1e-3*double(p.height)], ...
                          gs.NAV_PVT, 'UniformOutput', false));
llh0 = mean(llh_gs, 2);
llh = cell2mat(cellfun(@(p) [1e-7*double([p.lat; p.lon]); 1e-3*double(p.height)], ...
                       dr.NAV_PVT, 'UniformOutput', false));
carr = cellfun(@(p) bitand(bitshift(double(p.flags), -6), 3), dr.NAV_PVT);
tg = cellfun(@(p) p.timestamp, dr.NAV_PVT);
pg = llh2ned(llh, llh0)';
k = carr == 2; tg = tg(k); pg = pg(k, :);

%% Time offset: FUSION estimate (estimator time) against GNSS
te = readmatrix([cal 'time.csv']); pe = readmatrix([cal 'pos.csv']);
te = te(1:200:end); pe = pe(1:200:end, :);              % 10 Hz is enough
cost = @(tau) mean(sum((interp1(tg, pg, te + tau, 'linear', nan) - pe).^2, 2), 'omitnan');
taus = tg(1) - te(1) : 0.5 : tg(end) - te(end);
[~, i] = min(arrayfun(cost, taus));
tau = fminbnd(cost, taus(max(i-1, 1)), taus(min(i+1, end)));
fprintf('Time offset %.2f s, RMS position residual of the FUSION estimate %.2f m\n', ...
        tau, sqrt(cost(tau)));

%% DF angles + RTK range (NED about the GS), from the estimator input CSV
o = detectImportOptions(csv); o.SelectedVariableNames = {'z_bt_ned_1', 'z_bt_ned_2', 'bt_meas_idx'};
D = readtable(csv, o);
D = D(D.bt_meas_idx ~= 0, :);

%% Figure
m = tg >= te(1) + tau & tg <= te(end) + tau;
fig = figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 W1 3.0], 'Color', 'w');
ax = axes(fig); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on'); axis(ax, 'equal');
plot(ax, D.z_bt_ned_2, D.z_bt_ned_1, 'o', 'Color', colour_palette(3,:), 'MarkerSize', 2, ...
     'LineWidth', 0.3, 'DisplayName', 'DF Angles + RTK Range\quad');   % \quad: gap before the RTK entry
plot(ax, pg(m, 2), pg(m, 1), '-', 'Color', colour_palette(4,:), 'LineWidth', 0.8, ...
     'DisplayName', 'RTK');
xlabel(ax, 'East [m]'); ylabel(ax, 'North [m]');
lgd = legend(ax, 'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 6, 'Box', 'off');
lgd.ItemTokenSize = [8 18];                  % shorter RTK line in the legend
exportgraphics(fig, fullfile(fig_dir, 'ifac_ne_trajectory.pdf'), 'ContentType', 'vector');
fprintf('Window %.1f..%.1f s (estimator time), N %.1f..%.1f m, E %.1f..%.1f m\n', ...
        te(1), te(end), min(pg(m,1)), max(pg(m,1)), min(pg(m,2)), max(pg(m,2)));

function p = llh2ned(llh, llh0)
    % WGS84 geodetic [deg deg m] (3xN) to NED about llh0 [m] (3xN).
    x = ecef(llh); x0 = ecef(llh0);
    la = deg2rad(llh0(1)); lo = deg2rad(llh0(2));
    R = [-sin(la)*cos(lo) -sin(la)*sin(lo)  cos(la);
         -sin(lo)          cos(lo)          0;
         -cos(la)*cos(lo) -cos(la)*sin(lo) -sin(la)];
    p = R * (x - x0);
end

function x = ecef(llh)
    a = 6378137; f = 1/298.257223563; e2 = f*(2-f);
    la = deg2rad(llh(1,:)); lo = deg2rad(llh(2,:)); h = llh(3,:);
    N = a ./ sqrt(1 - e2*sin(la).^2);
    x = [(N+h).*cos(la).*cos(lo); (N+h).*cos(la).*sin(lo); (N*(1-e2)+h).*sin(la)];
end

function rgb = hex2rgb(h)
    rgb = sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
end
