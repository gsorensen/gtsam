function plot_sim2_path_ml(csv, out_base)
%PLOT_SIM2_PATH_ML Sim 2 flight path (paper figure sim2_path): ground track in
%   the local NED frame at the start with the GNSS outages (left); height,
%   roll and pitch over time with the outages shaded (right).
%   csv: clean generator CSV of run 01 (run_longrange_ecef_simulation.m:
%        longrange_fog_nom_gnss_ecef_01_100Hz_aided_at_1Hz_cpp.csv; no
%        header; position and attitude in ECEF).
%   out_base: output file without extension (.pdf and .png are written).
S = pp_style();
d = readmatrix(csv, 'FileType', 'text');
d = d(1:10:end, :);                             % 10 Hz is enough for the plot
t = d(:, 24);
r = d(:, 2:4);                                  % ECEF position [m]
q = d(:, 8:11);                                 % body-to-ECEF quaternion (w, x, y, z)
outages = [600 660; 960 1080; 1380 1680; 1980 2580];

% ECEF to geodetic (WGS-84), iterated.
a = 6378137.0; f = 1 / 298.257223563; e2 = f * (2 - f);
lon = atan2(r(:, 2), r(:, 1));
p = hypot(r(:, 1), r(:, 2));
lat = atan2(r(:, 3), p * (1 - e2));
for k = 1:6
    Nn = a ./ sqrt(1 - e2 * sin(lat) .^ 2);
    h = p ./ cos(lat) - Nn;
    lat = atan2(r(:, 3), p .* (1 - e2 * Nn ./ (Nn + h)));
end

% Attitude in the local NED frame: R_nb = R_en' R_eb.
n = numel(t); roll = zeros(n, 1); pitch = zeros(n, 1);
for k = 1:n
    Rnb = ned_to_ecef(lat(k), lon(k))' * quat_to_rot(q(k, :));
    roll(k)  = rad2deg(atan2(Rnb(3, 2), Rnb(3, 3)));
    pitch(k) = rad2deg(-asin(min(max(Rnb(3, 1), -1), 1)));
end
% Ground track in the NED frame at the start [km].
ne = (ned_to_ecef(lat(1), lon(1))' * (r - r(1, :))')' / 1e3;

blue = S.palette(3, :); verm = S.palette(6, :);
[fig, tl] = pp_figure(S, 3, 2, 900, 600);
ax = nexttile(tl, 1, [3 1]);
pp_axes(ax, S, 'North [km]', 'East [km]');
plot(ax, ne(:, 2), ne(:, 1), '-', 'Color', blue, 'LineWidth', S.line_w_main);
for k = 1:size(outages, 1)
    o = t >= outages(k, 1) & t < outages(k, 2);
    ho = plot(ax, ne(o, 2), ne(o, 1), '-', 'Color', verm, 'LineWidth', 2.5);
end
hstart = plot(ax, 0, 0, 'o', 'MarkerFaceColor', [0 0 0], 'MarkerEdgeColor', [0 0 0], ...
              'MarkerSize', 6);
axis(ax, 'equal');
ylab = {'Height [m]', 'Roll [deg]', 'Pitch [deg]'};
Y = {h, roll, pitch};
tiles = [2 4 6];
for i = 1:3
    ax = nexttile(tl, tiles(i));
    xlab = ''; if i == 3, xlab = 'Time [s]'; end
    pp_axes(ax, S, ylab{i}, xlab);
    [td, yd] = pp_decimate(t, Y{i}, S.max_points);
    plot(ax, td, yd, '-', 'Color', blue, 'LineWidth', S.line_w_main);
    xlim(ax, [0 t(end)]);
    pad = 0.05 * (max(Y{i}) - min(Y{i}));     % 5 % padding, so peaks stay inside
    ylim(ax, [min(Y{i}) - pad, max(Y{i}) + pad]);
    hs = pp_shade_outages(ax, outages, S);
    if i < 3, set(ax, 'XTickLabel', {}); end
end
pp_legend(tl, [ho hstart hs], {'Track in GNSS outage', 'Start (63.43 N, 10.39 E)', ...
          'GNSS outage'}, S, 3);
pp_export(fig, out_base);
fprintf('extent N %.1f km, E %.1f km, h %.0f-%.0f m, max |roll| %.1f deg\n', ...
        range(ne(:, 1)), range(ne(:, 2)), min(h), max(h), max(abs(roll)));
end

function R = ned_to_ecef(lat, lon)
%NED_TO_ECEF Rotation from the local NED frame at (lat, lon) [rad] to ECEF.
sl = sin(lat); cl = cos(lat); so = sin(lon); co = cos(lon);
R = [-sl * co, -so, -cl * co;
     -sl * so,  co, -cl * so;
      cl,       0,  -sl];
end

function R = quat_to_rot(q)
%QUAT_TO_ROT Rotation matrix of the unit quaternion q = (w, x, y, z).
w = q(1); x = q(2); y = q(3); z = q(4);
R = [1 - 2 * (y * y + z * z), 2 * (x * y - w * z),     2 * (x * z + w * y);
     2 * (x * y + w * z),     1 - 2 * (x * x + z * z), 2 * (y * z - w * x);
     2 * (x * z - w * y),     2 * (y * z + w * x),     1 - 2 * (x * x + y * y)];
end
