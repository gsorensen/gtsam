function plot_sim1_profile_ml(csv, out_base)
%PLOT_SIM1_PROFILE_ML Sim 1 flight profile for one column (paper figure
%   sim1_profile): height, roll and pitch, and the body-rate norm over time,
%   with the GNSS outage shaded.
%   csv: clean generator CSV of run 01 (run_takeoff_mems_simulation.m:
%        takeoff_mems_01_100Hz_aided_at_1Hz_cpp.csv; no header).
%   out_base: output file without extension (.pdf and .png are written).
S = pp_style();
d = readmatrix(csv, 'FileType', 'text');
t = d(:, 24);
h = -d(:, 4);                                   % height = -down position
q = d(:, 8:11);                                 % body-to-NED quaternion (w, x, y, z)
w = vecnorm(d(:, 15:17), 2, 2);                 % body-rate norm [rad/s]
roll  = rad2deg(atan2(2 * (q(:, 3) .* q(:, 4) + q(:, 1) .* q(:, 2)), ...
                      1 - 2 * (q(:, 2) .^ 2 + q(:, 3) .^ 2)));
pitch = rad2deg(-asin(min(max(2 * (q(:, 2) .* q(:, 4) - q(:, 1) .* q(:, 3)), -1), 1)));
outage = [600 630];
blue = S.palette(3, :); green = S.palette(1, :);

[fig, tl] = pp_figure(S, 3, 1, 660, 620);
ax = nexttile(tl);
pp_axes(ax, S, 'Height [m]', '');
plot_line(ax, S, t, h, blue);
finish(ax, S, t, outage, true);
ax = nexttile(tl);
pp_axes(ax, S, 'Angle [deg]', '');
hr = plot_line(ax, S, t, roll, blue);
hp = plot_line(ax, S, t, pitch, green);
ylim(ax, [-70 70]);
hs = finish(ax, S, t, outage, true);
ax = nexttile(tl);
pp_axes(ax, S, '$\|\omega\|$ [rad/s]', 'Time [s]');
plot_line(ax, S, t, w, blue);
finish(ax, S, t, outage, false);
pp_legend(tl, [hr hp hs], {'Roll', 'Pitch', 'GNSS outage'}, S, 3);
pp_export(fig, out_base);
fprintf('t_end %.1f s, h %.1f-%.1f m, max |roll| %.1f deg, max |omega| %.2f rad/s\n', ...
        t(end), min(h), max(h), max(abs(roll)), max(w));
end

function h = plot_line(ax, S, t, y, c)
[td, yd] = pp_decimate(t, y, S.max_points);
h = plot(ax, td, yd, '-', 'Color', c, 'LineWidth', S.line_w_main);
end

function hs = finish(ax, S, t, outage, no_xlabels)
xlim(ax, [0 t(end)]);
yl = ylim(ax); c = get(ax, 'Children'); y = [];
for k = 1:numel(c), y = [y; c(k).YData(:)]; end %#ok<AGROW>
if strcmp(ax.YLimMode, 'auto')              % 5 % padding, so peaks stay inside
    pad = 0.05 * (max(y) - min(y)); ylim(ax, [min(y) - pad, max(y) + pad]);
else
    ylim(ax, yl);
end
hs = pp_shade_outages(ax, outage, S);
if no_xlabels, set(ax, 'XTickLabel', {}); end
end
