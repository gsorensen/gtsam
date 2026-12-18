% plot_bledar_plus_f3.m
% Flight 3 (2026-11-03, MC landing) of run_bledar_plus: the R5 CS at the DF
% array has data only until 694 s. Three cases (run_bledar_plus.sh):
%   results/f3/est_dfcs.csv     DF + CS to R3 (--dfcs-link 3)
%   results/f3syn/est_dfcs.csv  DF + synthetic R5 range (cs_synth.csv,
%                               make_f3_synthetic_cs.m)
%   results/f3/est_cs.csv       CS multilateration
% Reference as plot_bledar_plus_paper.m: position and yaw against RTK, roll
% and pitch against DUNE (bledar_case_errors.m).
%
% Output (<root>/paper):
%   figures/bledar_plus_f3_err_all.pdf  error and +-3 sigma, all cases
%                                       (double column)
%   figures/bledar_plus_f3_ne.pdf       North-East RTK track, anchors /
%                                       reflectors and ground station
%                                       (single column, as the locators)
%   tables/bledar_plus_f3_rmse_rtk.tex  RMSE after the handover
%   <root>/results/f3/report_f3.md      results report (assumptions first)
% Usage: matlab -batch plot_bledar_plus_f3   (root: env ROOT or T9 default)

clear; close all;
set(0, 'DefaultFigureVisible', 'off');
root = getenv('ROOT'); if isempty(root); root = '/Volumes/T9/bledar_plus'; end
fig_dir = fullfile(root, 'paper', 'figures'); tab_dir = fullfile(root, 'paper', 'tables');
dd = fullfile(root, 'data', 'f3');

colour_palette = [
    hex2rgb('#009e73'); hex2rgb('#cc79a7'); hex2rgb('#0072b2'); hex2rgb('#e69f00');
    hex2rgb('#56b4e9'); hex2rgb('#d55e00'); hex2rgb('#f0e442'); hex2rgb('#000000')];
set(groot, 'defaultAxesFontSize', 8, 'defaultTextInterpreter', 'latex', ...
    'defaultAxesTickLabelInterpreter', 'latex', 'defaultLegendInterpreter', 'latex', ...
    'defaultLineLineWidth', 0.8, 'defaultAxesFontName', 'Times');
l_rear = [-0.310 0.156 -0.300]; l_front = [0.153 -0.019 -0.302];
b_head = l_front - l_rear;
tho = 516.54;                                      % handover = take-off

% Cases: results folder, file, name, colour
cases = {'f3',    'est_dfcs.csv', 'DF+CS (R3)',           colour_palette(1,:);
         'f3syn', 'est_dfcs.csv', 'DF+CS (synthetic R5)', colour_palette(2,:);
         'f3',    'est_cs.csv',   'CS multilateration',   colour_palette(3,:)};
nc = size(cases, 1);

%% Reference data of flight 3
S = bledar_load_reference(dd);

%% Errors and RMSE
rmse = nan(nc, 8);                                 % N E D hor 3D roll pitch yaw
for i = 1:nc
    E = readtable(fullfile(root, 'results', cases{i,1}, cases{i,2}));
    [R(i).T, R(i).E, R(i).S, rmse(i,:)] = bledar_case_errors(E, S, tho, l_rear, b_head); %#ok<SAGROW>
    fprintf('F3 %-22s RMSE: N %.2f E %.2f D %.2f hor %.2f 3D %.2f m, roll %.2f pitch %.2f yaw %.2f deg\n', ...
            cases{i,3}, rmse(i,:));
end

%% Figure: all cases, error and +-3 sigma (shaded, colour of the case)
bledar_plot_err_all(R, cases(:,3), vertcat(cases{:,4}), S, tho, ...
                    fullfile(fig_dir, 'bledar_plus_f3_err_all.pdf'));

%% Figure: North-East RTK track (estimation window), anchors and ground station
t0 = 466.54;                                       % start of the runs
a = readtable(fullfile(dd, 'anchors.csv')); A = [a.n a.e a.d];
r = readmatrix(fullfile(dd, 'radio.csv')); t_rn = r(1:3);
cs_link_for_anchor = [5 4 2 1 3];
fig = figure('Units', 'inches', 'Position', [1 1 3.5 3.6], 'Color', 'w', 'Visible', 'off');
ax = axes(fig); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on'); axis(ax, 'equal');
m = S.rtk_t >= t0;
plot(ax, S.rtk_p(m, 2), S.rtk_p(m, 1), '-', 'Color', colour_palette(8,:), 'LineWidth', 0.5, ...
     'DisplayName', 'RTK GNSS');
for k = 1:5
    plot(ax, A(k, 2), A(k, 1), 'o', 'MarkerSize', 5, 'LineWidth', 1.2, 'Color', colour_palette(k,:), ...
         'MarkerFaceColor', 'w', 'DisplayName', sprintf('UWB %d / R%d', k, cs_link_for_anchor(k)));
end
plot(ax, t_rn(2), t_rn(1), 'kp', 'MarkerSize', 8, 'MarkerFaceColor', colour_palette(7,:), ...
     'DisplayName', 'Ground station (DF)');
xlabel(ax, 'East [m]'); ylabel(ax, 'North [m]');
pe = [S.rtk_p(m, 2); A(:, 2)]; pn = [S.rtk_p(m, 1); A(:, 1)];
xlim(ax, [min(pe) - 4, max(pe) + 4]); ylim(ax, [min(pn) - 4, max(pn) + 4]);
legend(ax, 'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 6);
exportgraphics(fig, fullfile(fig_dir, 'bledar_plus_f3_ne.pdf'), 'ContentType', 'vector');

%% RMSE table (LaTeX, booktabs)
fid = fopen(fullfile(tab_dir, 'bledar_plus_f3_rmse_rtk.tex'), 'w');
fprintf(fid, '%% Flight 3 RMSE after the handover. Made by plot_bledar_plus_f3.m\n');
fprintf(fid, '\\begin{tabular}{lrrrrrrrr}\n\\toprule\n');
fprintf(fid, ' & \\multicolumn{5}{c}{Position [m]} & \\multicolumn{3}{c}{Attitude [deg]} \\\\\n');
fprintf(fid, '\\cmidrule(lr){2-6}\\cmidrule(lr){7-9}\n');
fprintf(fid, 'Aiding & N & E & D & Hor. & 3D & Roll & Pitch & Yaw \\\\\n\\midrule\n');
for i = 1:nc
    fprintf(fid, '%s', cases{i,3}); fprintf(fid, ' & %.2f', rmse(i,:)); fprintf(fid, ' \\\\\n');
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
fclose(fid);

%% Results report: assumptions and processing first, then the results
fid = fopen(fullfile(root, 'results', 'f3', 'report_f3.md'), 'w');
fprintf(fid, '# Flight 3 (MC landing): DF+CS without the array CS\n\n');
fprintf(fid, '## Assumptions and processing\n\n');
fprintf(fid, ['- Data: flight 3 of 2026-11-03 (session 113744, set-up 2), `data/f3` from ' ...
              '`export_t9_estimation.m`. Take-off %.2f s; in the air about 518-1610 s; ' ...
              'mostly vertical, up to about 308 m, within about 20 m of the ground station.\n'], S.t_takeoff);
fprintf(fid, ['- The CS reflector at the DF array (R5) has data only until 694 s. ' ...
              'So flight 3 has no real DF + CS(R5) after that.\n']);
fprintf(fid, ['- Estimator: `run_bledar_plus` (fixed-lag smoother, lag 5 s, Geman-McClure c = 1). ' ...
              'GNSS and dual-antenna heading from %.2f s until the handover at take-off (%.2f s), ' ...
              'then only the aiding of the case.\n'], tho - 50, tho);
fprintf(fid, '- Sigmas: DF azimuth and elevation 5 deg (as the other flights); CS 1.19 m.\n');
fprintf(fid, ['- CS sigma and offsets are in-sample: the robust std (1.4826 MAD) and the median ' ...
              'of each reflector of z - |p_RTK - p_Rl| after the handover, from the same RTK ' ...
              'that is the reference (`make_f3_synthetic_cs.m`). Offsets R1..R5: ' ...
              '2.741, 2.644, 2.192, 2.477, 3.613 m. Antenna lever arm ignored.\n']);
fprintf(fid, ['- Case DF+CS (R3): DF from the array + the measured CS range to R3 ' ...
              '(the reflector with the most ranges in the air), with the R3 offset. ' ...
              'The DF ray from the array crosses the sphere around R3 once while the drone ' ...
              'is farther from R3 than the array is.\n']);
fprintf(fid, ['- Case DF+CS (synthetic R5): **not a measurement.** The R5 range is ' ...
              '|p_RTK(t) - t_rn| + (r_R3(t) - median r_R3), at the R3 time stamps: the RTK range ' ...
              'to the array plus the measured R3 residual without its offset (offset 0 in the ' ...
              'estimator). It has the real R3 noise and outages, but the range comes from the ' ...
              'reference, so it is optimistic. Its error is not independent of the R3 case.\n']);
fprintf(fid, ['- Case CS multilateration: all measured CS ranges R1..R5 (R5 until 694 s), with the offsets, ' ...
              'and Geman-McClure **c = 3** (all other cases and flights: c = 1). Near the top ' ...
              '(230-308 m, 960-1100 s) the CS stops for most of the time and HDOP is 15-20. ' ...
              'With c = 1 the kernel then rejects all ranges and the run diverges (horizontal ' ...
              'RMSE 11 km); c = 2, 3 and 5 recover (12.2, 10.0 and 9.2 m). The mean horizontal ' ...
              'NEES is about 5 (expected 2) for all of these, so the covariance is too small.\n']);
fprintf(fid, ['- Reference: position (GNSS antenna) and yaw against RTK; roll and pitch against DUNE. ' ...
              'The yaw includes the offset of about 3.3 deg between the RTK heading and the ' ...
              'IMU yaw (not removed).\n\n']);
fprintf(fid, '## RMSE after the handover\n\n');
fprintf(fid, '| Aiding | N [m] | E [m] | D [m] | Hor. [m] | 3D [m] | Roll [deg] | Pitch [deg] | Yaw [deg] |\n');
fprintf(fid, '|---|---|---|---|---|---|---|---|---|\n');
for i = 1:nc
    fprintf(fid, '| %s', cases{i,3}); fprintf(fid, ' | %.2f', rmse(i,:)); fprintf(fid, ' |\n');
end
fprintf(fid, '\nFigure: `paper/figures/bledar_plus_f3_err_all.pdf`. Table: `paper/tables/bledar_plus_f3_rmse_rtk.tex`.\n');
fclose(fid);
fprintf('Wrote the figure, the table and %s\n', fullfile(root, 'results', 'f3', 'report_f3.md'));

function c = hex2rgb(h)
    c = sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
end
