% plot_bledar_plus_f2_f4.m
% Flight 2 (three sub-flights, corrected TOV), flight 3 and flight 4
% outputs of run_bledar_plus.sh, against the reference of
% bledar_case_errors.m (position and yaw: RTK; roll, pitch and velocity:
% DUNE).
%   Flight 2: groups 2a, 2b, 2c (data/f2a..f2c), DF+CS and DF+baro.
%   Flight 3: group 3 (cases as plot_bledar_plus_f3.m), figures only here.
%   Flight 4: groups 4s (to the end of the R5 CS, 561 s) and 4l (full,
%             DF+CS with R1).
%
% Output (<root>/paper):
%   figures/bledar_plus_f<G>_err_pos.pdf, _err_vel, _err_att   error and
%                       +-3 sigma, one state, 3 x 1, single column, for
%                       G = 2a, 2b, 2c, 3, 4s, 4l
%   tables/bledar_plus_rmse_pos.tex, _rmse_vel, _rmse_att     RMSE after the
%                       handover, one state, flights 2a, 3, 4s, 4l (paper),
%                       single column
%   tables/bledar_plus_f2_rmse_rtk.tex                 RMSE after the handover
%   tables/bledar_plus_f2a_rmse_rtk.tex                the same, 2a only (paper)
%   tables/bledar_plus_f4_rmse_rtk.tex                 RMSE after the handover
%   figures/bledar_plus_locators.pdf                   RTK track, anchors and
%                       ground station, 3 x 1: 2a (start to landing), flight 3
%                       (from 466.54 s) and flight 4 (from 236 s), legend on
%                       top. Replaces the figure of plot_bledar_plus_paper.m,
%                       which read the old data/f2.
%   figures/bledar_plus_f2a_dop.pdf, _f3_, _f4_        HDOP / VDOP / PDOP
%                       along the RTK track, multilateration and DF+CS,
%                       single column (MATLAB version of plot_bledar_plus_dop.py)
% Usage: matlab -batch plot_bledar_plus_f2_f4   (root: env ROOT or T9 default)

clear; close all;
set(0, 'DefaultFigureVisible', 'off');
root = getenv('ROOT'); if isempty(root); root = '/Volumes/T9/bledar_plus'; end
fig_dir = fullfile(root, 'paper', 'figures'); tab_dir = fullfile(root, 'paper', 'tables');

pal = [hex2rgb('#009e73'); hex2rgb('#cc79a7'); hex2rgb('#0072b2'); hex2rgb('#e69f00');
       hex2rgb('#56b4e9'); hex2rgb('#d55e00'); hex2rgb('#f0e442'); hex2rgb('#000000')];
set(groot, 'defaultAxesFontSize', 8, 'defaultTextInterpreter', 'latex', ...
    'defaultAxesTickLabelInterpreter', 'latex', 'defaultLegendInterpreter', 'latex', ...
    'defaultLineLineWidth', 0.8, 'defaultAxesFontName', 'Times');
l_rear = [-0.310 0.156 -0.300]; l_front = [0.153 -0.019 -0.302];
b_head = l_front - l_rear;

% Groups: group, data folder, handover [s], table label, figure (true/false),
% cases {file, name, colour}. Colours as plot_bledar_plus_paper.m.
dfcs = {'est_dfcs.csv', 'DF+CS', pal(1,:)}; dfbaro = {'est_dfbaro.csv', 'DF+baro', pal(4,:)};
cs = {'est_cs.csv', 'CS multilateration', pal(3,:)}; uwb = {'est_uwb.csv', 'UWB multilateration', pal(6,:)};
f2 = {'2a', 'f2a', 1194.37, '2a', true, [dfcs; dfbaro];
      '2b', 'f2b', 1500.37, '2b', true, [dfcs; dfbaro];
      '2c', 'f2c', 1851.37, '2c', true, [dfcs; dfbaro]};
f4 = {'4s', 'f4', 286, 'To 561 s', true, [dfcs; cs; uwb];
      '4l', 'f4', 286, 'Full', true, [{'est_dfcs.csv', 'DF+CS (R1)', pal(1,:)}; cs; uwb]};
% Flight 3: the synthetic R5 run is in results/f3syn.
f3 = {'3', 'f3', 516.54, '3', true, [{'est_dfcs.csv', 'DF+CS (R3)', pal(1,:)};
                                     {'../f3syn/est_dfcs.csv', 'DF+CS (synthetic R5)', pal(2,:)}; cs]};

write_flight(f2, 'Sub-flight', 'bledar_plus_f2_rmse_rtk.tex', root, fig_dir, tab_dir, l_rear, b_head);
f2a = f2(1, :); f2a{5} = false;                    % paper: 2a only (figure made above)
rows = write_flight(f2a, 'Sub-flight', 'bledar_plus_f2a_rmse_rtk.tex', root, fig_dir, tab_dir, l_rear, b_head);
rows = [rows, write_flight(f3, '', '', root, fig_dir, tab_dir, l_rear, b_head)];
rows = [rows, write_flight(f4, 'Window', 'bledar_plus_f4_rmse_rtk.tex', root, fig_dir, tab_dir, l_rear, b_head)];

%% Tables: RMSE after the handover, one state each (single column)
state_table(rows, @(r) r.rm(1:5), {'N', 'E', 'D', 'Hor.', '3D'}, 'Position RMSE [m]', ...
            fullfile(tab_dir, 'bledar_plus_rmse_pos.tex'));
state_table(rows, @(r) r.rv, {'N', 'E', 'D', 'Hor.', '3D'}, 'Velocity RMSE [m/s]', ...
            fullfile(tab_dir, 'bledar_plus_rmse_vel.tex'));
state_table(rows, @(r) r.rm(6:8), {'Roll', 'Pitch', 'Yaw'}, 'Attitude RMSE [deg]', ...
            fullfile(tab_dir, 'bledar_plus_rmse_att.tex'));

%% Figure: locators and RTK track (single column, 3 x 1, legend on top)
cs_link_for_anchor = [5 4 2 1 3];
L = {'f2a', 1044.37, 1293.37, 'Flight 2a';          % start of the runs to landing
     'f3',  466.54,  inf,     'Flight 3';
     'f4',  236,     inf,     'Flight 4'};
fig = figure('Units', 'inches', 'Position', [1 1 3.5 7.6], 'Color', 'w', 'Visible', 'off');
tl = tiledlayout(fig, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:size(L, 1)
    dd = fullfile(root, 'data', L{i,1});
    g = readtable(fullfile(dd, 'gnss.csv')); g = g(g.carr == 2 & g.time >= L{i,2} & g.time <= L{i,3}, :);
    a = readtable(fullfile(dd, 'anchors.csv')); r = readmatrix(fullfile(dd, 'radio.csv'));
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on'); axis(ax, 'equal');
    h = plot(ax, g.e, g.n, '-', 'Color', pal(8,:), 'LineWidth', 0.5, 'DisplayName', 'RTK');
    for k = 1:5
        h(end+1) = plot(ax, a.e(k), a.n(k), 'o', 'MarkerSize', 5, 'LineWidth', 1.2, 'Color', pal(k,:), ...
                        'MarkerFaceColor', 'w', 'DisplayName', sprintf('UWB%d/R%d', k, cs_link_for_anchor(k))); %#ok<SAGROW>
    end
    h(end+1) = plot(ax, r(2), r(1), 'kp', 'MarkerSize', 8, 'MarkerFaceColor', pal(7,:), ...
                    'DisplayName', 'GS'); %#ok<SAGROW>
    pe = [g.e; a.e]; pn = [g.n; a.n]; d = 0.05 * max(range(pe), range(pn));
    xlim(ax, [min(pe) - d, max(pe) + d]); ylim(ax, [min(pn) - d, max(pn) + d]);
    ylabel(ax, 'North [m]'); title(ax, L{i,4});
    if i == 1; h_leg = h; end
end
xlabel(ax, 'East [m]');
lg = legend(nexttile(tl, 1), h_leg, 'Orientation', 'horizontal', 'NumColumns', 4, 'FontSize', 6);
lg.Layout.Tile = 'north'; lg.ItemTokenSize = [12 8];
exportgraphics(fig, fullfile(fig_dir, 'bledar_plus_locators.pdf'), 'ContentType', 'vector');

%% Figures: DOP along the RTK track (single column, legend on top)
% Multilateration: unit vectors anchor -> drone. DF+CS: d range/dp, d az/dp,
% d el/dp in the radio frame, weighted with W = diag(1, (s_cs/s_az)^2,
% (s_cs/s_el)^2), so that DOP * s_cs is the position std of one epoch.
% Sigmas: DF az, el [deg] = robust std (1.4826 MAD) of the residual against
% RTK after the handover; CS [m] as run_bledar_plus.sh (2a: the flight 4
% value, its own CS is not usable).
% Columns: data folder, start, handover, end [s], s_az, s_el [deg], s_cs [m].
Ldop = {'f2a', 1044.37, 1194.37, 1293.37, 0.81, 0.77, 1.27;
        'f3',  466.54,  516.54,  inf,     1.14, 0.69, 1.19;
        'f4',  236,     286,     1160,    2.91, 1.30, 1.27};
dop = @(Q) [sqrt(Q(1,1) + Q(2,2)), sqrt(Q(3,3)), sqrt(trace(Q))];
for li = 1:size(Ldop, 1)
    [fl, t0, tho, t1, s_az, s_el, s_cs] = Ldop{li, :};
    s_az = deg2rad(s_az); s_el = deg2rad(s_el);
    dd = fullfile(root, 'data', fl);
    g = readtable(fullfile(dd, 'gnss.csv')); g = g(g.carr == 2 & g.time >= t0 & g.time <= t1, :);
    a = readtable(fullfile(dd, 'anchors.csv')); A = [a.n a.e a.d];
    r = readmatrix(fullfile(dd, 'radio.csv')); t_rn = r(1:3); R_rn = reshape(r(4:12), 3, 3)';
    t_to = readmatrix(fullfile(dd, 'meta.csv'));
    Wd = diag([1, (s_cs / s_az)^2, (s_cs / s_el)^2]);
    P = [g.n g.e g.d]; n = size(P, 1); dml = nan(n, 3); ddc = nan(n, 3);
    for i = 1:n
        H = (P(i,:) - A) ./ vecnorm(P(i,:) - A, 2, 2);
        dml(i, :) = dop(inv(H' * H));
        v = R_rn' * (P(i,:) - t_rn)'; rr = norm(v); rh = hypot(v(1), v(2));
        J = [v' / rr; [-v(2), v(1), 0] / rh^2; [v(1)*v(3)/rh, v(2)*v(3)/rh, -rh] / rr^2];
        Hn = J * R_rn';
        ddc(i, :) = dop(inv(Hn' * Wd * Hn));
    end
    t = g.time - t_to;
    fig = figure('Units', 'inches', 'Position', [1 1 3.5 4.4], 'Color', 'w', 'Visible', 'off');
    tl = tiledlayout(fig, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    lbl = {'HDOP', 'VDOP', 'PDOP'}; col = [pal(3,:); pal(6,:); pal(8,:)];
    ttl = {'Multilateration', 'DF+CS'}; Dp = {dml, ddc};
    for j = 1:2
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on'); set(ax, 'YScale', 'log');
        h = gobjects(0);
        for k = 1:3
            h(k) = plot(ax, t, Dp{j}(:, k), '-', 'Color', col(k,:), 'LineWidth', 0.7, 'DisplayName', lbl{k});
        end
        xline(ax, tho - t_to, 'k:', 'LineWidth', 0.6, 'HandleVisibility', 'off');
        yt = [1; 2; 5] * 10.^(-2:3); yt = yt(:)';        % decimal labels on the log axis
        yl = ylim(ax); yt = yt(yt >= yl(1) & yt <= yl(2));
        if numel(yt) > 7; yt = yt(mod(log10(yt), 1) == 0); end   % wide range: 1, 10, 100 only
        set(ax, 'YTick', yt, 'YTickLabel', compose('%g', yt), 'YMinorGrid', 'off', 'XTickLabel', []);
        xlim(ax, t([1 end])); ylabel(ax, 'DOP'); title(ax, ttl{j}, 'FontWeight', 'normal');
        if j == 1; h_leg = h; end
    end
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    plot(ax, t, vecnorm(P - t_rn, 2, 2), '-', 'Color', pal(8,:), 'LineWidth', 0.7, 'DisplayName', 'Range to GS');
    plot(ax, t, -g.d, '-', 'Color', pal(1,:), 'LineWidth', 0.7, 'DisplayName', 'Height');
    xline(ax, tho - t_to, 'k:', 'LineWidth', 0.6, 'HandleVisibility', 'off');
    xlim(ax, t([1 end])); ylabel(ax, '[m]'); xlabel(ax, 'Time since take-off [s]');
    legend(ax, 'Location', 'northeast', 'FontSize', 6);
    lg = legend(nexttile(tl, 1), h_leg, 'Orientation', 'horizontal', 'FontSize', 7);
    lg.Layout.Tile = 'north';
    exportgraphics(fig, fullfile(fig_dir, ['bledar_plus_' fl '_dop.pdf']), 'ContentType', 'vector');
    m = t >= tho - t_to;
    fprintf('%s DOP after the handover, median: multilat. H %.2f V %.2f P %.2f; DF+CS H %.2f V %.2f P %.2f\n', ...
            fl, median(dml(m,:)), median(ddc(m,:)));
end

function rows = write_flight(G, col1, tab_name, root, fig_dir, tab_dir, l_rear, b_head)
    % Errors, figures (if asked) and one RMSE table (if tab_name is not
    % empty) for the groups G. rows: group, case name, rm and rv of each case.
    rows = struct('grp', {}, 'name', {}, 'rm', {}, 'rv', {});
    if isempty(tab_name); fid = -1; else; fid = fopen(fullfile(tab_dir, tab_name), 'w'); end
    pr = @(varargin) fid > 0 && fprintf(fid, varargin{:});
    pr('%% RMSE after the handover. Made by plot_bledar_plus_f2_f4.m\n');
    pr('\\begin{tabular}{llrrrrrrrr}\n\\toprule\n');
    pr(' & & \\multicolumn{5}{c}{Position [m]} & \\multicolumn{3}{c}{Attitude [deg]} \\\\\n');
    pr('\\cmidrule(lr){3-7}\\cmidrule(lr){8-10}\n');
    pr('%s & Aiding & N & E & D & Hor. & 3D & Roll & Pitch & Yaw \\\\\n\\midrule\n', col1);
    for gi = 1:size(G, 1)
        [grp, dfolder, tho, label, do_fig, C] = G{gi, :};
        S = bledar_load_reference(fullfile(root, 'data', dfolder));
        R = struct('T', {}, 'E', {}, 'S', {});
        if gi > 1; pr('\\midrule\n'); end
        for i = 1:size(C, 1)
            E = readtable(fullfile(root, 'results', ['f' grp], C{i,1}));
            [R(i).T, R(i).E, R(i).S, rm, rv] = bledar_case_errors(E, S, tho, l_rear, b_head);
            rows(end+1) = struct('grp', grp, 'name', C{i,2}, 'rm', rm, 'rv', rv); %#ok<AGROW>
            fprintf('F%-3s %-20s RMSE: N %.2f E %.2f D %.2f hor %.2f 3D %.2f m, roll %.2f pitch %.2f yaw %.2f deg\n', ...
                    grp, C{i,2}, rm);
            pr('%s & %s', label, C{i,2}); pr(' & %.2f', rm); pr(' \\\\\n');
            fprintf('     velocity RMSE: N %.3f E %.3f D %.3f hor %.3f 3D %.3f m/s\n', rv);
        end
        if do_fig
            st = {'pos', 1:3, {'$\delta p_N$ [m]', '$\delta p_E$ [m]', '$\delta p_D$ [m]'};
                  'vel', 7:9, {'$\delta v_N$ [m/s]', '$\delta v_E$ [m/s]', '$\delta v_D$ [m/s]'};
                  'att', 4:6, {'$\delta\phi$ [deg]', '$\delta\theta$ [deg]', '$\delta\psi$ [deg]'}};
            for k = 1:3
                bledar_plot_err_state(R, C(:,2), vertcat(C{:,3}), S, tho, st{k,2}, st{k,3}, ...
                                      fullfile(fig_dir, ['bledar_plus_f' grp '_err_' st{k,1} '.pdf']));
            end
        end
    end
    pr('\\bottomrule\n\\end{tabular}\n');
    if fid > 0; fclose(fid); end
end

function state_table(rows, val, cols, head, file)
    % One RMSE table for one state: flight, aiding, the columns cols.
    % Short aiding names so that the table fits in one column.
    nm = @(s) strrep(strrep(s, 'multilateration', 'mult.'), 'synthetic', 'syn.');
    nc = numel(cols);
    fid = fopen(file, 'w');
    fprintf(fid, '%% %s after the handover. Made by plot_bledar_plus_f2_f4.m\n', head);
    fprintf(fid, '\\begin{tabular}{ll%s}\n\\toprule\n', repmat('r', 1, nc));
    fprintf(fid, ' & & \\multicolumn{%d}{c}{%s} \\\\\n\\cmidrule(lr){3-%d}\n', nc, head, nc + 2);
    fprintf(fid, 'Flight & Aiding'); fprintf(fid, ' & %s', cols{:}); fprintf(fid, ' \\\\\n\\midrule\n');
    for i = 1:numel(rows)
        first = i == 1 || ~strcmp(rows(i).grp, rows(i-1).grp);
        if first && i > 1; fprintf(fid, '\\midrule\n'); end
        fprintf(fid, '%s & %s', repmat(rows(i).grp, 1, first), nm(rows(i).name));
        fprintf(fid, ' & %.2f', val(rows(i))); fprintf(fid, ' \\\\\n');
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
    fclose(fid);
end

function c = hex2rgb(h)
    c = sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
end
