function plot_bledar_ml(results_dir, fig_dir, name, t_from, dune_dir, yaw_off_deg, ...
                        tab_file, t_table, case_text)
%PLOT_BLEDAR_ML BLEDAR (run_bledar) against the DUNE autopilot, which is
%   independent of the RTK aiding: error and shaded 3-sigma band for the four
%   filters, from t_from (e.g. 400 s, the PARS handover; default 10 s).
%   Position, velocity and attitude against DUNE (dune_state.csv,
%   export_dune_state.m, DUNE time corrected to the SentiBoard time).
%   The DUNE position has a nearly constant offset to RTK (standalone GNSS);
%   its mean (dune_offset.csv: mean DUNE - RTK) is removed from the DUNE
%   position. The constant DUNE yaw offset yaw_off_deg (default +2.31 deg)
%   is removed; DUNE roll and pitch differ from the estimate by ~1 deg, so
%   they are only indicative.
%   Reads <results_dir>/bledar_{cb,gm}[_se23].csv. Output:
%     <fig_dir>/<name>_error_3sigma.{pdf,png}  3x3: position, velocity, attitude
%     <fig_dir>/<name>_rms_dune.tsv            RMS error against DUNE
%     tab_file (optional, e.g. <name>_rmse_dune_table.tex): LaTeX table of
%       the RMSE against DUNE from t_table [s] (default t_from) for the four
%       filters, in the format of bledar_pars_table.py: norm and axes of
%       position, velocity and attitude. case_text describes the flight in
%       the caption (e.g. 'with GNSS aiding').
if nargin < 4 || isempty(t_from), t_from = 10; end
if nargin < 5 || isempty(dune_dir)
    dune_dir = '/Users/ghms/ws/ntnu/parnav/ieee_fusion_cs_df_data/aiding_proper';
end
if nargin < 6 || isempty(yaw_off_deg), yaw_off_deg = 2.31; end
if nargin < 7, tab_file = ''; end
if nargin < 8 || isempty(t_table), t_table = t_from; end
if nargin < 9, case_text = ''; end
S = pp_style();
N = pp_read(fullfile(dune_dir, 'dune_state.csv'));
O = pp_read(fullfile(dune_dir, 'dune_offset.csv'));
fprintf(['DUNE position offset to RTK (mean DUNE - RTK, %d epochs, %.0f..%.0f s): ' ...
         '[%.2f %.2f %.2f] m. Removed from the DUNE position.\n'], ...
        O.n, O.t0, O.t1, O.pn, O.pe, O.pd);
fprintf('DUNE yaw offset %+.2f deg. Removed from the DUNE yaw.\n', yaw_off_deg);
ref = struct('t_att', N.time, 'roll', N.roll, 'pitch', N.pitch, ...
             'yaw', unwrap(N.yaw) - deg2rad(yaw_off_deg), 't_nav', N.time, ...
             'pos_n', N.pn - O.pn, 'pos_e', N.pe - O.pe, 'pos_d', N.pd - O.pd, ...
             'vel_n', N.vn, 'vel_e', N.ve, 'vel_d', N.vd);
keys = {'SE3', 'cb', ''; 'SE3', 'gm', ''; 'SE23', 'cb', '_se23'; 'SE23', 'gm', '_se23'};
series = struct('T', {}, 'label', {}, 'color', {});
for k = 1:size(keys, 1)
    f = fullfile(results_dir, sprintf('bledar_%s%s.csv', keys{k, 2}, keys{k, 3}));
    if ~exist(f, 'file'), fprintf('skip (no csv): %s\n', f); continue; end
    T = pp_read(f);
    [c, l] = pp_combo_color(S, keys{k, 1}, keys{k, 2});
    series(end+1) = struct('T', T(T.t >= t_from, :), 'label', l, 'color', c); %#ok<AGROW>
end
if isempty(series), error('plot_bledar_ml: no bledar_*.csv in %s', results_dir); end
err_fun = @(T, P) vs_dune(T, P, ref);
pp_plot_error_grid(series, 'nav', fullfile(fig_dir, [name '_error_3sigma']), ...
                   struct('err_fun', err_fun));

% RMS error against DUNE (position, velocity, attitude per axis).
G = pp_grid_spec('nav');
fid = fopen(fullfile(fig_dir, [name '_rms_dune.tsv']), 'w');
fprintf(fid, 'filter'); fprintf(fid, '\t%s', G.err); fprintf(fid, '\n');
fprintf('RMS error against DUNE from %g s (pos [m], vel [m/s], att [deg]):\n', t_from);
for s = 1:numel(series)
    r = arrayfun(@(P) P.scale * sqrt(mean(err_fun(series(s).T, P).^2, 'omitnan')), G);
    lab = regexprep(series(s).label, '[\$_{}]', '');
    fprintf(fid, '%s', lab); fprintf(fid, '\t%.4f', r); fprintf(fid, '\n');
    fprintf('  %-10s pos %s  vel %s  att %s\n', lab, mat2str(r(1:3)', 3), ...
            mat2str(r(4:6)', 3), mat2str(r(7:9)', 3));
end
fclose(fid);
if ~isempty(tab_file)
    write_dune_table(series, err_fun, tab_file, t_table, case_text, name);
end
end

function write_dune_table(series, err_fun, tab_file, t_table, case_text, name)
% LaTeX RMSE table against DUNE from t_table (four filters, norm and axes).
% All LaTeX lines are written as literal text (fprintf '%s').
if numel(series) ~= 4
    error('plot_bledar_ml: the DUNE table needs all four filters');
end
G = pp_grid_spec('nav');
names = {'Position', 'Velocity', 'Attitude'};
units = {'m', 'm/s', 'deg'};
axes_ = {{'Position N [m]', 'Position E [m]', 'Position D [m]'}, ...
         {'Velocity N [m/s]', 'Velocity E [m/s]', 'Velocity D [m/s]'}, ...
         {'Roll [deg]', 'Pitch [deg]', 'Yaw [deg]'}};
rows = {}; vals = zeros(0, 4);
for b = 1:3
    E = cell(1, 4);
    for s = 1:4
        T = series(s).T(series(s).T.t >= t_table, :);
        E{s} = cell2mat(arrayfun(@(P) P.scale * err_fun(T, P), G(3*b-2:3*b)', ...
                                 'UniformOutput', false));
    end
    rows{end+1} = [names{b} ' [' units{b} ']']; %#ok<AGROW>
    vals(end+1, :) = cellfun(@(e) sqrt(mean(sum(e(all(~isnan(e), 2), :).^2, 2))), E); %#ok<AGROW>
    for k = 1:3
        rows{end+1} = axes_{b}{k}; %#ok<AGROW>
        vals(end+1, :) = cellfun(@(e) sqrt(mean(e(:, k).^2, 'omitnan')), E); %#ok<AGROW>
    end
end
labels = {'SE(3)+CB', 'SE(3)+GM', 'SE$_2$(3)+CB', 'SE$_2$(3)+GM'};
L = {'% Requires \usepackage{booktabs} and \usepackage{xcolor}.', ...
     '\begin{table*}[!t]', '\renewcommand{\arraystretch}{1.2}', ...
     ['\caption{BLEDAR multirotor flight ' case_text ': RMSE against the ' ...
      'DUNE autopilot estimate from ' num2str(t_table) '\,s, and relative ' ...
      'improvement over SE(3)+CB. DUNE is not ground truth: the mean DUNE ' ...
      'position offset to RTK and the constant DUNE yaw offset are removed, ' ...
      'and DUNE roll and pitch differ from the estimate by about 1\,deg, so ' ...
      'the attitude values are only indicative.}'], ...
     ['\label{tab:rmse_' name '_dune}'], '\centering', ...
     '\begin{tabular}{lcccc|ccccl}', '\toprule', ...
     ' & \multicolumn{4}{c}{RMSE} & \multicolumn{4}{|c}{\% Improvement} &  \\', ...
     '\cmidrule(lr){2-5} \cmidrule(lr){6-9}', ...
     ['Substate & SE(3)+CB & SE(3)+GM & SE$_2$(3)+CB & SE$_2$(3)+GM & GM & ' ...
      'SE$_2$(3) & SE$_2$(3)+GM & SE(3)$\rightarrow$SE$_2$(3) GM & Lowest RMSE \\'], ...
     '\midrule'};
for r = 1:numel(rows)
    v = vals(r, :);
    p = [(v(1) - v(2)) / v(1), (v(1) - v(3)) / v(1), (v(1) - v(4)) / v(1), ...
         (v(2) - v(4)) / v(2)] * 100;
    [~, ib] = min(v);
    cells = [rows(r), arrayfun(@(x) sprintf('%.3f', x), v, 'UniformOutput', false), ...
             arrayfun(@pct_cell, p, 'UniformOutput', false), labels(ib)];
    L{end+1} = [strjoin(cells, ' & ') ' \\']; %#ok<AGROW>
end
L = [L, {'\bottomrule', '\end{tabular}', '\end{table*}'}];
fid = fopen(tab_file, 'w');
fprintf(fid, '%s\n', L{:});
fclose(fid);
fprintf('wrote %s (RMSE against DUNE from %g s)\n', tab_file, t_table);
end

function c = pct_cell(v)
% Improvement in %, green if better, red if worse (as bledar_pars_table.py).
if v > 0, col = 'green!55!black'; else, col = 'red'; end
c = ['\textcolor{' col '}{' sprintf('%.2f', v) '}'];
end

function e = vs_dune(T, P, ref)
% Estimate - DUNE for position, velocity and attitude panels.
att = struct('att_err_roll', 'roll', 'att_err_pitch', 'pitch', 'att_err_yaw', 'yaw');
if isfield(att, P.err)
    a = att.(P.err);
    e = angle(exp(1i * (T.(a) - interp1(ref.t_att, ref.(a), T.t, 'linear', NaN))));
else  % pos_err_n -> pos_n, vel_err_e -> vel_e, ...
    c = strrep(P.err, '_err', '');
    e = T.(c) - interp1(ref.t_nav, ref.(c), T.t, 'linear', NaN);
end
end
