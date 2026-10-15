function plot_bledar_pars_ml(results_dir, fig_dir, t_from, dune_csv, yaw_off_deg)
%PLOT_BLEDAR_PARS_ML BLEDAR with PARS aiding after the handover (run_bledar
%   --aiding pars): error and shaded 3-sigma band for the four filters, from
%   t_from (default 400 s, the handover). Position error against RTK (from
%   the result CSV); attitude error against the DUNE autopilot attitude
%   (export_dune_attitude.m), with the constant DUNE yaw offset yaw_off_deg
%   (default +2.31 deg, from bledar_yaw_init_analysis.py) removed. DUNE roll
%   and pitch differ from the estimate by ~1 deg (accuracy and mounting), so
%   the roll and pitch errors are only indicative.
%   Reads <results_dir>/bledar_{cb,gm}[_se23].csv. Output:
%     <fig_dir>/bledar_pars_error_3sigma.{pdf,png}  2x3: position, attitude
if nargin < 3 || isempty(t_from), t_from = 400; end
if nargin < 4 || isempty(dune_csv)
    dune_csv = '/Users/ghms/ws/ntnu/parnav/ieee_fusion_cs_df_data/aiding_proper/dune_attitude.csv';
end
if nargin < 5 || isempty(yaw_off_deg), yaw_off_deg = 2.31; end
S = pp_style();
D = pp_read(dune_csv);
ref = struct('roll', D.roll, 'pitch', D.pitch, ...
             'yaw', unwrap(D.yaw) - deg2rad(yaw_off_deg));
keys = {'SE3', 'cb', ''; 'SE3', 'gm', ''; 'SE23', 'cb', '_se23'; 'SE23', 'gm', '_se23'};
series = struct('T', {}, 'label', {}, 'color', {});
for k = 1:size(keys, 1)
    f = fullfile(results_dir, sprintf('bledar_%s%s.csv', keys{k, 2}, keys{k, 3}));
    if ~exist(f, 'file'), fprintf('skip (no csv): %s\n', f); continue; end
    T = pp_read(f);
    [c, l] = pp_combo_color(S, keys{k, 1}, keys{k, 2});
    series(end+1) = struct('T', T(T.t >= t_from, :), 'label', l, 'color', c); %#ok<AGROW>
end
if isempty(series), error('plot_bledar_pars_ml: no bledar_*.csv in %s', results_dir); end
pp_plot_error_grid(series, 'posatt', fullfile(fig_dir, 'bledar_pars_error_3sigma'), ...
                   struct('err_fun', @(T, P) att_vs_dune(T, P, D.time, ref)));
end

function e = att_vs_dune(T, P, rt, ref)
% Attitude error (estimate - DUNE) for the attitude panels; other panels
% keep the error column of the CSV.
c = struct('att_err_roll', 'roll', 'att_err_pitch', 'pitch', 'att_err_yaw', 'yaw');
if ~isfield(c, P.err), e = T.(P.err); return; end
a = c.(P.err);
r = interp1(rt, ref.(a), T.t, 'linear', NaN);
e = angle(exp(1i * (T.(a) - r)));
end
