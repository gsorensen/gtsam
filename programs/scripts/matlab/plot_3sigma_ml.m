function plot_3sigma_ml(results_dir, prefix, fig_dir, mc_runs, t_from)
%PLOT_3SIGMA_ML MATLAB port of the figures of visualisations/plot_3sigma.py.
%   Reads <results_dir>/<prefix>{cb,gm}[_se23][_runNN].csv (the four filters
%   that exist) and writes to fig_dir:
%     3sigma_comparison       5x3 error + 3-sigma grid (run 01)
%     lie_group_error_3sigma  3x3 grid of position, velocity, attitude
%     lie_group_norm          error norms with 3-sigma magnitude
%     lie_group_<block>       one norm figure for each block
%   mc_runs (default 1): with > 1, the files have the suffix _runNN; the
%   figures show run 01.
%   t_from (default -Inf): leave out the rows before this time.
if nargin < 4 || isempty(mc_runs), mc_runs = 1; end
if nargin < 5 || isempty(t_from), t_from = -Inf; end
S = pp_style();
keys = {'SE3', 'cb', ''; 'SE3', 'gm', ''; 'SE23', 'cb', '_se23'; 'SE23', 'gm', '_se23'};
series = struct('T', {}, 'label', {}, 'color', {});
for k = 1:size(keys, 1)
    Ts = {};
    for r = 1:max(mc_runs, 1)
        sfx = '';
        if mc_runs > 1, sfx = sprintf('_run%02d', r); end
        f = fullfile(results_dir, sprintf('%s%s%s%s.csv', prefix, keys{k, 2}, keys{k, 3}, sfx));
        if exist(f, 'file')
            T = pp_read(f);
            Ts{end+1} = T(T.t >= t_from, :); %#ok<AGROW>
        end
    end
    if isempty(Ts), continue; end
    [c, l] = pp_combo_color(S, keys{k, 1}, keys{k, 2});
    series(end+1) = struct('T', Ts{1}, 'label', l, 'color', c); %#ok<AGROW>
end
if isempty(series), error('plot_3sigma_ml: no %s*.csv in %s', prefix, results_dir); end
pp_plot_error_grid(series, 'all', fullfile(fig_dir, '3sigma_comparison'));
pp_plot_error_grid(series, 'nav', fullfile(fig_dir, 'lie_group_error_3sigma'));
pp_plot_norms(series, fullfile(fig_dir, 'lie_group_norm'));
for b = {'Position', 'Velocity', 'Attitude'}
    pp_plot_norms(series, fullfile(fig_dir, ['lie_group_' lower(b{1})]), struct('block', b{1}));
end
end
