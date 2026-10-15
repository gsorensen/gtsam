function pp_plot_norms(series, out_base, opts)
%PP_PLOT_NORMS Error norm and 3-sigma magnitude of the Lie-group blocks.
%   One row per block (position, velocity, attitude): ||e(t)|| as a line and
%   [0, ||3 sigma||] as a shaded band, for all filters. With opts.block set to
%   'Position' | 'Velocity' | 'Attitude', only that block (one panel).
if nargin < 3, opts = struct(); end
S = pp_style();
S.sigma_alpha = S.band_alpha(numel(series));
B = blocks();
if isfield(opts, 'block'), B = B(strcmp({B.name}, opts.block)); end
[fig, tl] = pp_figure(S, numel(B), 1, 1100, 260 * numel(B) + 120);
hl = gobjects(0); ll = {};
for b = 1:numel(B)
    ax = nexttile(tl, b);
    pp_axes(ax, S, sprintf('%s [%s]', B(b).name, B(b).unit));
    for s = 1:numel(series)
        T = series(s).T;
        [td, s3] = pp_decimate(T.t, B(b).scale * vecnorm(T{:, B(b).sig}, 2, 2), S.max_points_band);
        pp_sigma_band(ax, td, s3, series(s).color, S, 0);
    end
    for s = 1:numel(series)
        T = series(s).T;
        [td, e] = pp_decimate(T.t, B(b).scale * vecnorm(T{:, B(b).err}, 2, 2), S.max_points);
        h = plot(ax, td, e, '-', ...
                 'Color', series(s).color, 'LineWidth', S.line_w_main);
        if b == 1, hl(end+1) = h; ll{end+1} = series(s).label; end %#ok<AGROW>
    end
    xlim(ax, [min(series(1).T.t) max(series(1).T.t)]);
    if b == numel(B)
        xlabel(ax, 'Time [s]', 'Interpreter', 'latex', 'FontSize', S.axis_font_size);
    else
        set(ax, 'XTickLabel', {});
    end
end
pp_legend(tl, hl, ll, S, numel(hl));
pp_export(fig, out_base);
end

function B = blocks()
d = 180 / pi;
B = struct('name', {'Position', 'Velocity', 'Attitude'}, 'unit', {'m', 'm/s', 'deg'}, ...
    'err', {{'pos_err_n','pos_err_e','pos_err_d'}, {'vel_err_n','vel_err_e','vel_err_d'}, ...
            {'att_err_roll','att_err_pitch','att_err_yaw'}}, ...
    'sig', {{'sig3_pos_n','sig3_pos_e','sig3_pos_d'}, {'sig3_vel_n','sig3_vel_e','sig3_vel_d'}, ...
            {'sig3_roll','sig3_pitch','sig3_yaw'}}, 'scale', {1, 1, d});
end
