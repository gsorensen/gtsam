function pp_plot_error_grid(series, kind, out_base, opts)
%PP_PLOT_ERROR_GRID Error and shaded 3-sigma band for several filters.
%   series: struct array with fields T (result table), label (LaTeX) and
%   color (RGB). kind: see pp_grid_spec. opts (all optional):
%     tlim      [t0 t1] time window (default: all)
%     shade     true: dark grey background where gnss == 0 (default true)
%     ylim_mode 'auto' (default) | 'half' | 'err' | 'end' | 'max', as in
%               plot_rmse_matrix_sigma.py; margin (default 1.25)
%     title     figure title (default: none, as in the papers)
%     err_fun   optional function (T, panel) -> error vector, to replace the
%               error column (e.g. attitude against an external reference)
if nargin < 4, opts = struct(); end
o = struct('tlim', [], 'shade', true, 'ylim_mode', 'auto', 'margin', 1.25, ...
           'title', '', 'err_fun', []);
for f = fieldnames(opts)', o.(f{1}) = opts.(f{1}); end
S = pp_style();
S.sigma_alpha = S.band_alpha(numel(series));
G = pp_grid_spec(kind);
nr = numel(G) / 3;
[fig, tl] = pp_figure(S, nr, 3, 1400, 330 * nr + 120);
hl = gobjects(0); ll = {};
for p = 1:numel(G)
    ax = nexttile(tl, p);
    pp_axes(ax, S, G(p).row);
    title(ax, G(p).comp, 'Interpreter', 'latex', 'FontSize', S.axis_font_size - 2);
    bnd = 0;
    for s = 1:numel(series)                       % bands first (behind)
        [t, e, s3] = panel_data(series(s).T, G(p), o);
        [tb, s3] = pp_decimate(t, s3, S.max_points_band);
        pp_sigma_band(ax, tb, s3, series(s).color, S);
        bnd = max(bnd, bound(e, s3, o.ylim_mode));
    end
    for s = 1:numel(series)                       % error lines on top
        [t, e] = panel_data(series(s).T, G(p), o);
        [td, e] = pp_decimate(t, e, S.max_points);
        h = plot(ax, td, e, '-', 'Color', series(s).color, 'LineWidth', S.line_w_main);
        if p == 1, hl(end+1) = h; ll{end+1} = series(s).label; end %#ok<AGROW>
    end
    if ~isempty(o.tlim), xlim(ax, o.tlim); else, xlim(ax, [min(t) max(t)]); end
    if bnd > 0 && isfinite(bnd), ylim(ax, [-1 1] * bnd * o.margin); end
    if o.shade && ismember('gnss', series(1).T.Properties.VariableNames)
        T = series(1).T;
        hs = pp_shade_outages(ax, pp_outage_spans(T.t, T.gnss), S);
        if p == 1 && ~isempty(hs), hl(end+1) = hs; ll{end+1} = 'GNSS outage'; end %#ok<AGROW>
    end
    if p > numel(G) - 3
        xlabel(ax, 'Time [s]', 'Interpreter', 'latex', 'FontSize', S.axis_font_size);
    else
        set(ax, 'XTickLabel', {});
    end
end
pp_legend(tl, hl, ll, S, numel(hl));
if ~isempty(o.title)
    title(tl, o.title, 'Interpreter', 'latex', 'FontSize', S.axis_font_size);
end
pp_export(fig, out_base);
end

function [t, e, s3] = panel_data(T, P, o)
t = T.t;
if isempty(o.err_fun), e = T.(P.err); else, e = o.err_fun(T, P); end
e = P.scale * e;
s3 = P.scale * T.(P.sig);
if ~isempty(o.tlim)
    k = t >= o.tlim(1) & t <= o.tlim(2);
    t = t(k); e = e(k); s3 = s3(k);
end
end

function b = bound(e, s3, mode)
% Per-panel y-limit (as plot_rmse_matrix_sigma.py): 'half' = peak |error|
% over the second half, 'err' = peak |error| over the last 5 %, 'end' =
% final 3-sigma, 'max' = peak 3-sigma; 'auto' = no limit.
e = e(isfinite(e)); s3 = s3(isfinite(s3));
b = 0;
switch mode
    case 'half', if ~isempty(e), b = max(abs(e(floor(end/2)+1:end))); end
    case 'err',  if ~isempty(e), b = max(abs(e(end - max(1, round(0.05*end)) + 1:end))); end
    case 'end',  if ~isempty(s3), b = abs(s3(end)); end
    case 'max',  if ~isempty(s3), b = max(abs(s3)); end
end
end
