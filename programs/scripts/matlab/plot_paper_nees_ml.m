function plot_paper_nees_ml(tsv, out_base, panels, blocks, xl, yl, fig_size, leg_cols, outage_legend, band_legend)
%PLOT_PAPER_NEES_ML Mean NEES over time for the paper sims (make_paper_outputs.m).
%   tsv: nees_time.tsv (panel, line, block, t, gnss, nees, runs).
%   out_base: output file without extension (.pdf and .png are written).
%   panels: string array of panel names, one column each (default: all).
%   blocks: string array of blocks, one row each (default: all).
%   xl: x limits [s] (default: full time); yl: y limits (default [0.5 30]).
%   fig_size: [width height] in pixels (default: from the panel count).
%   leg_cols: legend columns (default: one row).
%   outage_legend: false leaves the GNSS outage out of the legend (default true).
%   band_legend: false leaves the 95 % band out of the legend (default true).
%   Each line is one filter; the 95 % band of the mean NEES of 3 dof for the
%   number of runs (dashed), the expected value 3, and the GNSS outages
%   (shaded).
S = pp_style();
T = readtable(tsv, 'FileType', 'text', 'Delimiter', '\t', 'TextType', 'string');
if nargin < 3 || isempty(panels), panels = unique(T.panel, 'stable')'; end
if nargin < 4 || isempty(blocks), blocks = unique(T.block, 'stable')'; end
if nargin < 6 || isempty(yl), yl = [0.5 30]; end
lines = unique(T.line, 'stable')';
ylab = containers.Map({'Att', 'Vel', 'Pos', 'AccB', 'GyrB'}, ...
    {'Attitude', 'Velocity', 'Position', 'Acc.\ bias', 'Gyro bias'});
nr = numel(blocks); nc = numel(panels);
if nargin < 7 || isempty(fig_size), fig_size = [600 * nc + 200, 300 * nr]; end
[fig, tl] = pp_figure(S, nr, nc, fig_size(1), fig_size(2));
hl = gobjects(1, numel(lines)); ll = cellstr(lines); hb = gobjects(0); hs = gobjects(0);
for i = 1:nr
    for j = 1:nc
        ax = nexttile(tl);
        xlab = ''; if i == nr, xlab = 'Time [s]'; end
        lab = ''; if j == 1, lab = ylab(char(blocks(i))); end
        pp_axes(ax, S, lab, xlab);
        set(ax, 'YScale', 'log');
        P = T(T.panel == panels(j) & T.block == blocks(i), :);
        if isempty(P), continue; end
        n = P.runs(1);
        band = chi2inv([0.025 0.975], 3 * n) / n;
        hb = yline(ax, band(1), '--', 'Color', [0 0 0], 'LineWidth', S.line_w_sigma);
        yline(ax, band(2), '--', 'Color', [0 0 0], 'LineWidth', S.line_w_sigma);
        yline(ax, 3, '-', 'Color', [0 0 0], 'LineWidth', S.line_w_sigma);
        for k = pp_draw_order(lines)
            L = P(P.line == lines(k), :);
            if isempty(L), continue; end
            [td, yd] = pp_decimate(L.t, L.nees, S.max_points);
            h = plot(ax, td, yd, '-', 'Color', pp_line_color(S, lines(k), k), ...
                     'LineWidth', S.line_w_main);
            if i == 1 && j == 1, hl(k) = h; end
        end
        L = P(P.line == P.line(1), :);
        if nargin >= 5 && ~isempty(xl), xlim(ax, xl); else, xlim(ax, [L.t(1) L.t(end)]); end
        ylim(ax, yl);
        if nargin >= 7 && ~isempty(fig_size), set(ax, 'YTick', [1 3 10]); end
        h = pp_shade_outages(ax, pp_outage_spans(L.t, L.gnss), S);
        if ~isempty(h), hs = h; end
        if i == 1, title(ax, char(panels(j)), 'Interpreter', 'latex', ...
                         'FontSize', S.axis_font_size); end
        if i < nr, set(ax, 'XTickLabel', {}); end
    end
end
handles = hl; labels = ll;
if nargin < 10 || isempty(band_legend) || band_legend
    handles = [handles hb]; labels = [labels {sprintf('95 \\%% band for %d runs', n)}];
end
if nargin < 9 || isempty(outage_legend), outage_legend = true; end
if ~isempty(hs) && outage_legend
    handles = [handles hs]; labels = [labels {'GNSS outage'}];
end
if nargin < 8 || isempty(leg_cols), leg_cols = numel(handles); end
pp_legend(tl, handles, labels, S, leg_cols);
pp_export(fig, out_base);
end
