function plot_paper_nees_ml(tsv, out_base, panels, blocks, xl, yl)
%PLOT_PAPER_NEES_ML Mean NEES over time for the paper sims (paper_sims.py).
%   tsv: nees_time.tsv (panel, line, block, t, gnss, nees, runs).
%   out_base: output file without extension (.pdf and .png are written).
%   panels: string array of panel names, one column each (default: all).
%   blocks: string array of blocks, one row each (default: all).
%   xl: x limits [s] (default: full time); yl: y limits (default [0.5 30]).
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
    {'Attitude NEES [-]', 'Velocity NEES [-]', 'Position NEES [-]', ...
     'Acc.\ bias NEES [-]', 'Gyro bias NEES [-]'});
nr = numel(blocks); nc = numel(panels);
[fig, tl] = pp_figure(S, nr, nc, 600 * nc + 200, 300 * nr);
hl = gobjects(0); ll = {}; hb = gobjects(0); hs = gobjects(0);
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
        for k = 1:numel(lines)
            L = P(P.line == lines(k), :);
            if isempty(L), continue; end
            [td, yd] = pp_decimate(L.t, L.nees, S.max_points);
            h = plot(ax, td, yd, '-', 'Color', S.palette(k, :), ...
                     'LineWidth', S.line_w_main);
            if i == 1 && j == 1, hl(end+1) = h; ll{end+1} = char(lines(k)); end %#ok<AGROW>
        end
        L = P(P.line == P.line(1), :);
        if nargin >= 5 && ~isempty(xl), xlim(ax, xl); else, xlim(ax, [L.t(1) L.t(end)]); end
        ylim(ax, yl);
        h = pp_shade_outages(ax, pp_outage_spans(L.t, L.gnss), S);
        if ~isempty(h), hs = h; end
        if i == 1, title(ax, char(panels(j)), 'Interpreter', 'latex', ...
                         'FontSize', S.axis_font_size); end
        if i < nr, set(ax, 'XTickLabel', {}); end
    end
end
handles = [hl hb]; labels = [ll {sprintf('95 \\%% band for %d runs', n)}];
if ~isempty(hs), handles = [handles hs]; labels = [labels {'GNSS outage'}]; end
pp_legend(tl, handles, labels, S, numel(handles));
pp_export(fig, out_base);
end
