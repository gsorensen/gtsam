function plot_paper_nees_combined_ml(tsv, out_base, lag, blocks, fig_size, leg_cols)
%PLOT_PAPER_NEES_COMBINED_ML Sim 1 mean NEES, known and unknown heading in the
%same panels: known heading solid, unknown heading dash-dot (make_paper_outputs.m
%series).
%   tsv: nees_time.tsv (panel, line, block, t, gnss, nees, runs).
%   out_base: output file without extension (.pdf and .png are written).
%   lag: smoother lag(s) [s] of the panels "<Known|Unknown> heading, lag <lag>
%        s"; one column for each lag (titled "Lag <lag> s" if more than one).
%   blocks: string array of blocks, one row each (default ["Att" "Vel" "Pos"]).
%   fig_size: [width height] in pixels (default [660 720]).
%   leg_cols: legend columns (default 3).
%   Each colour is one filter. The 95 % band of the mean NEES (dashed), the
%   expected value 3 and the GNSS outage (shaded) are drawn, but not in the
%   legend; the legend has only the filters (the line styles and the band are
%   for the figure text). Ours is drawn on top of Van Loan (pp_draw_order).
S = pp_style();
T = readtable(tsv, 'FileType', 'text', 'Delimiter', '\t', 'TextType', 'string');
if nargin < 4 || isempty(blocks), blocks = ["Att" "Vel" "Pos"]; end
if nargin < 5 || isempty(fig_size), fig_size = [660 720]; end
if nargin < 6 || isempty(leg_cols), leg_cols = 3; end
priors = ["Known" "Unknown"];
styles = ["-" "-."];
ylab = containers.Map({'Att', 'Vel', 'Pos', 'AccB', 'GyrB'}, ...
    {'Attitude', 'Velocity', 'Position', 'Acc.\ bias', 'Gyro bias'});
nr = numel(blocks); nc = numel(lag);
all_panels = arrayfun(@(p) arrayfun(@(l) sprintf("%s heading, lag %g s", p, l), lag), ...
                      priors, 'UniformOutput', false);
lines = unique(T.line(ismember(T.panel, [all_panels{:}])), 'stable')';
[fig, tl] = pp_figure(S, nr, nc, fig_size(1), fig_size(2));
hl = gobjects(1, numel(lines));
for i = 1:nr
    for j = 1:nc
        panels = arrayfun(@(p) sprintf("%s heading, lag %g s", p, lag(j)), priors);
        ax = nexttile(tl);
        xlab = ''; if i == nr, xlab = 'Time [s]'; end
        lab = ''; if j == 1, lab = ylab(char(blocks(i))); end
        pp_axes(ax, S, lab, xlab);
        set(ax, 'YScale', 'log');
        P = T(ismember(T.panel, panels) & T.block == blocks(i), :);
        n = P.runs(1);
        band = chi2inv([0.025 0.975], 3 * n) / n;
        yline(ax, band(1), '--', 'Color', [0 0 0], 'LineWidth', S.line_w_sigma);
        yline(ax, band(2), '--', 'Color', [0 0 0], 'LineWidth', S.line_w_sigma);
        yline(ax, 3, '-', 'Color', [0 0 0], 'LineWidth', S.line_w_sigma);
        for q = 1:numel(priors)
            for k = pp_draw_order(lines)
                L = P(P.panel == panels(q) & P.line == lines(k), :);
                if isempty(L), continue; end
                [td, yd] = pp_decimate(L.t, L.nees, S.max_points);
                h = plot(ax, td, yd, styles(q), 'Color', pp_line_color(S, lines(k), k), ...
                         'LineWidth', S.line_w_main);
                if i == 1 && j == 1 && q == 1, hl(k) = h; end
            end
        end
        L = P(P.panel == panels(1) & P.line == P.line(1), :);
        xlim(ax, [L.t(1) L.t(end)]);
        ylim(ax, [0.5 30]);
        set(ax, 'YTick', [1 3 10]);
        pp_shade_outages(ax, pp_outage_spans(L.t, L.gnss), S);
        if i == 1 && nc > 1
            title(ax, sprintf('Lag %g s', lag(j)), 'Interpreter', 'latex', ...
                  'FontSize', S.axis_font_size);
        end
        if i < nr, set(ax, 'XTickLabel', {}); end
    end
end
pp_legend(tl, hl, cellstr(lines), S, leg_cols);
pp_export(fig, out_base);
end
