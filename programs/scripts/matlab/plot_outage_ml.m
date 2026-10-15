function plot_outage_ml(manifest, tag, out_dir, margin)
%PLOT_OUTAGE_ML Monte Carlo error and 3-sigma for each GNSS outage (MATLAB
%   port of programs/scripts/plot_outage_sigma.py).
%   manifest: TSV (run, pose, bias, method, csv) of run_longrange_matrix.sh.
%   For each outage +/- margin seconds (default 30), a 3x3 figure (position,
%   velocity, attitude) with, for each filter, the RMS error over all runs
%   (line) and the band [0, RMS 3-sigma] (shaded). For a consistent filter
%   the RMS error is about 1/3 of the band. Time from the outage start.
%   Output: <out_dir>/longrange_outage<k>_<len>s_<tag>.{pdf,png}
if nargin < 4 || isempty(margin), margin = 30; end
S = pp_style();
G = pp_grid_spec('nav');
M = cellfun(@string, readcell(manifest, 'FileType', 'text', 'Delimiter', '\t'));
keys = unique(M(:, 2) + "|" + M(:, 3), 'stable');
F = struct('E', {}, 'S3', {}, 'label', {}, 'color', {});
for k = 1:numel(keys)
    rows = M(M(:, 2) + "|" + M(:, 3) == keys(k), :);
    for r = 1:size(rows, 1)
        T = pp_read(rows(r, 5));
        if r == 1
            t = T.t; gnss = T.gnss;
            E = zeros(size(rows, 1), numel(t), numel(G)); S3 = E;
        end
        for p = 1:numel(G)
            E(r, :, p) = G(p).scale * T.(G(p).err);
            S3(r, :, p) = G(p).scale * T.(G(p).sig);
        end
    end
    [c, l] = pp_combo_color(S, rows(1, 2), rows(1, 3));
    F(end+1) = struct('E', E, 'S3', S3, 'label', l, 'color', c); %#ok<AGROW>
end
spans = pp_outage_spans(t, gnss);
n_runs = size(F(1).E, 1);
S.sigma_alpha = S.band_alpha(numel(F));
for o = 1:size(spans, 1)
    t0 = spans(o, 1); t1 = spans(o, 2);
    w = t >= t0 - margin & t <= t1 + margin;
    tr = t(w) - t0;
    dur = round(t1 - t0);
    [fig, tl] = pp_figure(S, 3, 3, 1400, 1110);
    hl = gobjects(0); ll = {};
    for p = 1:numel(G)
        ax = nexttile(tl, p);
        pp_axes(ax, S, G(p).row);
        title(ax, G(p).comp, 'Interpreter', 'latex', 'FontSize', S.axis_font_size - 2);
        for f = 1:numel(F)
            pp_sigma_band(ax, tr, sqrt(mean(F(f).S3(:, w, p).^2, 1))', F(f).color, S, 0);
        end
        for f = 1:numel(F)
            h = plot(ax, tr, sqrt(mean(F(f).E(:, w, p).^2, 1)), '-', ...
                     'Color', F(f).color, 'LineWidth', S.line_w_main);
            if p == 1, hl(end+1) = h; ll{end+1} = F(f).label; end %#ok<AGROW>
        end
        xlim(ax, [tr(1) tr(end)]);
        yl = ylim(ax); ylim(ax, [0 yl(2)]);
        hs = pp_shade_outages(ax, [0 t1 - t0], S);
        if p == 1, hl(end+1) = hs; ll{end+1} = 'GNSS outage'; end %#ok<AGROW>
        if p > 6
            xlabel(ax, 'Time from outage start [s]', 'Interpreter', 'latex', ...
                   'FontSize', S.axis_font_size);
        else
            set(ax, 'XTickLabel', {});
        end
    end
    pp_legend(tl, hl, ll, S, numel(hl));
    title(tl, sprintf('Outage %d (%d s): RMS error (line) and RMS $3\\sigma$ (band) over %d runs', ...
          o, dur, n_runs), 'Interpreter', 'latex', 'FontSize', S.axis_font_size);
    pp_export(fig, fullfile(out_dir, sprintf('longrange_outage%d_%ds_%s', o, dur, tag)));
end
end
