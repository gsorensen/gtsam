function plot_gm_cb_outages_ml(manifest, tag, out_dir, pose)
%PLOT_GM_CB_OUTAGES_ML GM against CB in the GNSS outages, one compact figure.
%   manifest: TSV (run, pose, bias, method, csv) of run_longrange_matrix.sh.
%   pose: 'SE23' (default) or 'SE3'; the two give the same result here.
%   Columns: the outages. Rows: horizontal position, vertical position and
%   yaw. For CB and GM: the RMS error over all runs (solid) and the RMS
%   3-sigma (dashed), against the time from the outage start. Each panel
%   gives the reduction of the RMS error by GM at the end of the outage.
%   Output: <out_dir>/longrange_gm_cb_outages_<tag>.{pdf,png}
if nargin < 4 || isempty(pose), pose = "SE23"; end
S = pp_style();
M = cellfun(@string, readcell(manifest, 'FileType', 'text', 'Delimiter', '\t'));
biases = ["cb", "gm"];
names = ["CB", "GM"];
% Quantities: horizontal and vertical position [m], yaw [deg].
Q = struct('ylab', {'Horizontal pos. [m]', 'Vertical pos. [m]', 'Yaw [deg]'});
for b = 1:2
    rows = M(M(:, 2) == pose & M(:, 3) == biases(b), :);
    for r = 1:size(rows, 1)
        T = pp_read(rows(r, 5));
        if r == 1
            t = T.t; gnss = T.gnss;
            E = zeros(size(rows, 1), numel(t), 3); S3 = E;
        end
        E(r, :, 1) = hypot(T.pos_err_n, T.pos_err_e);
        E(r, :, 2) = abs(T.pos_err_d);
        E(r, :, 3) = abs(rad2deg(T.att_err_yaw));
        S3(r, :, 1) = hypot(T.sig3_pos_n, T.sig3_pos_e);
        S3(r, :, 2) = T.sig3_pos_d;
        S3(r, :, 3) = rad2deg(T.sig3_yaw);
    end
    [c, ~] = pp_combo_color(S, pose, biases(b));
    F(b) = struct('E', E, 'S3', S3, 'color', c); %#ok<AGROW>
end
spans = pp_outage_spans(t, gnss);
n_out = size(spans, 1);
n_runs = size(F(1).E, 1);
[fig, tl] = pp_figure(S, 3, n_out, 1500, 900);
hl = gobjects(0); ll = {};
for q = 1:3
    for o = 1:n_out
        t0 = spans(o, 1); t1 = spans(o, 2);
        w = t >= t0 & t < t1;   % up to the last sample in the outage
        tr = t(w) - t0;
        ax = nexttile(tl, (q - 1) * n_out + o);
        ylab = ''; if o == 1, ylab = Q(q).ylab; end
        pp_axes(ax, S, ylab);
        rms_end = zeros(1, 2);
        for b = 1:2
            e = sqrt(mean(F(b).E(:, w, q).^2, 1));
            s = sqrt(mean(F(b).S3(:, w, q).^2, 1));
            h1 = plot(ax, tr, e, '-', 'Color', F(b).color, 'LineWidth', S.line_w_main + 0.4);
            h2 = plot(ax, tr, s, '--', 'Color', F(b).color, 'LineWidth', S.line_w_sigma);
            rms_end(b) = e(end);
            if q == 1 && o == 1
                hl(end+1) = h1; ll{end+1} = sprintf('%s RMS error', names(b)); %#ok<AGROW>
                hl(end+1) = h2; ll{end+1} = sprintf('%s RMS $3\\sigma$', names(b)); %#ok<AGROW>
            end
        end
        xlim(ax, [0 tr(end)]);
        yl = ylim(ax); ylim(ax, [0 yl(2)]);
        text(ax, 0.04, 0.93, sprintf('GM: %+.0f\\,\\%%', 100 * (rms_end(2) / rms_end(1) - 1)), ...
             'Units', 'normalized', 'Interpreter', 'latex', ...
             'FontSize', S.legend_font_size, 'VerticalAlignment', 'top');
        if q == 1
            title(ax, sprintf('Outage %d (%d s)', o, round(t1 - t0)), ...
                  'Interpreter', 'latex', 'FontSize', S.axis_font_size);
        end
        if q == 3
            xlabel(ax, 'Time from outage start [s]', 'Interpreter', 'latex', ...
                   'FontSize', S.axis_font_size);
        end
    end
end
pp_legend(tl, hl, ll, S, numel(hl));
title(tl, sprintf('%s, %d Monte Carlo runs', ...
      strrep(strrep(char(pose), 'SE23', 'SE$_2$(3)'), 'SE3', 'SE(3)'), n_runs), ...
      'Interpreter', 'latex', 'FontSize', S.axis_font_size);
pp_export(fig, fullfile(out_dir, sprintf('longrange_gm_cb_outages_%s', tag)));
end
