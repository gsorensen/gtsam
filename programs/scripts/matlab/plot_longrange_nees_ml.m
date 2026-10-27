function plot_longrange_nees_ml(manifest, tag, out_dir, pose)
%PLOT_LONGRANGE_NEES_ML NEES over the flight with the GNSS outages shaded.
%   manifest: TSV (run, pose, bias, method, csv) of run_longrange_matrix.sh,
%   with result CSVs from --full-cov (FULL_COV=1).
%   pose: 'SE23' (default) or 'SE3'.
%   Rows: attitude, velocity and position NEES (full 3x3 covariance; NED and
%   Euler angles), mean over the runs, for CB and GM; the 95 % band of the
%   mean NEES of 3 dof (dashed) and the expected value 3. The outages are shaded.
%   Output: <out_dir>/longrange_nees_<tag>.{pdf,png}
if nargin < 4 || isempty(pose), pose = "SE23"; end
S = pp_style();
M = cellfun(@string, readcell(manifest, 'FileType', 'text', 'Delimiter', '\t'));
biases = ["cb", "gm"];
blocks = struct('name', {'att', 'vel', 'pos'}, ...
    'err', {{'att_err_roll', 'att_err_pitch', 'att_err_yaw'}, ...
            {'vel_err_n', 'vel_err_e', 'vel_err_d'}, ...
            {'pos_err_n', 'pos_err_e', 'pos_err_d'}}, ...
    'ylab', {'Attitude NEES [-]', 'Velocity NEES [-]', 'Position NEES [-]'});
tri = {'00', '01', '02', '11', '12', '22'};
for b = 1:2
    rows = M(M(:, 2) == pose & M(:, 3) == biases(b), :);
    for r = 1:size(rows, 1)
        T = pp_read(rows(r, 5));
        if r == 1
            t = T.t; gnss = T.gnss;
            N = zeros(size(rows, 1), numel(t), 3);
        end
        for k = 1:3
            N(r, :, k) = nees3v(T{:, blocks(k).err}, ...
                                T{:, strcat("cov_", blocks(k).name, "_", tri)});
        end
    end
    [c, lab] = pp_combo_color(S, pose, biases(b));
    F(b) = struct('N', N, 'color', c, 'label', lab); %#ok<AGROW>
end
n_runs = size(F(1).N, 1);
band = chi2inv([0.025 0.975], 3 * n_runs) / n_runs;
spans = pp_outage_spans(t, gnss);
[fig, tl] = pp_figure(S, 3, 1, 1400, 900);
hl = gobjects(0); ll = {};
for k = 1:3
    ax = nexttile(tl);
    xlab = ''; if k == 3, xlab = 'Time [s]'; end
    pp_axes(ax, S, blocks(k).ylab, xlab);
    set(ax, 'YScale', 'log');
    hb = yline(ax, band(1), '--', 'Color', [0 0 0], 'LineWidth', S.line_w_sigma);
    yline(ax, band(2), '--', 'Color', [0 0 0], 'LineWidth', S.line_w_sigma);
    yline(ax, 3, '-', 'Color', [0 0 0], 'LineWidth', S.line_w_sigma);
    for b = 1:2
        m = mean(F(b).N(:, :, k), 1, 'omitnan');
        [td, md] = pp_decimate(t, m', S.max_points);
        h = plot(ax, td, md, '-', 'Color', F(b).color, 'LineWidth', S.line_w_main);
        if k == 1, hl(end+1) = h; ll{end+1} = F(b).label; end %#ok<AGROW>
    end
    xlim(ax, [t(1) t(end)]); ylim(ax, [0.5 10]);
    hs = pp_shade_outages(ax, spans, S);
    if k < 3, set(ax, 'XTickLabel', {}); end
end
pp_legend(tl, [hl hb hs], [ll {sprintf('95 \\%% band for %d runs', n_runs), 'GNSS outage'}], ...
          S, numel(hl) + 2);
pp_export(fig, fullfile(out_dir, sprintf('longrange_nees_%s', tag)));
end

function nees = nees3v(e, C)
%NEES3V NEES of 3-vectors e (n x 3) with covariances given as the upper
%   triangles C (n x 6: 00 01 02 11 12 22), vectorised over the rows; NaN
%   where the covariance is not positive.
a = C(:,1); b = C(:,2); c = C(:,3); d = C(:,4); f = C(:,5); g = C(:,6);
% Cofactors of the symmetric matrix [a b c; b d f; c f g].
A11 = d .* g - f .^ 2;  A12 = c .* f - b .* g;  A13 = b .* f - c .* d;
A22 = a .* g - c .^ 2;  A23 = b .* c - a .* f;  A33 = a .* d - b .^ 2;
det = a .* A11 + b .* A12 + c .* A13;
x = e(:,1); y = e(:,2); z = e(:,3);
q = A11 .* x.^2 + A22 .* y.^2 + A33 .* z.^2 + ...
    2 * (A12 .* x .* y + A13 .* x .* z + A23 .* y .* z);
nees = q ./ det;
nees(~(det > 0) | ~(a > 0)) = NaN;
end
