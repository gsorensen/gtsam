function plot_mems_heading_ml(res_dir, out_dir, conv_deg)
%PLOT_MEMS_HEADING_ML Figures of the MEMS unknown-heading study
%   (run_mems_short.sh: STIM300-class MEMS, 30 min fixed-wing flight, GNSS
%   1 Hz, 20 Monte Carlo runs, initial attitude errors drawn from the prior).
%   res_dir: programs/scripts/results/mems_short (manifest.tsv: lag, init,
%   pose, bias, run, csv). conv_deg: convergence threshold (default 2 deg).
%   Output in out_dir:
%     mems_yaw_error   : yaw error of each run (line) and RMS +-3 sigma
%                        (band), GM bias, unknown heading; rows SE(3) and
%                        SE_2(3), columns lag 2/5/10 s; first 300 s
%     mems_att_nees    : mean attitude NEES (3x3 covariance) over the runs,
%                        the four filters; rows unknown / known heading,
%                        columns lag; band: 95 % interval for the mean
%     mems_pos_nees    : the same for the position (NED, 3x3 covariance)
%     mems_convergence : time after which the yaw error stays within
%                        conv_deg, for each run, filter and lag
if nargin < 3 || isempty(conv_deg), conv_deg = 2; end
S = pp_style();
M = readcell(fullfile(res_dir, 'manifest.tsv'), 'FileType', 'text', 'Delimiter', '\t');
lag  = cell2mat(M(:,1)); init = string(M(:,2)); pose = string(M(:,3));
bias = string(M(:,4)); csv = string(M(:,6));
lags = unique(lag)';
inits = ["2,2,90", "2,2,2"]; init_name = ["Unknown heading", "Known heading"];
keys = {'SE3', 'cb'; 'SE3', 'gm'; 'SE23', 'cb'; 'SE23', 'gm'};
tri = {'00', '01', '02', '11', '12', '22'};
att_err = {'att_err_roll', 'att_err_pitch', 'att_err_yaw'};
pos_err = {'pos_err_n', 'pos_err_e', 'pos_err_d'};
att_cov = strcat('cov_att_', tri);
pos_cov = strcat('cov_pos_', tri);
vars = [{'t', 'sig3_yaw'}, att_err, pos_err, att_cov, pos_cov];

% ---------------- Read ----------------
D = struct();
for i = 1:numel(csv)
    opts = detectImportOptions(csv(i)); opts.SelectedVariableNames = vars;
    T = readtable(csv(i), opts);
    e = T{:, att_err};
    key = sprintf('L%d_%s_%s_%s', lag(i), strrep(init(i), ',', '_'), pose(i), bias(i));
    r = struct('t', T.t, 'yaw', rad2deg(e(:,3)), 's3', rad2deg(T.sig3_yaw), ...
               'nees', nees3(e, T{:, att_cov}), ...
               'nees_pos', nees3(T{:, pos_err}, T{:, pos_cov}));
    if isfield(D, key), D.(key)(end+1) = r; else, D.(key) = r; end
end
grab = @(L, in, p, b) D.(sprintf('L%d_%s_%s_%s', L, strrep(in, ',', '_'), p, b));

% ---------------- Figure 1: yaw error of each run ----------------
[fig, tl] = pp_figure(S, 2, numel(lags), 1400, 760);
hl = gobjects(0); ll = {};
for r = 1:2
    p = keys{2*r, 1};
    [c, lab] = pp_combo_color(S, p, 'gm');
    for j = 1:numel(lags)
        ax = nexttile(tl);
        ylab = ''; if j == 1, ylab = {lab, 'Yaw error [deg]'}; end
        xlab = ''; if r == 2, xlab = 'Time [s]'; end
        pp_axes(ax, S, ylab, xlab);
        R = grab(lags(j), inits(1), p, 'gm');
        t = R(1).t; s3 = sqrt(mean(cell2mat(arrayfun(@(x) x.s3(:)'.^2, R, 'UniformOutput', false)'), 1))';
        k = t <= 300;
        pp_sigma_band(ax, t(k), s3(k), c, S);
        for n = 1:numel(R)
            h = plot(ax, R(n).t(k), R(n).yaw(k), '-', 'Color', [c 0.6], 'LineWidth', S.line_w_sigma);
        end
        xlim(ax, [0 300]); ylim(ax, [-30 30]);
        if r == 1
            title(ax, sprintf('Lag %d s', lags(j)), 'Interpreter', 'latex', 'FontSize', S.axis_font_size);
        end
        if j == 1, hl(end+1) = h; ll{end+1} = [lab ', one line per run']; end %#ok<AGROW>
    end
end
hb = patch(nan, nan, [0.5 0.5 0.5], 'FaceAlpha', S.sigma_alpha, 'EdgeColor', 'none');
pp_legend(tl, [hl hb], [ll {'RMS $\pm3\sigma$ over the runs'}], S, 3);
pp_export(fig, fullfile(out_dir, 'mems_yaw_error'));

% ---------------- Figures 2 and 3: attitude and position NEES ----------------
nees_figure(S, grab, lags, inits, init_name, keys, 'nees', 'Attitude NEES [-]', ...
            [0.5 1e4], fullfile(out_dir, 'mems_att_nees'));
nees_figure(S, grab, lags, inits, init_name, keys, 'nees_pos', 'Position NEES [-]', ...
            [0.5 1e2], fullfile(out_dir, 'mems_pos_nees'));

% ---------------- Figure 4: convergence time ----------------
[fig, tl] = pp_figure(S, 1, numel(lags), 1400, 480);
fprintf('Yaw convergence (within %g deg for good), unknown heading:\n', conv_deg);
for j = 1:numel(lags)
    ax = nexttile(tl);
    ylab = ''; if j == 1, ylab = 'Convergence time [s]'; end
    pp_axes(ax, S, ylab);
    set(ax, 'YScale', 'log');
    for q = 1:size(keys, 1)
        R = grab(lags(j), inits(1), keys{q,1}, keys{q,2});
        tc = zeros(1, numel(R));
        for n = 1:numel(R)
            bad = find(abs(R(n).yaw) >= conv_deg, 1, 'last');
            if isempty(bad), tc(n) = R(n).t(1); else, tc(n) = R(n).t(min(bad + 1, end)); end
        end
        [c, lab] = pp_combo_color(S, keys{q,1}, keys{q,2});
        x = q + 0.25 * (rand(size(tc)) - 0.5);
        scatter(ax, x, max(tc, 1), 30, c, 'filled', 'MarkerFaceAlpha', 0.7);
        plot(ax, q + [-0.3 0.3], median(tc) * [1 1], '-', 'Color', c, 'LineWidth', 2);
        fprintf('  lag %2d  %-14s median %6.1f s, max %7.1f s\n', lags(j), ...
                regexprep(lab, '[\$_{}]', ''), median(tc), max(tc));
    end
    set(ax, 'XTick', 1:4, 'XTickLabel', cellfun(@(p, b) pp_label(S, p, b), keys(:,1), keys(:,2), ...
        'UniformOutput', false));
    xlim(ax, [0.5 4.5]); ylim(ax, [50 1500]);
    title(ax, sprintf('Lag %d s', lags(j)), 'Interpreter', 'latex', 'FontSize', S.axis_font_size);
end
pp_export(fig, fullfile(out_dir, 'mems_convergence'));
end

function l = pp_label(S, p, b)
[~, l] = pp_combo_color(S, p, b);
end

function nees_figure(S, grab, lags, inits, init_name, keys, field, ylabel_text, ylims, base)
%NEES_FIGURE Mean NEES of one 3x3 block over the runs (rows: initial
%   heading, columns: lag), the four filters and the 95 % band.
n_runs = numel(grab(lags(1), inits(1), 'SE3', 'gm'));
band = chi2inv([0.025 0.975], 3 * n_runs) / n_runs;
[fig, tl] = pp_figure(S, 2, numel(lags), 1400, 760);
hl = gobjects(0); ll = {};
for r = 1:2
    for j = 1:numel(lags)
        ax = nexttile(tl);
        ylab = ''; if j == 1, ylab = {init_name(r), ylabel_text}; end
        xlab = ''; if r == 2, xlab = 'Time [s]'; end
        pp_axes(ax, S, ylab, xlab);
        set(ax, 'YScale', 'log');
        t = grab(lags(j), inits(r), 'SE3', 'gm'); t = t(1).t;
        hb = patch(ax, [t(1) t(end) t(end) t(1)], band([1 1 2 2]), [0.5 0.5 0.5], ...
                   'FaceAlpha', S.sigma_alpha, 'EdgeColor', 'none');
        yline(ax, 3, '-', 'Color', [0 0 0], 'LineWidth', S.line_w_sigma);
        for q = 1:size(keys, 1)
            R = grab(lags(j), inits(r), keys{q,1}, keys{q,2});
            m = mean(cell2mat(arrayfun(@(x) x.(field)(:)', R, 'UniformOutput', false)'), 1, 'omitnan');
            [c, lab] = pp_combo_color(S, keys{q,1}, keys{q,2});
            [td, md] = pp_decimate(R(1).t, m', S.max_points);
            h = plot(ax, td, md, '-', 'Color', c, 'LineWidth', S.line_w_main);
            if r == 1 && j == 1, hl(end+1) = h; ll{end+1} = lab; end %#ok<AGROW>
        end
        xlim(ax, [0 600]); ylim(ax, ylims);
        if r == 1
            title(ax, sprintf('Lag %d s', lags(j)), 'Interpreter', 'latex', 'FontSize', S.axis_font_size);
        end
    end
end
pp_legend(tl, [hl hb], [ll {sprintf('95 \\%% band for %d runs', n_runs)}], S, 5);
pp_export(fig, base);
end

function nees = nees3(e, C)
%NEES3 NEES of 3-vectors e (n x 3) with covariances given as the upper
%   triangles C (n x 6: 00 01 02 11 12 22); NaN where C is not valid.
nees = nan(size(e, 1), 1);
for k = 1:size(e, 1)
    P = [C(k,1) C(k,2) C(k,3); C(k,2) C(k,4) C(k,5); C(k,3) C(k,5) C(k,6)];
    if all(isfinite(P(:))) && P(1,1) > 0, nees(k) = e(k,:) / P * e(k,:)'; end
end
end
