function sim1_nees_wide(series, C, folder)
%SIM1_NEES_WIDE Sim 1 two-column NEES table, unknown heading (sim1_nees_wide.tex).
%   series: the NEES series of paper_sims_analyse('sim1', ...) (or
%           nees_time.tsv read with readtable).
%   For each phase and state: the mean NEES and, in parentheses, the
%   percentage of samples above the upper 95 % bound of the mean NEES (a
%   phase mean alone hides short spikes). Rows: lag, then filter; the best
%   mean of each lag is bold. A filter with no lag (the same series in each
%   lag panel) has one row after the lag blocks, not in the comparison.
series = series(startsWith(series.panel, "Unknown heading"), :);
runs = max(series.runs);
upper = chi2inv(0.975, 3 * runs) / runs;
lags = unique(str2double(extractBetween(series.panel, "lag ", " s")))';

% Columns: the states Att, Vel and Pos in each phase.
cols = {};
for p = 1:size(C.sim1_phases, 1)
    for q = ["Att" "Vel" "Pos"]
        cols(end + 1, :) = {char(q), C.sim1_phases{p, 1}}; %#ok<AGROW>
    end
end
nc = size(cols, 1);
rule_line = sprintf('\\cmidrule(lr){1-%d}', 2 + nc);

% Filters with a lag (compared) and with no lag (one row each).
present = unique(series.line);
nolag_labels = C.sim1_nolag_tex(:, 1);
labels = C.sim1_filters(ismember(C.sim1_filters(:, 2), present), 2)';
lagged = labels(~ismember(labels, nolag_labels));
nolag = nolag_labels(ismember(nolag_labels, present))';

body = {};
for li = 1:numel(lags)
    P = series(series.panel == sprintf('Unknown heading, lag %g s', lags(li)), :);
    means = zeros(numel(lagged), nc);
    above = zeros(numel(lagged), nc);
    for f = 1:numel(lagged)
        [means(f, :), above(f, :)] = phase_stats(P, lagged{f}, cols, C, upper);
    end
    marked = tex_bold_best(means, repmat({'%.2f'}, 1, nc), 'nees');
    for f = 1:numel(lagged)
        lag_cell = '';
        if f == 1
            lag_cell = sprintf('\\multirow{%d}{*}{%g}', numel(lagged), lags(li));
        end
        cells = arrayfun(@(k) sprintf('%s (%.1f)', marked{f, k}, above(f, k)), 1:nc, 'UniformOutput', false);
        body{end + 1} = [strjoin([{lag_cell, lagged{f}}, cells], ' & ') ' \\']; %#ok<AGROW>
    end
    if li < numel(lags)
        body{end + 1} = rule_line; %#ok<AGROW>
    end
end

P = series(series.panel == sprintf('Unknown heading, lag %g s', lags(1)), :);
if ~isempty(nolag)
    body{end + 1} = rule_line;
end
for f = 1:numel(nolag)
    [m, a] = phase_stats(P, nolag{f}, cols, C, upper);
    cells = arrayfun(@(k) sprintf('%.2f (%.1f)', m(k), a(k)), 1:nc, 'UniformOutput', false);
    body{end + 1} = [strjoin([{'--', nolag{f}}, cells], ' & ') ' \\']; %#ok<AGROW>
end

header = tex_phase_header(C, cols, C.sim1_phase_tex, {'Lag [s]', 'Filter'}, false);
caption = ['Sim~1, unknown heading ($\sigma_\psi = 90^\circ$): mean NEES (full ' ...
           '$3\times3$ covariance, expected 3) for each phase and, in parentheses, ' ...
           'the percentage of samples above the upper 95~\% bound (' sprintf('%.2f', upper) '), ' ...
           '$N = ' sprintf('%d', runs) '$ runs. GTSAM: stock GTSAM~4.3 SE(3); Brossard: ' ...
           'SE$_2$(3) with the simple increment; Ours and Van Loan: SE$_2$(3) with ' ...
           'the full increment' nolag_caption(C, cellstr(present)) ...
           '. Bold: the mean closest to 3 for each lag.'];
tex = tex_table(caption, 'tab:sim1_nees_wide', ['ll' repmat('c', 1, nc)], header, body, true);
tex_write(folder, 'sim1_nees_wide.tex', tex);
end

% ------------------------------------------------------------------------
function [means, above] = phase_stats(P, line, cols, C, upper)
%PHASE_STATS Mean NEES and percentage of samples above the bound of one
%   filter for each column. A NaN sample counts as below the bound.
means = zeros(1, size(cols, 1));
above = zeros(1, size(cols, 1));
for k = 1:size(cols, 1)
    [q, phase] = cols{k, :};
    lim = C.sim1_phases{strcmp(C.sim1_phases(:, 1), phase), 2};
    y = P.nees(P.line == line & P.block == q & P.t >= lim(1) & P.t < lim(2));
    means(k) = mean(y, 'omitnan');
    above(k) = 100 * mean(y > upper);
end
end
