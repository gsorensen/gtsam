function sim1_tables(rmse, nees, C, folder)
%SIM1_TABLES Sim 1 LaTeX tables sim1_rmse.tex and sim1_nees.tex.
%   rmse, nees: the tables of paper_sims_analyse('sim1', ...).
%   C: paper_sims_config(); folder: output folder.
%   Rows: heading prior, then lag, then filter (the filters of each lag are
%   compared: the best value is bold); a filter with no lag has one row for
%   each prior after the lag blocks, not in the comparison. Columns:
%   C.sim1_rmse_cols and C.sim1_nees_cols.
lags = unique(rmse.lag(~isnan(rmse.lag)))';
runs = max(rmse.runs);
nolag_names = filter_labels(C, unique(rmse.filter(isnan(rmse.lag))));

for kind = ["rmse" "nees"]
    if kind == "rmse"
        cols = C.sim1_rmse_cols;
        formats = cellfun(@(q) C.fmt.(q), cols(:, 1)', 'UniformOutput', false);
        rule = 'min';
        what = 'RMSE';
        best = 'lowest value';
    else
        cols = C.sim1_nees_cols;
        formats = repmat({'%.2f'}, 1, size(cols, 1));
        rule = 'nees';
        what = 'mean NEES (full $3\times3$ covariance, expected 3)';
        best = 'value closest to 3';
    end
    nc = size(cols, 1);
    rule_line = sprintf('\\cmidrule(lr){1-%d}', 2 + nc);
    body = {};

    for ii = 1:size(C.sim1_inits, 1)
        init = C.sim1_inits{ii, 1};
        if ~any(rmse.init == init)
            continue
        end
        if ii > 1
            body{end + 1} = '\midrule'; %#ok<AGROW>
        end
        body{end + 1} = sprintf('\\multicolumn{%d}{l}{\\textit{%s}} \\\\', 2 + nc, C.sim1_inits{ii, 2}); %#ok<AGROW>

        % One block of rows for each lag; the best value is bold.
        for li = 1:numel(lags)
            filters = filters_with(C, rmse, rmse.lag == lags(li));
            values = zeros(numel(filters), nc);
            for f = 1:numel(filters)
                values(f, :) = row_values(kind, rmse, nees, filters{f}, init, lags(li), cols);
            end
            cells = tex_bold_best(values, formats, rule);
            for f = 1:numel(filters)
                lag_cell = '';
                if f == 1
                    lag_cell = sprintf('\\multirow{%d}{*}{%g}', numel(filters), lags(li));
                end
                body{end + 1} = table_row([{lag_cell, filter_labels(C, filters(f))}, cells(f, :)]); %#ok<AGROW>
            end
            if li < numel(lags)
                body{end + 1} = rule_line; %#ok<AGROW>
            end
        end

        % Filters with no lag: one row each, not in the comparison.
        nolag = filters_with(C, rmse, isnan(rmse.lag) & rmse.init == init);
        if ~isempty(nolag)
            body{end + 1} = rule_line; %#ok<AGROW>
        end
        for f = 1:numel(nolag)
            values = row_values(kind, rmse, nees, nolag{f}, init, NaN, cols);
            cells = arrayfun(@(k) sprintf(formats{k}, values(k)), 1:nc, 'UniformOutput', false);
            body{end + 1} = table_row([{'--', filter_labels(C, nolag(f))}, cells]); %#ok<AGROW>
        end
    end

    header = tex_phase_header(C, cols, C.sim1_phase_tex, {'Lag [s]', 'Filter'}, kind == "rmse");
    caption = ['Sim~1, take-off with abrupt manoeuvres and a 30~s GNSS outage ' ...
               'with an abrupt S-turn: ' what ' for each phase, $N = ' sprintf('%d', runs) '$ runs. ' ...
               'GTSAM: stock GTSAM~4.3 SE(3); Brossard: SE$_2$(3) with the ' ...
               'simple increment; Ours and Van Loan: SE$_2$(3) with the full ' ...
               'increment' nolag_caption(C, nolag_names) '. Bold: the ' best ' for each prior and lag.'];
    tex = tex_table(caption, ['tab:sim1_' char(kind)], ['ll' repmat('c', 1, nc)], header, body);
    tex_write(folder, ['sim1_' char(kind) '.tex'], tex);
end
end

% ------------------------------------------------------------------------
function filters = filters_with(C, rmse, rows)
%FILTERS_WITH Keys of the filters (in configuration order) in the rows.
present = unique(rmse.filter(rows));
filters = C.sim1_filters(ismember(C.sim1_filters(:, 1), present), 1)';
end

function values = row_values(kind, rmse, nees, filter, init, lag, cols)
%ROW_VALUES Values of one table row (lag NaN: a filter with no lag).
if isnan(lag)
    at_lag = @(T) isnan(T.lag);
else
    at_lag = @(T) T.lag == lag;
end
values = zeros(1, size(cols, 1));
for k = 1:size(cols, 1)
    [q, phase] = cols{k, :};
    if kind == "rmse"
        row = rmse(rmse.filter == filter & rmse.init == init & at_lag(rmse) & rmse.phase == phase, :);
        values(k) = row.(q);
    else
        row = nees(nees.filter == filter & nees.init == init & at_lag(nees) & nees.phase == phase ...
                   & nees.block == q, :);
        values(k) = row.NEES;
    end
end
end

function labels = filter_labels(C, keys)
%FILTER_LABELS Table labels of filter keys (a single key gives char).
labels = cell(1, numel(keys));
for k = 1:numel(keys)
    i = find(strcmp(C.sim1_filters(:, 1), keys(k)), 1);
    labels{k} = C.sim1_filters{i, 2};
end
if isscalar(labels)
    labels = labels{1};
end
end

function line = table_row(cells)
line = [strjoin(cells, ' & ') ' \\'];
end
