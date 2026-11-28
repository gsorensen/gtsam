function paper_sims(sim, manifest, out_dir, table_dir, exclude_runs)
%PAPER_SIMS Analysis, one-column LaTeX tables and NEES series of the paper sims.
%   paper_sims('sim1', manifest, out_dir, table_dir, exclude_runs)
%       Sim 1 (run_sim1.sh): take-off with abrupt manoeuvres and a GNSS
%       outage; filters x heading prior x lag. Manifest (TSV): filter, init,
%       lag, bias, run, csv; lag '-' for a filter with no lag (the ESKF): it
%       is drawn in the panel of each lag and has one table row for each
%       heading prior. exclude_runs: runs to leave out for all filters, for
%       example '77,82' (default: none).
%   paper_sims('sim1_wide', nees_time_tsv, '', table_dir)
%       Sim 1 two-column NEES table, unknown heading (sim1_nees_wide.tex),
%       from the nees_time.tsv of 'sim1'. For each phase and state: the mean
%       NEES and, in parentheses, the percentage of samples above the upper
%       95 % bound of the mean NEES; a phase mean alone hides short spikes. A
%       filter with no lag (the EKFs; the same series in each lag panel) has
%       one row after the lag blocks, not in the bold comparison.
%   paper_sims('sim2', manifest, out_dir, table_dir)
%       Sim 2 (run_sim2.sh): long-range ECEF flight with four GNSS outages,
%       one IMU factor across each; CB against GM. Manifest: run, pose, bias,
%       method, csv (run_longrange_matrix.sh layout).
%
%   NEES: mean over the runs of e' C^-1 e with the full 3x3 covariance of
%   the logged errors (attitude in Euler angles, velocity and position in
%   NED; expected 3). The bias NEES of Sim 2 is diagonal (sum of
%   e_i^2 / sigma_i^2, expected 3), as only the bias 3-sigma values are
%   logged. RMSE: root of the mean over runs and times of the squared error
%   norm.
%
%   Output in out_dir: rmse_summary.tsv, nees_summary.tsv and nees_time.tsv
%   (long format: panel, line, block, t, gnss, nees, runs; read by
%   plot_paper_nees_ml.m). With table_dir (default: none): <sim>_rmse.tex
%   and <sim>_nees.tex. Edit paper_sims_config.m to change phases, columns
%   or labels.
if nargin < 4, table_dir = ''; end
if nargin < 5, exclude_runs = ''; end
switch sim
    case 'sim1', sim1(manifest, out_dir, table_dir, exclude_runs);
    case 'sim1_wide', sim1_wide(manifest, table_dir);
    case 'sim2', sim2(manifest, out_dir, table_dir);
    otherwise, error('paper_sims: unknown sim %s (expected sim1 or sim2)', sim);
end
end

% ================================= Sim 1 =================================
function sim1(manifest, out_dir, table_dir, exclude_runs)
C = paper_sims_config();
M = read_manifest(manifest, {'filter', 'init', 'lag', 'bias', 'run', 'csv'});
if ~isempty(exclude_runs)
    ex = str2double(strsplit(exclude_runs, ','));
    M = M(~ismember(str2double(M.run), ex), :);
end
lag_s = unique(M.lag(M.lag ~= "-"));
[~, o] = sort(str2double(lag_s)); lags = lag_s(o);
key = M.filter + "|" + M.init + "|" + M.lag;
[~, first] = unique(key, 'stable');
rmse_rows = {}; nees_rows = {}; series = {};
for gi = first'
    g = M(key == key(gi), :);
    filt = g.filter(1); init = g.init(1); lag = g.lag(1);
    dfs = read_results(g.csv);
    t = getcol(dfs(1), 't'); gnss = getcol(dfs(1), 'gnss');
    R = numel(dfs);
    head = "Known"; if init == "2,2,90", head = "Unknown"; end
    if lag == "-", pl = lags; else, pl = lag; end
    panels = head + " heading, lag " + pl + " s";
    if lag == "-", lag_v = NaN; else, lag_v = str2double(lag); end
    for p = 1:size(C.sim1_phases, 1)
        w = t >= C.sim1_phases{p, 2}(1) & t < C.sim1_phases{p, 2}(2);
        v = cellfun(@(b) rmse(C, dfs, b, w), C.blocks);
        rmse_rows(end+1, :) = [{char(filt), char(init), lag_v, C.sim1_phases{p, 1}, int64(R)}, num2cell(v)]; %#ok<AGROW>
    end
    for blk = {'Att', 'Vel', 'Pos'}
        N = cell2mat(arrayfun(@(d) nees(C, d, blk{1})', dfs, 'UniformOutput', false));
        for p = 1:size(C.sim1_phases, 1)
            w = t >= C.sim1_phases{p, 2}(1) & t < C.sim1_phases{p, 2}(2);
            rows_nees = N(:, w);
            nees_rows(end+1, :) = {char(filt), char(init), lag_v, C.sim1_phases{p, 1}, blk{1}, int64(R), mean(rows_nees(:), 'omitnan')}; %#ok<AGROW>
        end
        for panel = panels'
            series(end+1, :) = {char(panel), filter_label(C, filt), blk{1}, t, gnss, mean(N, 1, 'omitnan')', R}; %#ok<AGROW>
        end
    end
end
write_common(out_dir, {'filter', 'init', 'lag', 'phase', 'runs', C.blocks{:}}, rmse_rows, ...
             {'filter', 'init', 'lag', 'phase', 'block', 'runs', 'NEES'}, nees_rows, series);
if isempty(table_dir), return; end
R = double(max(cellfun(@double, rmse_rows(:, 5))));
inits_present = unique(M.init);
for kind = {'rmse', 'nees'}
    if strcmp(kind{1}, 'rmse'), cols = C.sim1_rmse_cols; else, cols = C.sim1_nees_cols; end
    nc = size(cols, 1);
    body = {};
    for ii = 1:size(C.sim1_inits, 1)
        init = string(C.sim1_inits{ii, 1});
        if ~ismember(init, inits_present), continue; end
        if ii > 1, body{end+1} = '\midrule'; end %#ok<AGROW>
        body{end+1} = sprintf('\\multicolumn{%d}{l}{\\textit{%s}} \\\\', 2 + nc, C.sim1_inits{ii, 2}); %#ok<AGROW>
        fmts = cell(1, nc);
        for k = 1:nc
            if strcmp(kind{1}, 'rmse'), fmts{k} = C.fmt.(cols{k, 1}); else, fmts{k} = '%.2f'; end
        end
        for li = 1:numel(lags)
            lag = lags(li);
            filts = {};
            for f = C.sim1_filters(:, 1)'
                if any(M.filter == f{1} & M.lag == lag), filts{end+1} = f{1}; end %#ok<AGROW>
            end
            vals = zeros(numel(filts), nc);
            for fi = 1:numel(filts)
                for k = 1:nc
                    vals(fi, k) = sim1_value(kind{1}, rmse_rows, nees_rows, filts{fi}, init, lag, cols{k, 1}, cols{k, 2});
                end
            end
            cells = mark(vals, fmts, ternary(strcmp(kind{1}, 'rmse'), 'min', 'nees'));
            for fi = 1:numel(filts)
                lag_cell = '';
                if fi == 1, lag_cell = sprintf('\\multirow{%d}{*}{%s}', numel(filts), lag); end
                body{end+1} = [strjoin([{lag_cell, filter_label(C, filts{fi})}, cells(fi, :)], ' & ') ' \\']; %#ok<AGROW>
            end
            if li < numel(lags), body{end+1} = sprintf('\\cmidrule(lr){1-%d}', 2 + nc); end %#ok<AGROW>
        end
        % Filters with no lag: one row each, not in the bold comparison.
        nolag = {};
        for f = C.sim1_filters(:, 1)'
            if any(M.filter == f{1} & M.lag == "-" & M.init == init), nolag{end+1} = f{1}; end %#ok<AGROW>
        end
        if ~isempty(nolag), body{end+1} = sprintf('\\cmidrule(lr){1-%d}', 2 + nc); end %#ok<AGROW>
        for fi = 1:numel(nolag)
            cells = cell(1, nc);
            for k = 1:nc
                cells{k} = sprintf(fmts{k}, sim1_value(kind{1}, rmse_rows, nees_rows, nolag{fi}, init, "-", cols{k, 1}, cols{k, 2}));
            end
            body{end+1} = [strjoin([{'--', filter_label(C, nolag{fi})}, cells], ' & ') ' \\']; %#ok<AGROW>
        end
    end
    header = phase_header(C, cols, C.sim1_phase_tex, {'Lag [s]', 'Filter'}, strcmp(kind{1}, 'rmse'));
    if strcmp(kind{1}, 'rmse')
        what = 'RMSE'; best = 'lowest value';
    else
        what = 'mean NEES (full $3\times3$ covariance, expected 3)'; best = 'value closest to 3';
    end
    nolag_names = arrayfun(@(f) filter_label(C, f), unique(M.filter(M.lag == "-")), 'UniformOutput', false);
    cap = ['Sim~1, take-off with abrupt manoeuvres and a 30~s GNSS outage ' ...
           'with an abrupt S-turn: ' what ' for each phase, $N = ' sprintf('%d', R) '$ runs. ' ...
           'GTSAM: stock GTSAM~4.3 SE(3); Brossard: SE$_2$(3) with the ' ...
           'simple increment; Ours and Van Loan: SE$_2$(3) with the full ' ...
           'increment' nolag_caption(C, nolag_names) '. Bold: the ' best ' for each prior and lag.'];
    tex = table_env(cap, ['tab:sim1_' kind{1}], ['ll' repmat('c', 1, nc)], header, body);
    write_tex(table_dir, ['sim1_' kind{1} '.tex'], tex);
end
end

function v = sim1_value(kind, rmse_rows, nees_rows, f, init, lag, q, ph)
%SIM1_VALUE RMSE or mean NEES of one filter, prior, lag ("-": no lag), phase.
C = paper_sims_config();
if strcmp(kind, 'rmse'), T = rmse_rows; else, T = nees_rows; end
if lag == "-", at = cellfun(@(x) isnan(x), T(:, 3)); else, at = cellfun(@(x) x == str2double(lag), T(:, 3)); end
sel = strcmp(T(:, 1), f) & strcmp(T(:, 2), init) & at & strcmp(T(:, 4), ph);
if strcmp(kind, 'rmse')
    k = find(sel, 1);
    v = T{k, 5 + find(strcmp(C.blocks, q))};
else
    k = find(sel & strcmp(T(:, 5), q), 1);
    v = T{k, 7};
end
end

function sim1_wide(tsv, table_dir)
C = paper_sims_config();
T = readtable(tsv, 'FileType', 'text', 'Delimiter', '\t', 'TextType', 'string');
T = T(startsWith(T.panel, "Unknown heading"), :);
R = max(T.runs);
upper = chi2inv(0.975, 3 * R) / R;
tok = regexp(T.panel, 'lag (\S+) s', 'tokens', 'once');
lag_s = unique(cellfun(@(c) string(c{1}), tok));
[~, o] = sort(str2double(lag_s)); lags = lag_s(o);
cols = {};
for p = 1:size(C.sim1_phases, 1)
    for q = {'Att', 'Vel', 'Pos'}, cols(end+1, :) = {q{1}, C.sim1_phases{p, 1}}; end %#ok<AGROW>
end
nc = size(cols, 1); n_col = 2 + nc;
no_lag = C.sim1_nolag_tex(:, 1);
present = unique(T.line);
names = {};
for k = 1:size(C.sim1_filters, 1)
    x = C.sim1_filters{k, 2};
    if any(present == x) && ~any(strcmp(no_lag, x)), names{end+1} = x; end %#ok<AGROW>
end
body = {};
for li = 1:numel(lags)
    P = T(T.panel == "Unknown heading, lag " + lags(li) + " s", :);
    means = zeros(numel(names), nc); above = means;
    for fi = 1:numel(names)
        [means(fi, :), above(fi, :)] = wide_cells(C, P, names{fi}, cols, upper);
    end
    marked = mark(means, repmat({'%.2f'}, 1, nc), 'nees');
    for fi = 1:numel(names)
        lag_cell = '';
        if fi == 1, lag_cell = sprintf('\\multirow{%d}{*}{%s}', numel(names), lags(li)); end
        cells = arrayfun(@(k) sprintf('%s (%.1f)', marked{fi, k}, above(fi, k)), 1:nc, 'UniformOutput', false);
        body{end+1} = [strjoin([{lag_cell, names{fi}}, cells], ' & ') ' \\']; %#ok<AGROW>
    end
    if li < numel(lags), body{end+1} = sprintf('\\cmidrule(lr){1-%d}', n_col); end %#ok<AGROW>
end
P = T(T.panel == "Unknown heading, lag " + lags(1) + " s", :);
nolag = no_lag(ismember(no_lag, present));
if ~isempty(nolag), body{end+1} = sprintf('\\cmidrule(lr){1-%d}', n_col); end
for k = 1:numel(nolag)
    [m, a] = wide_cells(C, P, nolag{k}, cols, upper);
    cells = arrayfun(@(j) sprintf('%.2f (%.1f)', m(j), a(j)), 1:nc, 'UniformOutput', false);
    body{end+1} = [strjoin([{'--', nolag{k}}, cells], ' & ') ' \\']; %#ok<AGROW>
end
header = phase_header(C, cols, C.sim1_phase_tex, {'Lag [s]', 'Filter'}, false);
cap = ['Sim~1, unknown heading ($\sigma_\psi = 90^\circ$): mean NEES (full ' ...
       '$3\times3$ covariance, expected 3) for each phase and, in parentheses, ' ...
       'the percentage of samples above the upper 95~\% bound (' sprintf('%.2f', upper) '), ' ...
       '$N = ' sprintf('%d', R) '$ runs. GTSAM: stock GTSAM~4.3 SE(3); Brossard: ' ...
       'SE$_2$(3) with the simple increment; Ours and Van Loan: SE$_2$(3) with ' ...
       'the full increment' nolag_caption(C, cellstr(present)) ...
       '. Bold: the mean closest to 3 for each lag.'];
tex = table_env(cap, 'tab:sim1_nees_wide', ['ll' repmat('c', 1, nc)], header, body);
write_tex(table_dir, 'sim1_nees_wide.tex', strrep(tex, '{table}', '{table*}'));
end

function [means, above] = wide_cells(C, P, name, cols, upper)
%WIDE_CELLS Mean NEES and percentage of samples above the bound of one
%   filter, for each column (NaN samples count in the percentage, as below
%   the bound).
means = zeros(1, size(cols, 1)); above = means;
for k = 1:size(cols, 1)
    ab = C.sim1_phases{strcmp(C.sim1_phases(:, 1), cols{k, 2}), 2};
    y = P.nees(P.line == name & P.block == cols{k, 1} & P.t >= ab(1) & P.t < ab(2));
    means(k) = mean(y, 'omitnan');
    above(k) = 100.0 * mean(y > upper);
end
end

% ================================= Sim 2 =================================
function sim2(manifest, out_dir, table_dir)
C = paper_sims_config();
M = read_manifest(manifest, {'run', 'pose', 'bias', 'method', 'csv'});
M = M(M.pose == "SE23", :);
multi = numel(unique(M.method)) > 1;
key = M.method + "|" + M.bias;
[~, first] = unique(key, 'stable');
rmse_rows = {}; nees_rows = {}; series = {}; ends = containers.Map();
for gi = first'
    g = M(key == key(gi), :);
    method = char(g.method(1)); bias = char(g.bias(1));
    dfs = read_results(g.csv);
    t = getcol(dfs(1), 't'); gnss = getcol(dfs(1), 'gnss');
    spans = outage_spans(gnss);
    R = numel(dfs);
    out = gnss == 0;
    phases = {'all', true(size(out)); 'aided', ~out; 'outage', out};
    for p = 1:3
        v = cellfun(@(b) rmse(C, dfs, b, phases{p, 2}), C.blocks);
        rmse_rows(end+1, :) = [{method, bias, phases{p, 1}, int64(R)}, num2cell(v)]; %#ok<AGROW>
    end
    % Position error at the end of each outage, RMS over the runs.
    e = zeros(1, size(spans, 1));
    for k = 1:size(spans, 1)
        e(k) = sqrt(mean(arrayfun(@(d) sum(row_of(getcols(d, C.err.Pos), spans(k, 2)) .^ 2), dfs)));
    end
    ends([method '|' bias]) = e;
    idx = (1:numel(t))';
    for blk = C.sim2_nees_blocks
        N = cell2mat(arrayfun(@(d) nees(C, d, blk{1})', dfs, 'UniformOutput', false));
        ph = cell(1 + size(spans, 1), 2);
        ph(1, :) = {'aided', ~out};
        for k = 1:size(spans, 1)
            ph(k + 1, :) = {sprintf('O%d', k), idx >= spans(k, 1) & idx <= spans(k, 2)};
        end
        for p = 1:size(ph, 1)
            x = N(:, ph{p, 2});
            nees_rows(end+1, :) = {method, bias, ph{p, 1}, blk{1}, int64(R), mean(x(:), 'omitnan')}; %#ok<AGROW>
        end
        % One method: one panel, a line for each bias model; more methods: a
        % panel for each bias model, a line for each method.
        if multi
            panel = map_label(C.sim2_biases, bias); line = map_label(C.sim2_methods, method);
        else
            panel = 'Sim 2'; line = map_label(C.sim2_biases, bias);
        end
        series(end+1, :) = {panel, line, blk{1}, t, gnss, mean(N, 1, 'omitnan')', R}; %#ok<AGROW>
    end
end
durs = arrayfun(@(k) t(spans(k, 2)) - t(spans(k, 1) - 1), 1:size(spans, 1));
write_common(out_dir, {'method', 'bias', 'phase', 'runs', C.blocks{:}}, rmse_rows, ...
             {'method', 'bias', 'phase', 'block', 'runs', 'NEES'}, nees_rows, series);
if isempty(table_dir), return; end
R = double(max(cellfun(@double, rmse_rows(:, 4))));
biases = {};
for b = C.sim2_biases(:, 1)'
    if any(M.bias == b{1}), biases{end+1} = b{1}; end %#ok<AGROW>
end
if multi
    sim2_method_tables(C, table_dir, M, rmse_rows, nees_rows, ends, biases, spans, durs, R);
    return;
end
% RMSE: rows = quantity, columns = bias models and the GM gain.
body = {};
rows = {};
for k = 1:size(C.sim2_rmse_rows, 1)
    q = C.sim2_rmse_rows{k, 1}; ph = C.sim2_rmse_rows{k, 2};
    name = C.name.(q); if strcmp(ph, 'outage'), name = [name ' (outages)']; end
    v = cellfun(@(b) rmse_value(C, rmse_rows, '', b, ph, q), biases);
    rows(end+1, :) = {name, C.unit.(q), C.fmt.(q), v}; %#ok<AGROW>
end
for k = 1:numel(durs)
    v = cellfun(@(b) ends_of(ends, '', b, k), biases);
    rows(end+1, :) = {sprintf('Pos.\\ end O%d (%.0f~s)', k, durs(k)), 'm', '%.1f', v}; %#ok<AGROW>
end
for k = 1:size(rows, 1)
    v = rows{k, 4};
    cells = arrayfun(@(x) sprintf(rows{k, 3}, x), v, 'UniformOutput', false);
    if numel(v) == 2, cells{end+1} = sprintf('%+.1f', 100.0 * (v(1) - v(2)) / v(1)); end %#ok<AGROW>
    body{end+1} = [strjoin([{[rows{k, 1} ' [' rows{k, 2} ']']}, cells], ' & ') ' \\']; %#ok<AGROW>
end
hdr = [{'RMSE'}, cellfun(@(b) map_label(C.sim2_biases, b), biases, 'UniformOutput', false)];
if numel(biases) == 2, hdr{end+1} = 'GM gain [\%]'; end
header = {[strjoin(hdr, ' & ') ' \\']};
cap = ['Sim~2, long-range ECEF flight with a FOG IMU, SE$_2$(3) with the full ' ...
       'increment, one IMU factor across each GNSS outage: RMSE of the bias ' ...
       'and navigation states and the position error at the end of each ' ...
       'outage (RMS over $N = ' sprintf('%d', R) '$ runs). GM gain: reduction of GM against CB.'];
write_tex(table_dir, 'sim2_rmse.tex', table_env(cap, 'tab:sim2_rmse', ...
    ['l' repmat('c', 1, numel(strfind(header{1}, '&')))], header, body));
% NEES: rows = block x bias, columns = aided flight and each outage.
phases = [{'aided'}, arrayfun(@(k) sprintf('O%d', k), 1:size(spans, 1), 'UniformOutput', false)];
ptex = [{'Aided'}, arrayfun(@(k) sprintf('O%d (%.0f~s)', k, durs(k)), 1:numel(durs), 'UniformOutput', false)];
body = {};
for bi = 1:numel(C.sim2_nees_blocks)
    blk = C.sim2_nees_blocks{bi};
    if bi > 1, body{end+1} = sprintf('\\cmidrule(lr){1-%d}', 2 + numel(phases)); end %#ok<AGROW>
    vals = zeros(numel(biases), numel(phases));
    for b = 1:numel(biases)
        for p = 1:numel(phases)
            vals(b, p) = nees_value(nees_rows, '', biases{b}, blk, phases{p});
        end
    end
    cells = mark(vals, repmat({'%.2f'}, 1, numel(phases)), 'nees');
    for b = 1:numel(biases)
        first = '';
        if b == 1, first = sprintf('\\multirow{%d}{*}{%s}', numel(biases), C.name.(blk)); end
        body{end+1} = [strjoin([{first, map_label(C.sim2_biases, biases{b})}, cells(b, :)], ' & ') ' \\']; %#ok<AGROW>
    end
end
header = {[strjoin([{'State', 'Bias'}, ptex], ' & ') ' \\']};
cap = ['Sim~2: mean NEES (expected 3) in the aided flight and in each GNSS ' ...
       'outage, $N = ' sprintf('%d', R) '$ runs; full $3\times3$ covariance for attitude, ' ...
       'velocity and position, diagonal for the biases. Bold: the value ' ...
       'closest to 3.'];
write_tex(table_dir, 'sim2_nees.tex', table_env(cap, 'tab:sim2_nees', ...
    ['ll' repmat('c', 1, numel(phases))], header, body));
end

function sim2_method_tables(C, table_dir, M, rmse_rows, nees_rows, ends, biases, spans, durs, R)
%SIM2_METHOD_TABLES Sim 2 tables (two columns wide) that compare the methods
%   for each bias model: RMSE (rows = quantity) and NEES (rows = state x
%   method), with a column group for each bias model.
methods = {};
for x = C.sim2_methods(:, 1)'
    if any(M.method == x{1}), methods{end+1} = x{1}; end %#ok<AGROW>
end
labels = cellfun(@(x) map_label(C.sim2_methods, x), methods, 'UniformOutput', false);
nm = numel(methods); nb = numel(biases);
bl = cellfun(@(b) map_label(C.sim2_biases, b), biases, 'UniformOutput', false);
group = @(first, n_sub) deal( ...
    [repmat(' & ', 1, first) strjoin(cellfun(@(x) sprintf('\\multicolumn{%d}{c}{%s}', n_sub, x), bl, 'UniformOutput', false), ' & ') ' \\'], ...
    strjoin(arrayfun(@(k) sprintf('\\cmidrule(lr){%d-%d}', first + 1 + k * n_sub, first + (k + 1) * n_sub), 0:nb - 1, 'UniformOutput', false), ' '));
what = ['Ours: SE$_2$(3) with the full increment; Brossard: SE$_2$(3) with the ' ...
        'simple increment (both one IMU factor across each GNSS outage); ESKF: ' ...
        'multiplicative error-state Kalman filter with a standard ECEF strapdown'];
% RMSE: rows = quantity, columns = bias model x method; bold: the lowest
% value for each bias model.
rows = {};
for k = 1:size(C.sim2_rmse_rows, 1)
    q = C.sim2_rmse_rows{k, 1}; ph = C.sim2_rmse_rows{k, 2};
    name = C.name.(q); if strcmp(ph, 'outage'), name = [name ' (outages)']; end
    v = zeros(nm, nb);
    for x = 1:nm, for b = 1:nb, v(x, b) = rmse_value(C, rmse_rows, methods{x}, biases{b}, ph, q); end, end
    rows(end+1, :) = {name, C.unit.(q), C.fmt.(q), v}; %#ok<AGROW>
end
for k = 1:numel(durs)
    v = zeros(nm, nb);
    for x = 1:nm, for b = 1:nb, v(x, b) = ends_of(ends, methods{x}, biases{b}, k); end, end
    rows(end+1, :) = {sprintf('Pos.\\ end O%d (%.0f~s)', k, durs(k)), 'm', '%.1f', v}; %#ok<AGROW>
end
body = {};
for k = 1:size(rows, 1)
    cells = {};
    for b = 1:nb
        c = mark(rows{k, 4}(:, b), rows(k, 3), 'min');
        cells = [cells, c(:)']; %#ok<AGROW>
    end
    body{end+1} = [strjoin([{[rows{k, 1} ' [' rows{k, 2} ']']}, cells], ' & ') ' \\']; %#ok<AGROW>
end
[top, rule] = group(1, nm);
header = {top, rule, [strjoin([{'RMSE'}, repmat(labels, 1, nb)], ' & ') ' \\']};
cap = ['Sim~2, long-range ECEF flight with a FOG IMU: RMSE of the bias and ' ...
       'navigation states and the position error at the end of each outage ' ...
       '(RMS over $N = ' sprintf('%d', R) '$ runs), for each bias model. ' what '. Bold: the lowest ' ...
       'value for each bias model.'];
write_tex(table_dir, 'sim2_rmse.tex', strrep(table_env(cap, 'tab:sim2_rmse', ...
    ['l' repmat('c', 1, nm * nb)], header, body), '{table}', '{table*}'));
% NEES: rows = state x method, columns = bias model x phase; bold: the value
% closest to 3 for each state and column.
phases = [{'aided'}, arrayfun(@(k) sprintf('O%d', k), 1:size(spans, 1), 'UniformOutput', false)];
ptex = [{'Aided'}, arrayfun(@(k) sprintf('O%d', k), 1:size(spans, 1), 'UniformOutput', false)];
np = numel(phases);
body = {};
for bi = 1:numel(C.sim2_nees_blocks)
    blk = C.sim2_nees_blocks{bi};
    if bi > 1, body{end+1} = sprintf('\\cmidrule(lr){1-%d}', 2 + np * nb); end %#ok<AGROW>
    vals = zeros(nm, np * nb);
    for x = 1:nm
        c = 0;
        for b = 1:nb
            for p = 1:np
                c = c + 1;
                vals(x, c) = nees_value(nees_rows, methods{x}, biases{b}, blk, phases{p});
            end
        end
    end
    cells = mark(vals, repmat({'%.2f'}, 1, np * nb), 'nees');
    for x = 1:nm
        first = '';
        if x == 1, first = sprintf('\\multirow{%d}{*}{%s}', nm, C.name.(blk)); end
        body{end+1} = [strjoin([{first, map_label(C.sim2_methods, methods{x})}, cells(x, :)], ' & ') ' \\']; %#ok<AGROW>
    end
end
[top, rule] = group(2, np);
header = {top, rule, [strjoin([{'State', 'Filter'}, repmat(ptex, 1, nb)], ' & ') ' \\']};
outs = strjoin(arrayfun(@(k) sprintf('O%d %.0f~s', k, durs(k)), 1:numel(durs), 'UniformOutput', false), ', ');
cap = ['Sim~2: mean NEES (expected 3) in the aided flight and in each GNSS ' ...
       'outage (' outs '), for each bias model, $N = ' sprintf('%d', R) '$ runs; full ' ...
       '$3\times3$ covariance for attitude, velocity and position, diagonal ' ...
       'for the biases. ' what '. Bold: the value closest to 3.'];
write_tex(table_dir, 'sim2_nees.tex', strrep(table_env(cap, 'tab:sim2_nees', ...
    ['ll' repmat('c', 1, np * nb)], header, body), '{table}', '{table*}'));
end

function v = rmse_value(C, rows, method, bias, ph, q)
%RMSE_VALUE One RMSE value of the Sim 2 rows (method '': any method).
sel = strcmp(rows(:, 2), bias) & strcmp(rows(:, 3), ph);
if ~isempty(method), sel = sel & strcmp(rows(:, 1), method); end
k = find(sel, 1);
v = rows{k, 4 + find(strcmp(C.blocks, q))};
end

function v = nees_value(rows, method, bias, blk, ph)
%NEES_VALUE One mean NEES of the Sim 2 rows (method '': any method).
sel = strcmp(rows(:, 2), bias) & strcmp(rows(:, 4), blk) & strcmp(rows(:, 3), ph);
if ~isempty(method), sel = sel & strcmp(rows(:, 1), method); end
v = rows{find(sel, 1), 6};
end

function v = ends_of(ends, method, bias, k)
%ENDS_OF Position error at the end of outage k (method '': the only one).
if isempty(method)
    ks = keys(ends); ks = ks(endsWith(ks, ['|' bias]));
    e = ends(ks{1});
else
    e = ends([method '|' bias]);
end
v = e(k);
end

% ============================== Helpers ==============================
function M = read_manifest(file, names)
%READ_MANIFEST Manifest TSV (no header) as a table of strings.
L = splitlines(string(fileread(file)));
L = L(strlength(L) > 0);
F = split(L, char(9));
if isrow(F), F = F(:)'; end
M = array2table(F, 'VariableNames', names);
end

function D = read_results(files)
%READ_RESULTS Result CSVs: numeric data X and column names hdr of each run.
D = struct('X', cell(numel(files), 1), 'hdr', []);
for k = 1:numel(files)
    fid = fopen(files(k), 'r'); D(k).hdr = strsplit(strtrim(fgetl(fid)), ','); fclose(fid);
    D(k).X = readmatrix(files(k), 'NumHeaderLines', 1, 'Delimiter', ',', 'FileType', 'text');
end
end

function x = getcol(d, name)
%GETCOL One column of a result by name.
x = d.X(:, strcmp(d.hdr, name));
end

function X = getcols(d, names)
%GETCOLS Columns of a result by name, in the order of names.
[~, k] = ismember(names, d.hdr);
X = d.X(:, k);
end

function r = row_of(X, i)
r = X(i, :);
end

function v = rmse(C, dfs, blk, mask)
%RMSE RMSE of one block over the runs and the samples in mask, scaled.
m = arrayfun(@(d) mean(sum(masked(getcols(d, C.err.(blk)), mask) .^ 2, 2)), dfs);
v = C.scale.(blk) * sqrt(mean(m));
end

function X = masked(X, mask)
X = X(mask, :);
end

function out = nees(C, d, blk)
%NEES NEES of one run: full 3x3 for Att/Vel/Pos, diagonal for the biases.
e = getcols(d, C.err.(blk));
out = nan(size(e, 1), 1);
if isfield(C.sig3, blk)
    s2 = (getcols(d, C.sig3.(blk)) / 3.0) .^ 2;
    ok = all(s2 > 0, 2);
    out(ok) = sum(e(ok, :) .^ 2 ./ s2(ok, :), 2);
    return;
end
u = getcols(d, strcat('cov_', lower(blk), '_', {'00', '01', '02', '11', '12', '22'}));
ok = u(:, 1) > 0 & u(:, 4) > 0 & u(:, 6) > 0;
u = u(ok, :)'; n = size(u, 2);
Cs = reshape(u([1 2 3 2 4 5 3 5 6], :), 3, 3, n);   % one 3x3 covariance per page
eo = reshape(e(ok, :)', 3, 1, n);
x = pagemldivide(Cs, eo);
out(ok) = squeeze(sum(eo .* x, 1));
end

function spans = outage_spans(gnss)
%OUTAGE_SPANS [i0 i1] index pairs of the gnss == 0 segments (i1 inclusive).
x = diff([0; gnss(:) == 0; 0]);
spans = [find(x == 1), find(x == -1) - 1];
end

function s = filter_label(C, f)
%FILTER_LABEL Label of a Sim 1 filter (the key itself if it has none).
s = map_label(C.sim1_filters, char(f));
end

function s = map_label(map, key)
%MAP_LABEL Second column of the row of map whose first column is key.
k = find(strcmp(map(:, 1), key), 1);
if isempty(k), s = char(key); else, s = map{k, 2}; end
end

function s = nolag_caption(C, names)
%NOLAG_CAPTION Caption clause for the filters with no lag among names.
items = {};
for k = 1:size(C.sim1_nolag_tex, 1)
    if any(strcmp(names, C.sim1_nolag_tex{k, 1}))
        items{end+1} = [C.sim1_nolag_tex{k, 1} ': ' C.sim1_nolag_tex{k, 2}]; %#ok<AGROW>
    end
end
if isempty(items), s = ''; else, s = ['; ' strjoin(items, '; ') ' (no lag)']; end
end

function x = ternary(c, a, b)
if c, x = a; else, x = b; end
end

function write_common(out_dir, rmse_names, rmse_rows, nees_names, nees_rows, series)
%WRITE_COMMON Summaries and the NEES series as TSV (floats as %.6g, NaN empty).
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
write_rows(fullfile(out_dir, 'rmse_summary.tsv'), rmse_names, rmse_rows);
write_rows(fullfile(out_dir, 'nees_summary.tsv'), nees_names, nees_rows);
fid = fopen(fullfile(out_dir, 'nees_time.tsv'), 'w');
fprintf(fid, '%s\n', strjoin({'panel', 'line', 'block', 't', 'gnss', 'nees', 'runs'}, char(9)));
for k = 1:size(series, 1)
    [panel, line, blk, t, gnss, n, R] = series{k, :};
    ns = fmt_g(n);
    lines = string(panel) + char(9) + line + char(9) + blk + char(9) + fmt_g(t) + char(9) ...
            + compose("%d", round(gnss)) + char(9) + ns + char(9) + sprintf('%d', R);
    fprintf(fid, '%s\n', lines);
end
fclose(fid);
% Console summary (run_sim*.sh keeps it in summary.txt).
fprintf('%s\n', strjoin(rmse_names, char(9)));
for k = 1:size(rmse_rows, 1), fprintf('%s\n', row_text(rmse_rows(k, :))); end
fprintf('\n%s\n', strjoin(nees_names, char(9)));
for k = 1:size(nees_rows, 1), fprintf('%s\n', row_text(nees_rows(k, :))); end
end

function write_rows(file, names, rows)
fid = fopen(file, 'w');
fprintf(fid, '%s\n', strjoin(names, char(9)));
for k = 1:size(rows, 1), fprintf(fid, '%s\n', row_text(rows(k, :))); end
fclose(fid);
end

function s = row_text(row)
%ROW_TEXT One TSV row: text as is, integers as %d, floats as %.6g, NaN empty.
c = cell(size(row));
for i = 1:numel(row)
    x = row{i};
    if ischar(x) || isstring(x), c{i} = char(x);
    elseif isinteger(x), c{i} = sprintf('%d', x);
    else, c{i} = char(fmt_g(x));
    end
end
s = strjoin(c, char(9));
end

function s = fmt_g(x)
%FMT_G %.6g as pandas writes floats (NaN as an empty field).
s = compose("%.6g", x(:));
s(isnan(x(:))) = "";
end

function out = mark(vals, fmts, best)
%MARK Bold the best printed value of each column (best: 'min' or 'nees'),
%   and every value that prints the same; nothing if all print the same.
out = cell(size(vals));
for i = 1:size(vals, 1)
    for c = 1:size(vals, 2), out{i, c} = sprintf(fmts{c}, vals(i, c)); end
end
for c = 1:size(vals, 2)
    if strcmp(best, 'min'), score = vals(:, c); else, score = abs(vals(:, c) - 3.0); end
    if all(isnan(score)), continue; end
    [~, k] = min(score);
    s = out{k, c};
    if all(strcmp(out(:, c), s)), continue; end
    for i = 1:size(vals, 1)
        if strcmp(out{i, c}, s), out{i, c} = ['\textbf{' s '}']; end
    end
end
end

function H = phase_header(C, cols, phase_tex, first, units)
%PHASE_HEADER Two header rows: phase groups (with cmidrules) and quantity
%   [unit] (quantity only with units false).
groups = {}; i = 1; n = size(cols, 1);
while i <= n
    j = i;
    while j + 1 <= n && strcmp(cols{j + 1, 2}, cols{i, 2}), j = j + 1; end
    groups(end+1, :) = {cols{i, 2}, i, j}; %#ok<AGROW>
    i = j + 1;
end
n0 = numel(first);
mc = cellfun(@(p, a, b) sprintf('\\multicolumn{%d}{c}{%s}', b - a + 1, phase_tex.(p)), ...
             groups(:, 1), groups(:, 2), groups(:, 3), 'UniformOutput', false);
top = [repmat(' & ', 1, n0) strjoin(mc', ' & ') ' \\'];
rules = strjoin(cellfun(@(a, b) sprintf('\\cmidrule(lr){%d-%d}', n0 + a, n0 + b), ...
                groups(:, 2), groups(:, 3), 'UniformOutput', false)', ' ');
q = cell(1, n);
for k = 1:n
    if units, q{k} = sprintf('%s [%s]', C.name.(cols{k, 1}), C.unit.(cols{k, 1}));
    else, q{k} = C.name.(cols{k, 1}); end
end
H = {top, rules, [strjoin([first, q], ' & ') ' \\']};
end

function tex = table_env(caption, label, colspec, header, body)
lines = [{'% Requires \usepackage{booktabs} and \usepackage{multirow}.', ...
          '\begin{table}[!t]', '\centering', '\footnotesize', ...
          '\setlength{\tabcolsep}{3pt}', ['\caption{' caption '}'], ['\label{' label '}'], ...
          ['\begin{tabular}{' colspec '}'], '\toprule'}, header, {'\midrule'}, body, ...
         {'\bottomrule', '\end{tabular}', '\end{table}', ''}];
tex = strjoin(lines, newline);
end

function write_tex(d, name, tex)
if ~exist(d, 'dir'), mkdir(d); end
fid = fopen(fullfile(d, name), 'w'); fwrite(fid, tex, 'char'); fclose(fid);
fprintf('wrote %s\n', fullfile(d, name));
end
