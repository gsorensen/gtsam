function sim2_tables(rmse, nees, outages, C, folder)
%SIM2_TABLES Sim 2 LaTeX tables sim2_rmse.tex and sim2_nees.tex.
%   rmse, nees, outages: the tables of paper_sims_analyse('sim2', ...).
%   C: paper_sims_config(); folder: output folder.
%   One method: one-column tables with a column for each bias model (and
%   the GM gain). More methods: two-column tables with a column group for
%   each bias model and a column for each method.
methods = in_config_order(C.sim2_methods, rmse.method);
biases = in_config_order(C.sim2_biases, rmse.bias);
s.runs = max(rmse.runs);
s.durations = unique(outages(:, {'outage', 'duration'}), 'stable').duration';
s.phases = ["aided", "O" + (1:numel(s.durations))];
if isscalar(methods)
    one_method_tables(rmse, nees, outages, biases, s, C, folder);
else
    method_tables(rmse, nees, outages, methods, biases, s, C, folder);
end
end

% ------------------------------------------------------------------------
function one_method_tables(rmse, nees, outages, biases, s, C, folder)
nb = numel(biases);
bias_labels = config_labels(C.sim2_biases, biases);

% RMSE: a row for each quantity, a column for each bias model (+ GM gain).
rows = rmse_rows(rmse, outages, {''}, biases, s, C);
body = {};
for r = 1:size(rows, 1)
    [name, fmt, values] = rows{r, :};
    cells = arrayfun(@(x) sprintf(fmt{1}, x), values, 'UniformOutput', false);
    if nb == 2
        cells{end + 1} = sprintf('%+.1f', 100 * (values(1) - values(2)) / values(1)); %#ok<AGROW>
    end
    body{end + 1} = [strjoin([name, cells], ' & ') ' \\']; %#ok<AGROW>
end
titles = [{'RMSE'}, bias_labels];
if nb == 2
    titles{end + 1} = 'GM gain [\%]';
end
caption = ['Sim~2, long-range ECEF flight with a FOG IMU, SE$_2$(3) with the full ' ...
           'increment, one IMU factor across each GNSS outage: RMSE of the bias ' ...
           'and navigation states and the position error at the end of each ' ...
           'outage (RMS over $N = ' sprintf('%d', s.runs) '$ runs). GM gain: reduction of GM against CB.'];
tex_write(folder, 'sim2_rmse.tex', tex_table(caption, 'tab:sim2_rmse', ...
    ['l' repmat('c', 1, numel(titles) - 1)], {[strjoin(titles, ' & ') ' \\']}, body));

% NEES: a row for each state and bias model, a column for each phase.
np = numel(s.phases);
body = {};
for bi = 1:numel(C.sim2_nees_blocks)
    block = C.sim2_nees_blocks{bi};
    if bi > 1
        body{end + 1} = sprintf('\\cmidrule(lr){1-%d}', 2 + np); %#ok<AGROW>
    end
    values = zeros(nb, np);
    for b = 1:nb
        values(b, :) = nees_values(nees, '', biases{b}, block, s.phases);
    end
    cells = tex_bold_best(values, repmat({'%.2f'}, 1, np), 'nees');
    for b = 1:nb
        first = '';
        if b == 1
            first = sprintf('\\multirow{%d}{*}{%s}', nb, C.name.(block));
        end
        body{end + 1} = [strjoin([{first, bias_labels{b}}, cells(b, :)], ' & ') ' \\']; %#ok<AGROW>
    end
end
titles = [{'State', 'Bias', 'Aided'}, ...
          arrayfun(@(k) sprintf('O%d (%.0f~s)', k, s.durations(k)), 1:numel(s.durations), 'UniformOutput', false)];
caption = ['Sim~2: mean NEES (expected 3) in the aided flight and in each GNSS ' ...
           'outage, $N = ' sprintf('%d', s.runs) '$ runs; full $3\times3$ covariance for attitude, ' ...
           'velocity and position, diagonal for the biases. Bold: the value ' ...
           'closest to 3.'];
tex_write(folder, 'sim2_nees.tex', tex_table(caption, 'tab:sim2_nees', ...
    ['ll' repmat('c', 1, np)], {[strjoin(titles, ' & ') ' \\']}, body));
end

% ------------------------------------------------------------------------
function method_tables(rmse, nees, outages, methods, biases, s, C, folder)
nm = numel(methods);
nb = numel(biases);
method_labels = config_labels(C.sim2_methods, methods);
what = ['Ours: SE$_2$(3) with the full increment; Brossard: SE$_2$(3) with the ' ...
        'simple increment (both one IMU factor across each GNSS outage); ESKF: ' ...
        'multiplicative error-state Kalman filter with a standard ECEF strapdown'];

% RMSE: a row for each quantity, a column for each bias model and method;
% bold: the lowest value for each bias model.
rows = rmse_rows(rmse, outages, methods, biases, s, C);
body = {};
for r = 1:size(rows, 1)
    [name, fmt, values] = rows{r, :};
    cells = {};
    for b = 1:nb
        cells = [cells, tex_bold_best(values(:, b), fmt, 'min')']; %#ok<AGROW>
    end
    body{end + 1} = [strjoin([name, cells], ' & ') ' \\']; %#ok<AGROW>
end
header = [bias_group(C, biases, 1, nm)
          {[strjoin([{'RMSE'}, repmat(method_labels, 1, nb)], ' & ') ' \\']}];
caption = ['Sim~2, long-range ECEF flight with a FOG IMU: RMSE of the bias and ' ...
           'navigation states and the position error at the end of each outage ' ...
           '(RMS over $N = ' sprintf('%d', s.runs) '$ runs), for each bias model. ' what ...
           '. Bold: the lowest value for each bias model.'];
tex_write(folder, 'sim2_rmse.tex', tex_table(caption, 'tab:sim2_rmse', ...
    ['l' repmat('c', 1, nm * nb)], header, body, true));

% NEES: a row for each state and method, a column for each bias model and
% phase; bold: the value closest to 3 in each column.
np = numel(s.phases);
body = {};
for bi = 1:numel(C.sim2_nees_blocks)
    block = C.sim2_nees_blocks{bi};
    if bi > 1
        body{end + 1} = sprintf('\\cmidrule(lr){1-%d}', 2 + np * nb); %#ok<AGROW>
    end
    values = zeros(nm, np * nb);
    for m = 1:nm
        for b = 1:nb
            values(m, (b - 1) * np + (1:np)) = nees_values(nees, methods{m}, biases{b}, block, s.phases);
        end
    end
    cells = tex_bold_best(values, repmat({'%.2f'}, 1, np * nb), 'nees');
    for m = 1:nm
        first = '';
        if m == 1
            first = sprintf('\\multirow{%d}{*}{%s}', nm, C.name.(block));
        end
        body{end + 1} = [strjoin([{first, method_labels{m}}, cells(m, :)], ' & ') ' \\']; %#ok<AGROW>
    end
end
phase_titles = [{'Aided'}, cellstr("O" + (1:numel(s.durations)))];
header = [bias_group(C, biases, 2, np)
          {[strjoin([{'State', 'Filter'}, repmat(phase_titles, 1, nb)], ' & ') ' \\']}];
outage_text = strjoin(arrayfun(@(k) sprintf('O%d %.0f~s', k, s.durations(k)), ...
                               1:numel(s.durations), 'UniformOutput', false), ', ');
caption = ['Sim~2: mean NEES (expected 3) in the aided flight and in each GNSS ' ...
           'outage (' outage_text '), for each bias model, $N = ' sprintf('%d', s.runs) '$ runs; full ' ...
           '$3\times3$ covariance for attitude, velocity and position, diagonal ' ...
           'for the biases. ' what '. Bold: the value closest to 3.'];
tex_write(folder, 'sim2_nees.tex', tex_table(caption, 'tab:sim2_nees', ...
    ['ll' repmat('c', 1, np * nb)], header, body, true));
end

% ------------------------------------------------------------------------
function rows = rmse_rows(rmse, outages, methods, biases, s, C)
%RMSE_ROWS Rows of the RMSE table: {name [unit], format, values}, values
%   (methods x biases) for each quantity of C.sim2_rmse_rows and the
%   position error at the end of each outage. methods {''}: any method.
rows = cell(0, 3);
for k = 1:size(C.sim2_rmse_rows, 1)
    [q, phase] = C.sim2_rmse_rows{k, :};
    name = C.name.(q);
    if strcmp(phase, 'outage')
        name = [name ' (outages)']; %#ok<AGROW>
    end
    values = zeros(numel(methods), numel(biases));
    for m = 1:numel(methods)
        for b = 1:numel(biases)
            sel = matches(rmse, methods{m}, biases{b}) & rmse.phase == phase;
            values(m, b) = rmse.(q)(sel);
        end
    end
    rows(end + 1, :) = {{[name ' [' C.unit.(q) ']']}, {C.fmt.(q)}, values}; %#ok<AGROW>
end
for k = 1:numel(s.durations)
    values = zeros(numel(methods), numel(biases));
    for m = 1:numel(methods)
        for b = 1:numel(biases)
            values(m, b) = outages.pos_end(matches(outages, methods{m}, biases{b}) & outages.outage == k);
        end
    end
    rows(end + 1, :) = {{sprintf('Pos.\\ end O%d (%.0f~s) [m]', k, s.durations(k))}, {'%.1f'}, values}; %#ok<AGROW>
end
end

function v = nees_values(nees, method, bias, block, phases)
%NEES_VALUES Mean NEES of one method, bias and block for each phase.
v = zeros(1, numel(phases));
for p = 1:numel(phases)
    v(p) = nees.NEES(matches(nees, method, bias) & nees.block == block & nees.phase == phases(p));
end
end

function sel = matches(T, method, bias)
%MATCHES Rows of T with this bias and method (method '': any method).
sel = T.bias == bias;
if ~isempty(method)
    sel = sel & T.method == method;
end
end

function header = bias_group(C, biases, first, n_sub)
%BIAS_GROUP Header row with a \multicolumn title over each bias model and
%   the \cmidrule under it.
labels = config_labels(C.sim2_biases, biases);
titles = cellfun(@(x) sprintf('\\multicolumn{%d}{c}{%s}', n_sub, x), labels, 'UniformOutput', false);
rules = arrayfun(@(k) sprintf('\\cmidrule(lr){%d-%d}', first + 1 + k * n_sub, first + (k + 1) * n_sub), ...
                 0:numel(biases) - 1, 'UniformOutput', false);
header = {[repmat(' & ', 1, first) strjoin(titles, ' & ') ' \\']
          strjoin(rules, ' ')};
end

function keys = in_config_order(map, present)
%IN_CONFIG_ORDER Keys of a {key, label} list that are in present, in list order.
keys = map(ismember(map(:, 1), unique(present)), 1)';
end

function labels = config_labels(map, keys)
%CONFIG_LABELS Labels of keys in a {key, label} list (cell array).
labels = cell(1, numel(keys));
for k = 1:numel(keys)
    labels{k} = map{strcmp(map(:, 1), keys{k}), 2};
end
end
