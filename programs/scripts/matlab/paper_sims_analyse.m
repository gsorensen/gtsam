function [rmse, nees, series, outages] = paper_sims_analyse(sim, manifest, C, exclude_runs)
%PAPER_SIMS_ANALYSE RMSE, mean NEES and NEES series of the paper sims.
%   [rmse, nees, series, outages] = paper_sims_analyse(sim, manifest, C, exclude_runs)
%   sim:      'sim1' or 'sim2'.
%   manifest: TSV with one result CSV per row (no header):
%             sim1: filter, init, lag, bias, run, csv (lag '-': a filter
%                   with no lag, drawn in the panel of each lag),
%             sim2: run, pose, bias, method, csv (only pose SE23 is used).
%   C:        paper_sims_config().
%   exclude_runs: runs to leave out for all filters, e.g. [77 82] (default
%             none).
%
%   Outputs (MATLAB tables, one row for each case):
%   rmse:    the case keys (sim1: filter, init, lag; sim2: method, bias),
%            phase, runs and the RMSE of each block in C.blocks (scaled to
%            the units of C.unit). lag is NaN for a filter with no lag.
%   nees:    the case keys, phase, block, runs, NEES (mean over the runs and
%            the samples of the phase).
%   series:  panel, line, block, t, gnss, nees, runs: the mean NEES over the
%            runs at each time (long format; plot_paper_nees_ml.m), rounded
%            to 6 significant digits as stored in nees_time.tsv.
%   outages: sim2 only: method, bias, outage, duration, pos_end (position
%            error at the end of the outage, RMS over the runs).
%
%   NEES: e' C^-1 e with the full 3x3 covariance of the logged errors
%   (attitude in Euler angles, velocity and position in NED; expected 3);
%   the bias NEES of Sim 2 is diagonal, sum(e_i^2 / sigma_i^2), as only the
%   bias 3-sigma values are logged.
if nargin < 4, exclude_runs = []; end

switch sim
    case 'sim1'
        M = read_manifest(manifest, ["filter" "init" "lag" "bias" "run" "csv"]);
        M = M(~ismember(str2double(M.run), exclude_runs), :);
        keys = ["filter" "init" "lag"];
    case 'sim2'
        M = read_manifest(manifest, ["run" "pose" "bias" "method" "csv"]);
        M = M(M.pose == "SE23", :);
        keys = ["method" "bias"];
    otherwise
        error('paper_sims_analyse: unknown sim %s', sim);
end
cases = unique(M(:, keys), 'stable');            % in manifest order
multi_method = strcmp(sim, 'sim2') && numel(unique(M.method)) > 1;
if strcmp(sim, 'sim1')
    lags = unique(str2double(M.lag(M.lag ~= "-")));
end

rmse = table(); nees = table(); series = table(); outages = table();
for c = 1:height(cases)
    key = cases(c, :);
    files = M.csv(all(M{:, keys} == key{1, :}, 2));
    runs = cellfun(@read_result, files, 'UniformOutput', false);
    R = numel(runs);
    t = runs{1}.t;
    gnss = runs{1}.gnss;

    % Phases: logical masks over the samples.
    if strcmp(sim, 'sim1')
        [ph_names, ph_masks] = sim1_phases(C, t);
        [ph_rmse, mask_rmse] = deal(ph_names, ph_masks);
        blocks_nees = ["Att" "Vel" "Pos"];
    else
        spans = outage_spans(gnss);
        [ph_rmse, mask_rmse] = deal(["all" "aided" "outage"], {true(size(t)), gnss ~= 0, gnss == 0});
        ph_names = ["aided", "O" + (1:size(spans, 1))];
        ph_masks = [{gnss ~= 0}, arrayfun(@(k) span_mask(t, spans(k, :)), 1:size(spans, 1), ...
                                          'UniformOutput', false)];
        blocks_nees = string(C.sim2_nees_blocks);
    end

    % RMSE of each block in each phase.
    for p = 1:numel(ph_rmse)
        row = [key, table(ph_rmse(p), R, 'VariableNames', {'phase', 'runs'})];
        for b = string(C.blocks)
            row.(b) = block_rmse(runs, C.err.(b), C.scale.(b), mask_rmse{p});
        end
        rmse = [rmse; row]; %#ok<AGROW>
    end

    % Mean NEES of each block in each phase, and over time.
    for b = blocks_nees
        N = zeros(R, numel(t));
        for r = 1:R
            N(r, :) = run_nees(runs{r}, C, b);
        end
        for p = 1:numel(ph_names)
            x = N(:, ph_masks{p});
            row = [key, table(ph_names(p), b, R, mean(x(:), 'omitnan'), ...
                              'VariableNames', {'phase', 'block', 'runs', 'NEES'})];
            nees = [nees; row]; %#ok<AGROW>
        end
        [panels, line] = series_labels(C, sim, key, multi_method);
        if strcmp(sim, 'sim1') && key.lag == "-"
            panels = series_panel(key.init, lags);     % no lag: every lag panel
        end
        nt = round(mean(N, 1, 'omitnan')', 6, 'significant');
        for panel = panels
            series = [series; table(repmat(panel, numel(t), 1), repmat(line, numel(t), 1), ...
                repmat(b, numel(t), 1), t, gnss, nt, repmat(R, numel(t), 1), ...
                'VariableNames', {'panel', 'line', 'block', 't', 'gnss', 'nees', 'runs'})]; %#ok<AGROW>
        end
    end

    % Sim 2: position error at the end of each outage.
    if strcmp(sim, 'sim2')
        for k = 1:size(spans, 1)
            i0 = spans(k, 1); i1 = spans(k, 2);
            pos_end = sqrt(mean(cellfun(@(r) sum(r{i1, C.err.Pos} .^ 2), runs)));
            row = [key, table(k, t(i1) - t(i0 - 1), pos_end, ...
                              'VariableNames', {'outage', 'duration', 'pos_end'})];
            outages = [outages; row]; %#ok<AGROW>
        end
    end
end

% lag as a number (NaN for a filter with no lag).
if strcmp(sim, 'sim1')
    rmse.lag = str2double(rmse.lag);
    nees.lag = str2double(nees.lag);
end
end

% ------------------------------------------------------------------------
function M = read_manifest(file, names)
%READ_MANIFEST Manifest TSV (no header) as a table of strings.
lines = splitlines(strtrim(string(fileread(file))));
M = array2table(split(lines, char(9)), 'VariableNames', names);
end

function T = read_result(file)
%READ_RESULT One result CSV as a table with the column names of its header.
fid = fopen(file, 'r');
header = strsplit(strtrim(fgetl(fid)), ',');
fclose(fid);
X = readmatrix(file, 'NumHeaderLines', 1, 'Delimiter', ',', 'FileType', 'text');
T = array2table(X, 'VariableNames', header);
end

function [names, masks] = sim1_phases(C, t)
names = string(C.sim1_phases(:, 1))';
masks = cell(1, numel(names));
for p = 1:numel(names)
    lim = C.sim1_phases{p, 2};
    masks{p} = t >= lim(1) & t < lim(2);
end
end

function spans = outage_spans(gnss)
%OUTAGE_SPANS [first last] sample index of each run of gnss == 0.
d = diff([0; gnss(:) == 0; 0]);
spans = [find(d == 1), find(d == -1) - 1];
end

function m = span_mask(t, span)
m = false(size(t));
m(span(1):span(2)) = true;
end

function v = block_rmse(runs, cols, scale, mask)
%BLOCK_RMSE Root of the mean over runs and samples of the squared error norm.
ms = zeros(numel(runs), 1);
for r = 1:numel(runs)
    E = runs{r}{mask, cols};
    ms(r) = mean(sum(E .^ 2, 2));
end
v = scale * sqrt(mean(ms));
end

function n = run_nees(T, C, block)
%RUN_NEES NEES of one run at each sample (NaN where the covariance is not
%   positive): full 3x3 for Att/Vel/Pos, diagonal for the biases.
E = T{:, C.err.(block)};
n = nan(height(T), 1);
if isfield(C.sig3, block)
    var = (T{:, C.sig3.(block)} / 3) .^ 2;
    ok = all(var > 0, 2);
    n(ok) = sum(E(ok, :) .^ 2 ./ var(ok, :), 2);
    return
end
u = T{:, "cov_" + lower(block) + "_" + ["00" "01" "02" "11" "12" "22"]};
ok = all(u(:, [1 4 6]) > 0, 2);
P = reshape(u(ok, [1 2 3 2 4 5 3 5 6])', 3, 3, []);   % one covariance per page
e = reshape(E(ok, :)', 3, 1, []);
n(ok) = squeeze(sum(e .* pagemldivide(P, e), 1));
end

function [panels, line] = series_labels(C, sim, key, multi_method)
%SERIES_LABELS Panel(s) and line label of one case in the NEES series.
if strcmp(sim, 'sim1')
    panels = series_panel(key.init, str2double(key.lag));
    line = label(C.sim1_filters, key.filter);
elseif multi_method                 % a panel for each bias, a line for each method
    panels = label(C.sim2_biases, key.bias);
    line = label(C.sim2_methods, key.method);
else                                % one panel, a line for each bias
    panels = "Sim 2";
    line = label(C.sim2_biases, key.bias);
end
end

function p = series_panel(init, lags)
if init == "2,2,90", head = "Unknown"; else, head = "Known"; end
p = head + " heading, lag " + string(lags(:)') + " s";
end

function s = label(map, key)
%LABEL Label of key in a {key, label} configuration list (key if none).
k = find(strcmp(map(:, 1), key), 1);
if isempty(k), s = string(key); else, s = string(map{k, 2}); end
end
