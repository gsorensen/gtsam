% ifac_calib_rmse_tables.m
% RMSE tables of the df_flat flight (2025-06-04) for the thesis, from the
% same runs and references as plot_ifac_calib_errors.m.
%
%   angle_range_rmse_updated.tex   Table 5.1: ESKF NT, FGO TK, FGO GM; N E D, roll pitch yaw
%   angle_baro_rmse_updated.tex    Table 5.2: as 5.1, BLE angles + baro
%   rmse_table_noRobust_alt.tex    Table 5.3: Offline, Online warm, Online cold
%   rmse_table_tukeyM.tex          Table 5.4: Offline C2, Online C1-C3, warm/cold
%   rmse_table_GemanMcClure.tex    Table 5.5: as 5.4 for Geman-McClure
%
% RMSE per segment [0 200 300 415 600] s from the estimator start.
%   Position  error at the RTK samples of df_flat (nearest estimate).
%   Attitude  error at 100 Hz, wrapped to +/-180 deg; roll, pitch DUNE,
%             yaw RTK dual-antenna heading (unwrapped before interpolation).
% The published tables interpolated RTK to every estimator sample, and took
% the attitude (also yaw) from DUNE without wrapping the error.
%
% Usage: RUNS=<dir> ESKF_RUNS=<dir> OUT=<dir> DF_FLAT_CSV=<csv> matlab -batch ifac_calib_rmse_tables

clear; close all;
runs = getenv('RUNS'); eskf = getenv('ESKF_RUNS'); out = getenv('OUT'); csv = getenv('DF_FLAT_CSV');
src  = '/Volumes/T9/20250604_multirotor_drone_test/df_flat/';
dune = '/Volumes/T9/20250604_multirotor_drone_test/dune_logs/090828/mra/matlab/';
tau = 1749028082.16; off_dune = -0.09; dec = 20;
edges = [0, 200, 300, 415, 600];

%% References (as plot_ifac_calib_errors.m)
te = readmatrix(fullfile(runs, 'multirotor_test_angle_range_handover_no_robust_time.csv'));
t0 = te(1); ted = te(1:dec:end);
o = detectImportOptions(csv);
o.SelectedVariableNames = {'t', 'z_gnss_ned_1', 'z_gnss_ned_2', 'z_gnss_ned_3', 'gnss_meas_idx'};
G = readmatrix(csv, o); G = G(G(:, 5) ~= 0 & G(:, 1) > t0 & G(:, 1) <= te(end), :);
ref.pos = struct('t', G(:, 1), 'x', G(:, 2:4));
E = load([dune 'EstimatedState.mat']); E = E.EstimatedState;
rp = interp1(E.timestamp + off_dune - tau, [E.phi E.theta], ted, 'linear', nan);
rv = load([src 'drone/sentiboard/combined/matlab_01/sensor_4.mat']); rv = rv.ublox;
R = rv.NAV_RELPOSNED; ok = cellfun(@(p) bitand(double(p.flags), 256) > 0, R);
th = cellfun(@(p) p.timestamp, R(ok)) - tau; hh = deg2rad(cellfun(@(p) 1e-5 * double(p.relPosHeading), R(ok)));
b = [0.153 -0.019 -0.302] - [-0.310 0.156 -0.300];
yr = interp1(th(:), unwrap(hh(:)), ted, 'linear', nan) - atan2(b(2), b(1));
yr(abs(interp1(th(:), th(:), ted, 'nearest', nan) - ted) > 1.5) = nan;
ref.att = struct('t', ted, 'x', [rp yr]);
pos = @(p) seg_rmse(p, 'pos', ref.pos, t0, dec, edges);
att = @(p) seg_rmse(p, 'att', ref.att, t0, dec, edges);

%% Tables 5.1, 5.2: ESKF NT, FGO TK, FGO GM
for c = {'range', 'baro'}
    c = c{1}; %#ok<FXSET>
    pre = {[eskf '/nt_' c '_multirotor_test_mekf_angle_' c '_handover_natural_test_'], ...
           [runs '/multirotor_test_angle_' c '_handover_tukey_m_'], ...
           [runs '/multirotor_test_angle_' c '_handover_geman_mcclure_']};
    V = cellfun(@(p) [pos(p) att(p)], pre, 'UniformOutput', false);   % 4 x 6 each
    V = cat(3, V{:});                                                  % seg x col x method
    if strcmp(c, 'range')
        write_ifac(fullfile(out, 'angle_range_rmse_updated.tex'), V, 'RMSE BLE angular + RTK range.', 'tab:angle_range_rmse');
    else
        write_ifac(fullfile(out, 'angle_baro_rmse_updated.tex'), V, 'RMSE BLE angular + barometer.', 'tab:angle_baro_rmse');
    end
end

%% Tables 5.3-5.5: Calib, offline (IFAC run) and online warm / cold
on = @(start, r) sprintf('%s/multirotor_test_twoway_%sangle_range_handover_%s_', runs, start, r);
P = {pos([runs '/multirotor_test_angle_range_handover_no_robust_']), ...
     pos(on('', 'no_robust')), pos(on('cold_start_', 'no_robust'))};
write_norobust(fullfile(out, 'rmse_table_noRobust_alt.tex'), cat(3, P{:}));
kk = struct('tukey_m', {{'Tukey', 'C1 = 3, C2 = 4.6851, C3 = 6', 'rmse_table_tukeyM', 'tab:tukeyM'}}, ...
            'geman_mcclure', {{'GemanMcClure', 'C1 = 0.5, C2 = 1, C3 = 2', 'rmse_table_GemanMcClure', 'tab:gemanMcclure'}});
for tok = {'tukey_m', 'geman_mcclure'}
    tok = tok{1}; k = kk.(tok); %#ok<FXSET>
    off = pos([runs '/multirotor_test_angle_range_handover_' tok '_']);
    W = cat(3, off, pos(on('', [tok '_1'])), pos(on('', [tok '_2'])), pos(on('', [tok '_3'])));
    C = cat(3, off, pos(on('cold_start_', [tok '_1'])), pos(on('cold_start_', [tok '_2'])), pos(on('cold_start_', [tok '_3'])));
    write_robust(fullfile(out, [k{3} '.tex']), W, C, k{1}, k{2}, k{4});
end

%% Functions
function r = seg_rmse(prefix, q, ref, t0, dec, edges)
    % RMSE per segment [seg x 3]; attitude in deg with the error wrapped.
    t = readmatrix([prefix 'time.csv']); x = readmatrix([prefix q '.csv']);
    if size(x, 1) == 3, x = x'; end         % ins_mekf writes 3xN
    if strcmp(q, 'att')
        e = rad2deg(wrapToPi(x(1:dec:numel(t), :) - ref.x)); tt = ref.t - t0;
    else
        [tu, iu] = unique(t);
        e = interp1(tu, x(iu, :), ref.t, 'nearest') - ref.x; tt = ref.t - t0;
    end
    r = nan(numel(edges) - 1, 3);
    for s = 1:numel(edges) - 1
        es = e(tt >= edges(s) & tt < edges(s + 1), :);
        for i = 1:3, v = es(~isnan(es(:, i)), i); r(s, i) = sqrt(mean(v .^ 2)); end
    end
    fprintf('%-100s %s\n', prefix, mat2str(round(r, 3)));
end

function s = fmt(v, rank)
    % rank 1: bold, 2: italic (on values rounded to 3 decimals)
    s = sprintf('%.3f', v);
    if rank == 1, s = ['\textbf{' s '}']; elseif rank == 2, s = ['\textit{' s '}']; end
end

function k = ranks(v, two)
    % 1 for the lowest rounded value (ties too); 2 for the second lowest if two
    v = round(v, 3); u = unique(v); k = zeros(size(v));
    k(v == u(1)) = 1;
    if two && numel(u) > 1, k(v == u(2)) = 2; end
end

function write_ifac(fname, V, cap, lab)
    segs = {'RTK', 'SEG. 1', 'SEG. 2', 'SEG. 3'}; m = {'NT', 'TK', 'GM'};
    f = fopen(fname, 'w');
    fprintf(f, ['\\begin{table}[tb]\n    \\centering\n    \\caption{%s}\n    \\label{%s}\n' ...
        '    \\setlength{\\tabcolsep}{5pt}\n    \\begin{tabular}{c l c c c c c c}\n        \\toprule\n' ...
        '        &         &N [m] & E [m] & D [m] & $\\phi$ [$^{\\circ}$] & $\\theta$ [$^{\\circ}$] & $\\psi$ [$^{\\circ}$] \\\\\n'], cap, lab);
    for s = 1:4
        fprintf(f, '        \\midrule\n        %% %s\n        \\multirow{3}{*}{\\begin{sideways}%s\\end{sideways}}\n', segs{s}, segs{s});
        K = zeros(3, 6); for j = 1:6, K(:, j) = ranks(squeeze(V(s, j, :)), false); end
        for i = 1:3
            c = arrayfun(@(j) fmt(V(s, j, i), K(i, j)), 1:6, 'UniformOutput', false);
            fprintf(f, '            & %s & %s  \\\\\n', m{i}, strjoin(c, ' & '));
        end
    end
    fprintf(f, '        \\bottomrule\n    \\end{tabular}\n\\end{table}\n'); fclose(f);
end

function write_norobust(fname, P)
    % P: seg x 3 x {Offline, Online warm, Online cold}; RTK/SEG. 1 left, SEG. 2/3 right
    rows = {'Offline    ', 'Online warm', 'Online cold'}; segs = {'RTK', 'SEG. 1', 'SEG. 2', 'SEG. 3'};
    f = fopen(fname, 'w');
    fprintf(f, ['\\begin{table}[tb]\n\\centering\n%%\\scriptsize\n\\setlength{\\tabcolsep}{3pt}\n' ...
        '\\caption{NED position RMSE without robust estimation schemes. Lowest value shown in bold, second lowest in italics.}\n' ...
        '\\label{tab:rmse_table_noRobust}\n' ...
        '\\begin{tabular}{@{} l >{\\centering\\arraybackslash}p{0.6cm} c c c >{\\centering\\arraybackslash}p{0.6cm} c c c @{}}\n\\toprule\n' ...
        ' & & N [m] & E [m] & D [m] & & N [m] & E [m] & D [m] \\\\\n\\cmidrule(lr){3-5} \\cmidrule(lr){7-9}\n']);
    for blk = 1:2
        sl = blk; sr = blk + 2;
        if blk == 2, fprintf(f, '\\midrule\n'); end
        KL = zeros(3); KR = zeros(3);
        for j = 1:3, KL(:, j) = ranks(squeeze(P(sl, j, :)), true); KR(:, j) = ranks(squeeze(P(sr, j, :)), true); end
        for i = 1:3
            L = strjoin(arrayfun(@(j) fmt(P(sl, j, i), KL(i, j)), 1:3, 'UniformOutput', false), ' & ');
            Rr = strjoin(arrayfun(@(j) fmt(P(sr, j, i), KR(i, j)), 1:3, 'UniformOutput', false), ' & ');
            if i == 1
                fprintf(f, '%s & \\multirow{3}{*}{\\rotatebox{90}{%s}} & %s & \\multirow{3}{*}{\\rotatebox{90}{%s}} & %s \\\\\n', rows{i}, segs{sl}, L, segs{sr}, Rr);
            else
                fprintf(f, '%s & & %s & & %s \\\\\n', rows{i}, L, Rr);
            end
        end
    end
    fprintf(f, '\\bottomrule\n\\end{tabular}\n\\vspace*{-0.25cm}\n\\end{table}\n'); fclose(f);
end

function write_robust(fname, W, C, name, cs, lab)
    % W, C: seg x 3 x {Offline C2, Online C1, C2, C3}, warm and cold
    segs = {'RTK', 'SEG. 1', 'SEG. 2', 'SEG. 3'}; rl = {'Offline & C2', 'Online & C1', ' & C2', ' & C3'};
    f = fopen(fname, 'w');
    fprintf(f, ['\\begin{table}[tb]\n\\centering\n' ...
        '\\caption{NED position RMSE for %s with threshold values %s. Lowest value shown in bold, second lowest in italics.}\n' ...
        '\\label{%s}\n\\renewcommand{\\arraystretch}{1.08}\n\\setlength{\\extrarowheight}{0.3pt}\n\\setlength{\\tabcolsep}{5pt}\n\\small\n' ...
        '\\begin{tabular}{@{} l l l c c c c c c @{}}\n\\toprule\n' ...
        '& &  & \\multicolumn{2}{c}{N [m]} & \\multicolumn{2}{c}{E [m]} & \\multicolumn{2}{c}{D [m]} \\\\\n' ...
        '\\cmidrule(lr){4-5} \\cmidrule(lr){6-7} \\cmidrule(lr){8-9} \n' ...
        '& & C\\# & Warm & Cold & Warm & Cold & Warm & Cold \\\\\n'], name, cs, lab);
    for s = 1:4
        fprintf(f, '\\midrule\n');
        X = zeros(4, 6);                    % rows x [N warm, N cold, E warm, ...]
        for j = 1:3, X(:, 2*j-1) = squeeze(W(s, j, :)); X(:, 2*j) = squeeze(C(s, j, :)); end
        K = zeros(4, 6); for j = 1:6, K(:, j) = ranks(X(:, j), true); end
        for i = 1:4
            c = strjoin(arrayfun(@(j) fmt(X(i, j), K(i, j)), 1:6, 'UniformOutput', false), ' & ');
            if i == 1
                fprintf(f, '  \\multirow{4}{*}{\\rotatebox{90}{\\parbox[t]{1.2cm}{\\centering %s}}} & %s & %s \\\\\n', segs{s}, rl{i}, c);
            else
                fprintf(f, '  & %s & %s \\\\\n', rl{i}, c);
            end
        end
    end
    fprintf(f, '\\bottomrule\n\\end{tabular}\n\\vspace*{-0.25cm}\n\\end{table}\n'); fclose(f);
end
