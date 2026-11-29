function make_paper_outputs(sim, root)
%MAKE_PAPER_OUTPUTS All paper tables and figures of Sim 1 or Sim 2.
%   make_paper_outputs('sim1')          uses C.root.sim1 (paper_sims_config)
%   make_paper_outputs('sim2', root)    uses another result folder
%
%   Reads root/results/manifest.tsv (written by run_sim1.sh / run_sim2.sh)
%   and writes:
%   Sim 1: root/paper/ without the runs in C.sim1_exclude_runs (summaries
%          in root/results/no_failed) and root/paper_all100/ with all runs
%          (summaries in root/results/all100). Each paper folder gets
%          tables/ (sim1_rmse, sim1_nees, sim1_nees_wide) and figures/ (the
%          11 NEES figures without the lines in C.sim1_fig_skip, and
%          sim1_profile).
%   Sim 2: root/paper/tables (sim2_rmse, sim2_nees) and root/paper/figures
%          (sim2_nees, longrange_gm_cb_outages_sim2 for Ours, sim2_path);
%          summaries in root/results.
%   The profile and path figures need one clean generator run; it is made
%   in a temporary folder.
%   Then copy to Overleaf with sync_sims_to_overleaf.sh.
C = paper_sims_config();
if nargin < 2
    root = C.root.(sim);
end
res = fullfile(root, 'results');
manifest = fullfile(res, 'manifest.tsv');
set(0, 'DefaultFigureVisible', 'off');

switch sim
    case 'sim1'
        clean = clean_run('sim1', C);
        if isempty(C.sim1_exclude_runs)
            sets = struct('name', {'all100'}, 'exclude', {[]}, 'paper', {'paper'});
        else
            sets = struct('name', {'no_failed', 'all100'}, ...
                          'exclude', {C.sim1_exclude_runs, []}, ...
                          'paper', {'paper', 'paper_all100'});
        end
        for s = sets
            fprintf('=== Sim 1: %s -> %s\n', s.name, s.paper);
            [rmse, nees, series] = paper_sims_analyse('sim1', manifest, C, s.exclude);
            out = fullfile(res, s.name);
            write_results(out, rmse, nees, series);
            tables = fullfile(root, s.paper, 'tables');
            figures = fullfile(root, s.paper, 'figures');
            sim1_tables(rmse, nees, C, tables);
            sim1_nees_wide(series, C, tables);
            sim1_figures(series, C, out, figures);
            plot_sim1_profile_ml(clean, fullfile(figures, 'sim1_profile'));
        end

    case 'sim2'
        fprintf('=== Sim 2\n');
        [rmse, nees, series, outages] = paper_sims_analyse('sim2', manifest, C);
        write_results(res, rmse, nees, series);
        sim2_tables(rmse, nees, outages, C, fullfile(root, 'paper', 'tables'));
        figures = fullfile(root, 'paper', 'figures');
        plot_paper_nees_ml(fullfile(res, 'nees_time.tsv'), fullfile(figures, 'sim2_nees'), ...
                           [], ["Att" "Vel" "Pos" "AccB" "GyrB"], [], [0.2 20], [], [], false, false);
        % The GM/CB outage figure is for Ours only.
        ours = fullfile(res, 'manifest_ours.tsv');
        keep_lines(manifest, ours, @(fields) fields(4) == "Our-full");
        plot_gm_cb_outages_ml(ours, 'sim2', figures);
        plot_sim2_path_ml(clean_run('sim2', C), fullfile(figures, 'sim2_path'));

    otherwise
        error('make_paper_outputs: unknown sim %s (expected sim1 or sim2)', sim);
end
fprintf('Done. Paper files in %s; copy them with sync_sims_to_overleaf.sh.\n', root);
end

% ------------------------------------------------------------------------
function sim1_figures(series, C, out, figures)
%SIM1_FIGURES The 11 Sim 1 NEES figures, without the lines in C.sim1_fig_skip.
series = series(~ismember(series.line, C.sim1_fig_skip), :);
tsv = fullfile(out, 'nees_time_fig.tsv');
writetable(series, tsv, 'FileType', 'text', 'Delimiter', '\t');
lags = unique(str2double(extractBetween(series.panel, "lag ", " s")))';
blocks = ["Att" "Vel" "Pos"];
small = {[], [], [660 720], 3, false};             % one-column size, 3 legend columns
f = @(name) fullfile(figures, name);
plot_paper_nees_ml(tsv, f('sim1_nees_unknown'), "Unknown heading, lag " + lags + " s", blocks);
plot_paper_nees_ml(tsv, f('sim1_nees_known'), "Known heading, lag " + lags + " s", blocks);
plot_paper_nees_combined_ml(tsv, f('sim1_nees_combined'), lags);
for lag = lags
    known = sprintf("Known heading, lag %g s", lag);
    unknown = sprintf("Unknown heading, lag %g s", lag);
    plot_paper_nees_combined_ml(tsv, f(sprintf('sim1_nees_combined_lag%g', lag)), lag);
    plot_paper_nees_ml(tsv, f(sprintf('sim1_nees_lag%g', lag)), [known unknown], blocks, small{:});
    plot_paper_nees_ml(tsv, f(sprintf('sim1_nees_known_lag%g', lag)), known, blocks, small{:}, false);
    plot_paper_nees_ml(tsv, f(sprintf('sim1_nees_unknown_lag%g', lag)), unknown, blocks, small{:}, false);
end
end

function write_results(out, rmse, nees, series)
%WRITE_RESULTS Summaries and NEES series as TSV, and the summaries to the
%   console.
if ~exist(out, 'dir')
    mkdir(out);
end
opts = {'FileType', 'text', 'Delimiter', '\t'};
writetable(rmse, fullfile(out, 'rmse_summary.tsv'), opts{:});
writetable(nees, fullfile(out, 'nees_summary.tsv'), opts{:});
writetable(series, fullfile(out, 'nees_time.tsv'), opts{:});
disp(rmse);
end

function keep_lines(in, out, keep)
%KEEP_LINES Copy the lines of the TSV in whose tab-separated fields keep().
lines = splitlines(strtrim(string(fileread(in))));
lines = lines(arrayfun(@(l) keep(split(l, char(9))), lines));
writelines(lines, out);
end

function csv = clean_run(sim, C)
%CLEAN_RUN Make one clean generator run (paper settings) in a temporary
%   folder and return its CSV (run 01, no noise and no bias).
folder = tempname;
mkdir(folder);
if strcmp(sim, 'sim1')
    run_sim1_generator(fullfile(C.sim_dir, 'run_takeoff_mems_simulation.m'), folder);
    csv = fullfile(folder, 'takeoff_mems_01_100Hz_aided_at_1Hz_cpp.csv');
else
    run_sim2_generator(fullfile(C.sim_dir, 'run_longrange_ecef_simulation.m'), folder);
    csv = fullfile(folder, 'longrange_fog_nom_gnss_ecef_01_100Hz_aided_at_1Hz_cpp.csv');
end
end

% The generator scripts read their settings from the workspace and clear all
% other variables; each runs in its own function workspace here.
function run_sim1_generator(script, data_dir)
num_mc_runs = 1; imu_hz = 100; imu_sub = 20; %#ok<NASGU>
profile = 'abrupt_outage'; imu_agg = 'coning_sculling'; %#ok<NASGU>
run(script);
end

function run_sim2_generator(script, data_dir)
num_mc_runs = 1; manoeuvre_mode = 'nominal'; imu_grades = {'fog'}; aiding = 'gnss'; %#ok<NASGU>
run(script);
end
