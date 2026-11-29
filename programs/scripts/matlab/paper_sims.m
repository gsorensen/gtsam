function paper_sims(mode, input, out_dir, table_dir, exclude_runs)
%PAPER_SIMS Summaries, LaTeX tables and NEES series of the paper sims.
%   paper_sims('sim1', manifest, out_dir, table_dir, exclude_runs)
%       Sim 1 (run_sim1.sh): sim1_rmse.tex and sim1_nees.tex. exclude_runs:
%       runs left out for all filters, for example '77,82' (default none).
%   paper_sims('sim1_wide', nees_time_tsv, '', table_dir)
%       Sim 1 two-column NEES table sim1_nees_wide.tex, from the
%       nees_time.tsv that the 'sim1' call writes.
%   paper_sims('sim2', manifest, out_dir, table_dir)
%       Sim 2 (run_sim2.sh): sim2_rmse.tex and sim2_nees.tex.
%
%   out_dir gets rmse_summary.tsv, nees_summary.tsv and nees_time.tsv (the
%   NEES series for plot_paper_nees_ml.m). table_dir '' writes no tables.
%   The analysis is in paper_sims_analyse.m, the tables in sim1_tables.m,
%   sim1_nees_wide.m and sim2_tables.m, and the settings (phases, filters,
%   labels, table columns) in paper_sims_config.m.
if nargin < 4, table_dir = ''; end
if nargin < 5, exclude_runs = ''; end
C = paper_sims_config();

switch mode
    case 'sim1'
        if ischar(exclude_runs) || isstring(exclude_runs)
            exclude_runs = str2double(split(string(exclude_runs), ","));
        end
        [rmse, nees, series] = paper_sims_analyse('sim1', input, C, exclude_runs);
        write_results(out_dir, rmse, nees, series);
        if ~isempty(table_dir)
            sim1_tables(rmse, nees, C, table_dir);
        end
    case 'sim1_wide'
        series = readtable(input, 'FileType', 'text', 'Delimiter', '\t', 'TextType', 'string');
        sim1_nees_wide(series, C, table_dir);
    case 'sim2'
        [rmse, nees, series, outages] = paper_sims_analyse('sim2', input, C);
        write_results(out_dir, rmse, nees, series);
        if ~isempty(table_dir)
            sim2_tables(rmse, nees, outages, C, table_dir);
        end
    otherwise
        error('paper_sims: unknown mode %s (expected sim1, sim1_wide or sim2)', mode);
end
end

function write_results(out_dir, rmse, nees, series)
%WRITE_RESULTS Summaries and NEES series as TSV; the summaries also to the
%   console (run_sim*.sh keeps them in summary.txt).
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end
opts = {'FileType', 'text', 'Delimiter', '\t'};
writetable(rmse, fullfile(out_dir, 'rmse_summary.tsv'), opts{:});
writetable(nees, fullfile(out_dir, 'nees_summary.tsv'), opts{:});
writetable(series, fullfile(out_dir, 'nees_time.tsv'), opts{:});
disp(rmse);
disp(nees);
end
