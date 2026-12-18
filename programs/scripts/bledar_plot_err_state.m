function bledar_plot_err_state(R, names, colours, S, tho, idx, lbl, file)
    % Errors and +-3 sigma of several cases of one flight for one state, 3 x 1,
    % single column, legend on top. R(i): output of bledar_case_errors
    % (fields T, E, S). idx: the three cells of R(i).T to plot (1:3 position,
    % 7:9 velocity, 4:6 attitude). lbl: the three y labels. names: cell of
    % case names. colours: one row per case. S: reference (t_takeoff).
    % tho: handover.
    nc = numel(R);
    fig = figure('Units', 'inches', 'Position', [1 1 3.5 3.9], 'Color', 'w', 'Visible', 'off');
    tl = tiledlayout(fig, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    for j = 1:3
        k = idx(j);
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        lim = 0; t0 = inf; t1 = -inf; hb = gobjects(0); he = gobjects(0);
        for i = 1:nc                               % bands first, errors on top
            t = R(i).T{k} - S.t_takeoff; s = 3 * R(i).S{k};
            ok = isfinite(s); t = t(ok); s = s(ok);
            hb(end+1) = fill(ax, [t; flipud(t)], [s; -flipud(s)], colours(i,:), 'FaceAlpha', 0.2, ...
                             'EdgeColor', 'none', 'DisplayName', [names{i} ' $\pm 3\sigma$']); %#ok<AGROW>
        end
        for i = 1:nc
            t = R(i).T{k} - S.t_takeoff; e = R(i).E{k}; s = 3 * R(i).S{k};
            he(end+1) = plot(ax, t, e, '-', 'Color', colours(i,:), 'LineWidth', 0.6, ...
                             'DisplayName', names{i}); %#ok<AGROW>
            post = R(i).T{k} >= tho;
            lim = max(lim, prctile(abs([e(post); s(post)]), 99.5));
            t0 = min(t0, t(1)); t1 = max(t1, t(end));
        end
        xline(ax, tho - S.t_takeoff, 'k:', 'LineWidth', 0.6, 'HandleVisibility', 'off');
        if j == 1; h_leg = he; end
        if isfinite(lim) && lim > 0; ylim(ax, 1.2 * [-lim lim]); end
        xlim(ax, [t0 t1]); ylabel(ax, lbl{j});
        if j < 3; set(ax, 'XTickLabel', []); else; xlabel(ax, 'Time since take-off [s]'); end
    end
    % Short names and short line samples: one row, and MATLAB sizes the box
    % of LaTeX text too small with the default tokens.
    nm = strcat(strrep(strrep(names, 'multilateration', 'mult.'), 'synthetic', 'syn.'), '\quad');
    lg = legend(nexttile(tl, 1), h_leg, nm, 'Orientation', 'horizontal', 'NumColumns', nc, 'FontSize', 7);
    lg.Layout.Tile = 'north'; lg.ItemTokenSize = [12 8];
    exportgraphics(fig, file, 'ContentType', 'vector');
    close(fig);
end
