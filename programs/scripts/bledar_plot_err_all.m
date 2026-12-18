function bledar_plot_err_all(R, names, colours, S, tho, file)
    % Errors and +-3 sigma of several cases of one flight in one figure
    % (2 x 3: pN pE pD roll pitch yaw), double column. R(i): output of
    % bledar_case_errors (fields T, E, S). names: cell of case names.
    % colours: one row per case. S: reference (t_takeoff). tho: handover.
    lbl = {'$\delta p_N$ [m]', '$\delta p_E$ [m]', '$\delta p_D$ [m]', ...
           '$\delta\phi$ [deg]', '$\delta\theta$ [deg]', '$\delta\psi$ [deg]'};
    nc = numel(R);
    fig = figure('Units', 'inches', 'Position', [1 1 7.16 3.6], 'Color', 'w', 'Visible', 'off');
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:6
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
        if k == 1; h_leg = [he hb]; end
        if isfinite(lim) && lim > 0; ylim(ax, 1.2 * [-lim lim]); end
        xlim(ax, [t0 t1]); ylabel(ax, lbl{k});
        if k > 3; xlabel(ax, 'Time since take-off [s]'); end
    end
    lg = legend(nexttile(tl, 1), h_leg, 'Orientation', 'horizontal', 'NumColumns', nc, 'FontSize', 7);
    lg.Layout.Tile = 'north';
    exportgraphics(fig, file, 'ContentType', 'vector');
    close(fig);
end
