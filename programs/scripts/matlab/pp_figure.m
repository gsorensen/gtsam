function [fig, tl] = pp_figure(S, rows, cols, width, height)
%PP_FIGURE Invisible figure with a compact tiledlayout (rows x cols).
if nargin < 4 || isempty(width),  width  = S.fig_width;  end
if nargin < 5 || isempty(height), height = S.fig_height; end
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', ...
             'Position', [100 100 width height]);
tl = tiledlayout(fig, rows, cols, 'TileSpacing', 'compact', 'Padding', 'compact');
end
