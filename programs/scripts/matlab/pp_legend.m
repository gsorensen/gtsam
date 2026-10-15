function L = pp_legend(tl, handles, labels, S, ncols)
%PP_LEGEND Legend above the tiled layout, one row, LaTeX, no box.
if nargin < 5 || isempty(ncols), ncols = min(numel(handles), S.legend_num_columns); end
L = legend(handles, labels, 'Interpreter', 'latex', 'Orientation', 'horizontal', ...
           'NumColumns', ncols, 'FontSize', S.legend_font_size, 'Box', 'off');
L.Layout.Tile = 'north';
end
