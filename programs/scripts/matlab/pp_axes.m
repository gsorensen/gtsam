function pp_axes(ax, S, ylab, xlab)
%PP_AXES Fonts, LaTeX tick labels, grid and labels of one axes.
hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
set(ax, 'FontSize', S.axis_font_size, 'TickLabelInterpreter', 'latex');
if nargin >= 3 && ~isempty(ylab)
    ylabel(ax, ylab, 'Interpreter', 'latex', 'FontSize', S.axis_font_size);
end
if nargin >= 4 && ~isempty(xlab)
    xlabel(ax, xlab, 'Interpreter', 'latex', 'FontSize', S.axis_font_size);
end
end
