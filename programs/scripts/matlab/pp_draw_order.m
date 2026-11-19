function order = pp_draw_order(lines)
%PP_DRAW_ORDER Order to draw the filter lines: as given, but "Ours" right
%after "Van Loan", so that Ours is drawn on top where the two are the same.
order = 1:numel(lines);
o = find(lines == "Ours"); v = find(lines == "Van Loan");
if ~isempty(o) && ~isempty(v) && o < v
    order(o) = [];
    order = [order(1:find(order == v)) o order(find(order == v)+1:end)];
end
end
