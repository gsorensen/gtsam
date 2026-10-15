function h = pp_shade_outages(ax, spans, S)
%PP_SHADE_OUTAGES Dark grey background over each GNSS outage [t0 t1] (rows).
%   Returns the first patch handle (for the legend), or [] without outages.
h = [];
yl = ylim(ax);
for k = 1:size(spans, 1)
    p = patch(ax, spans(k, [1 2 2 1]), yl([1 1 2 2]), S.outage_color, ...
              'FaceAlpha', S.outage_alpha, 'EdgeColor', 'none', ...
              'HandleVisibility', 'off');
    uistack(p, 'bottom');
    if k == 1, h = p; end
end
ylim(ax, yl);
end
