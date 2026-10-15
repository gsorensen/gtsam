function pp_export(fig, base)
%PP_EXPORT Save as vector PDF and 300 dpi PNG (base without extension).
[d, ~] = fileparts(base);
if ~isempty(d) && ~exist(d, 'dir'), mkdir(d); end
exportgraphics(fig, [char(base) '.pdf'], 'ContentType', 'vector');
exportgraphics(fig, [char(base) '.png'], 'Resolution', 300);
close(fig);
fprintf('saved %s.{pdf,png}\n', base);
end
