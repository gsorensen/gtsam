function s = nolag_caption(C, names)
%NOLAG_CAPTION Caption clause for the Sim 1 filters with no lag among names
%   (labels, for example {'ESKF', 'LIEKF'}): '; ESKF: ...; LIEKF: ... (no
%   lag)', or '' if there are none.
items = {};
for k = 1:size(C.sim1_nolag_tex, 1)
    if any(strcmp(names, C.sim1_nolag_tex{k, 1}))
        items{end + 1} = [C.sim1_nolag_tex{k, 1} ': ' C.sim1_nolag_tex{k, 2}]; %#ok<AGROW>
    end
end
if isempty(items)
    s = '';
else
    s = ['; ' strjoin(items, '; ') ' (no lag)'];
end
end
