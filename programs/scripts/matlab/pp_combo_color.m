function [color, label] = pp_combo_color(S, pose, bias)
%PP_COMBO_COLOR Colour and LaTeX label of a filter (pose SE3|SE23, bias cb|gm).
key = sprintf('%s+%s', upper(pose), upper(bias));
k = find(strcmp(S.combo_keys, key), 1);
if isempty(k), error('pp_combo_color: unknown filter %s', key); end
color = S.combo_colors(k, :);
label = S.combo_labels{k};
end
