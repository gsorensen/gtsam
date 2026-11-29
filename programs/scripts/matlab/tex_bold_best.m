function cells = tex_bold_best(values, formats, rule)
%TEX_BOLD_BEST Table cells with the best value of each column in bold.
%   values:  matrix (rows x columns).
%   formats: one sprintf format for each column, for example {'%.3f'}.
%   rule:    'min' (the lowest value is best) or 'nees' (the value closest
%            to 3 is best).
%   The comparison uses the printed text: every cell that prints the same
%   as the best one is bold, and nothing is bold if all cells print the same.
[nr, nc] = size(values);
cells = cell(nr, nc);
for c = 1:nc
    for r = 1:nr
        cells{r, c} = sprintf(formats{c}, values(r, c));
    end
    if strcmp(rule, 'min')
        score = values(:, c);
    else
        score = abs(values(:, c) - 3);
    end
    if all(isnan(score))
        continue
    end
    [~, best] = min(score);                  % the first best row; NaN ignored
    is_best = strcmp(cells(:, c), cells{best, c});
    if all(is_best)
        continue
    end
    cells(is_best, c) = strcat('\textbf{', cells(is_best, c), '}');
end
end
