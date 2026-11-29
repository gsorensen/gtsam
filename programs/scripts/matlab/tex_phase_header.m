function header = tex_phase_header(C, cols, phase_tex, first, with_units)
%TEX_PHASE_HEADER Two header rows of a table with columns grouped by phase.
%   cols: {quantity, phase} of each data column, in order (quantity: a block
%         of C.blocks; neighbouring columns of the same phase form a group).
%   phase_tex: struct of the phase titles, for example phase_tex.flight.
%   first: titles of the leading columns, for example {'Lag [s]', 'Filter'}.
%   with_units: true writes 'Att. [deg]', false only 'Att.'.
%   Row 1: a \multicolumn title over each phase group and a \cmidrule under
%   it; row 2: the column titles.
n0 = numel(first);
nc = size(cols, 1);
titles = {};
rules = {};
c = 1;
while c <= nc
    last = c;
    while last < nc && strcmp(cols{last + 1, 2}, cols{c, 2})
        last = last + 1;
    end
    titles{end + 1} = sprintf('\\multicolumn{%d}{c}{%s}', last - c + 1, phase_tex.(cols{c, 2})); %#ok<AGROW>
    rules{end + 1} = sprintf('\\cmidrule(lr){%d-%d}', n0 + c, n0 + last); %#ok<AGROW>
    c = last + 1;
end
names = cell(1, nc);
for k = 1:nc
    q = cols{k, 1};
    if with_units
        names{k} = sprintf('%s [%s]', C.name.(q), C.unit.(q));
    else
        names{k} = C.name.(q);
    end
end
header = {[repmat(' & ', 1, n0) strjoin(titles, ' & ') ' \\']
          strjoin(rules, ' ')
          [strjoin([first, names], ' & ') ' \\']};
end
