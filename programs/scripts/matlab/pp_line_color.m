function c = pp_line_color(S, name, k)
%PP_LINE_COLOR Colour of line k with the name name: a fixed colour for each
%filter, the same in every figure (GTSAM green, Brossard pink, Ours blue,
%Van Loan orange, LIEKF sky blue, ESKF vermillion), otherwise palette colour k.
switch char(name)
    case 'GTSAM',    c = S.palette(1, :);
    case 'Brossard', c = S.palette(2, :);
    case 'Ours',     c = S.palette(3, :);
    case 'Van Loan', c = S.palette(4, :);
    case 'LIEKF',    c = S.palette(5, :);
    case 'ESKF',     c = S.palette(6, :);
    otherwise,       c = S.palette(k, :);
end
end
