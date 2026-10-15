function pp_sigma_band(ax, t, s3, color, S, lower)
%PP_SIGMA_BAND Shaded 3-sigma band in the line colour (FaceAlpha S.sigma_alpha),
%   with a thin edge line in the same colour, so overlapping bands stay apart.
%   Default: symmetric band [-s3, s3] around zero (signed errors). With
%   lower = 0: band [0, s3] (norms, RMS values). Gaps (NaN) split the band.
t = t(:); s3 = s3(:);
if nargin < 6 || isempty(lower), lo = -s3; else, lo = lower * ones(size(s3)); end
ok = isfinite(t) & isfinite(s3) & isfinite(lo);
edges = diff([0; ok; 0]);
starts = find(edges == 1); stops = find(edges == -1) - 1;
for k = 1:numel(starts)
    i = starts(k):stops(k);
    fill(ax, [t(i); flipud(t(i))], [s3(i); flipud(lo(i))], color, ...
         'FaceAlpha', S.sigma_alpha, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(ax, t(i), s3(i), '-', 'Color', color, 'LineWidth', S.line_w_sigma, ...
         'HandleVisibility', 'off');
    if nargin < 6 || isempty(lower)
        plot(ax, t(i), lo(i), '-', 'Color', color, 'LineWidth', S.line_w_sigma, ...
             'HandleVisibility', 'off');
    end
end
end
