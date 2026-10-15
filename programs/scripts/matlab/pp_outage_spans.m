function spans = pp_outage_spans(t, gnss)
%PP_OUTAGE_SPANS [t_start t_end] of each run of gnss == 0 (from the last
%   aided keyframe before to the first one after), as in the Python plots.
t = t(:); out = (gnss(:) == 0);
edges = diff([0; out; 0]);
i0 = find(edges == 1); i1 = find(edges == -1);   % i1 = first aided after
spans = zeros(numel(i0), 2);
for k = 1:numel(i0)
    spans(k, :) = [t(max(i0(k) - 1, 1)), t(min(i1(k), numel(t)))];
end
end
