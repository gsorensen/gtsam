function [t, y] = pp_decimate(t, y, n)
%PP_DECIMATE Reduce a line to about n points for a small vector PDF. Keeps
%   the minimum and the maximum of each of n/2 time bins (in time order), so
%   spikes stay visible. Lines with n points or fewer are not changed.
t = t(:); y = y(:);
if numel(t) <= n, return; end
nb = floor(n / 2);
b = min(nb, 1 + floor((0:numel(t) - 1)' * nb / numel(t)));
keep = false(size(t));
[~, imin] = splitapply(@nanmin_idx, y, (1:numel(y))', b);
[~, imax] = splitapply(@nanmax_idx, y, (1:numel(y))', b);
keep([imin; imax]) = true;
keep([1 end]) = true;
t = t(keep); y = y(keep);
end

function [v, i] = nanmin_idx(y, idx)
[v, k] = min(y); i = idx(k);
end

function [v, i] = nanmax_idx(y, idx)
[v, k] = max(y); i = idx(k);
end
