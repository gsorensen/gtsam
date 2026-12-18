% make_f3_synthetic_cs.m
% Flight 3 (2026-11-03, T9): CS range calibration and a synthetic range to
% R5 (the CS reflector at the DF array). The R5 CS has data only until about
% 694 s, so flight 3 has no real DF+CS(R5) after that.
%
% Residual of a CS range: r = z - |p_rtk - p_Rl|, with the RTK position
% (carrier fixed, linear interpolation; antenna lever arm ignored, as
% tune_bledar_plus_sigmas.py). Over the aided phase [t_ho, end]:
%   offset of Rl = median(r)                      (in-sample calibration)
%   CS sigma     = 1.4826 median|r - median r|    (all reflectors together)
%
% Synthetic R5 range, at the time of each R3 range (R3 has the most ranges
% in the air):
%   z5(t) = |p_rtk(t) - t_rn| + (r3(t) - median r3)
% It has the noise and the outages of the real R3, without its offset. Use
% it with offset 0 for R5. Ranges with no RTK position are left out.
%
% Output: <root>/data/f3/cs_synth.csv (time, link = 5, range)
% Usage: matlab -batch make_f3_synthetic_cs   (root: env ROOT or T9 default)

root = getenv('ROOT'); if isempty(root); root = '/Volumes/T9/bledar_plus'; end
dd = fullfile(root, 'data', 'f3');
t_ho = 516.54;                                     % handover = take-off
src_link = 3;                                      % reflector of the noise
anchor_of_link = [4 3 5 2 1];                      % Rl is at UWB anchor anchor_of_link(l)

g = readtable(fullfile(dd, 'gnss.csv')); g = g(g.carr == 2, :);
a = readtable(fullfile(dd, 'anchors.csv')); A = [a.n a.e a.d];
r = readmatrix(fullfile(dd, 'radio.csv')); t_rn = r(1:3);
cs = readtable(fullfile(dd, 'cs.csv'));
p_rtk = @(t) interp1(g.time, [g.n g.e g.d], t);    % NaN outside the RTK time
p_link = @(l) A(anchor_of_link(l), :);             % R5 is UWB anchor 1 = t_rn

res = nan(height(cs), 1);
for l = 1:5
    k = cs.link == l;
    res(k) = cs.range(k) - vecnorm(p_rtk(cs.time(k)) - p_link(l), 2, 2);
end
aided = cs.time >= t_ho & isfinite(res);
offset = nan(1, 5);
for l = 1:5
    offset(l) = median(res(aided & cs.link == l));
end
r_all = res(aided);
sigma = 1.4826 * median(abs(r_all - median(r_all)));
fprintf('Flight 3 CS against RTK, %.2f s to the end:\n', t_ho);
for l = 1:5
    fprintf('  R%d: n %5d, offset (median) %.3f m\n', l, sum(aided & cs.link == l), offset(l));
end
fprintf('  all: n %d, robust sigma %.3f m\n', sum(aided), sigma);
fprintf('CSO3=%s\n', strjoin(compose('%.3f', offset), ','));

% Synthetic R5 range from the R3 noise
k = cs.link == src_link & isfinite(res);
t = cs.time(k);
z5 = vecnorm(p_rtk(t) - t_rn, 2, 2) + (res(k) - offset(src_link));
writetable(table(t, repmat(5, numel(t), 1), z5, 'VariableNames', {'time', 'link', 'range'}), ...
           fullfile(dd, 'cs_synth.csv'));
fprintf('Wrote %s: %d synthetic R5 ranges (%.1f..%.1f s), noise from R%d\n', ...
        fullfile(dd, 'cs_synth.csv'), numel(t), t(1), t(end), src_link);
