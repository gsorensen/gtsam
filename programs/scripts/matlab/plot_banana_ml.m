function plot_banana_ml(out_dir)
%PLOT_BANANA_ML Uncertainty propagation in three state representations
%   against a Monte Carlo truth (cf. Brossard et al., 2022).
%
%   Scenario: level flight north at U = 20 m/s, IMU specific force
%   f = [0 0 -g], no rotation. The initial heading is very uncertain
%   (sigma 20 deg), the speed is known. Thus the true positions and
%   velocities spread along circular arcs ("banana").
%
%   Representations (error definition, covariance propagation, samples):
%     SO(3) x R^6 : R = Rh*Exp(dth), v = vh + dv, p = ph + dp (classic
%                   error state; linearised propagation)
%     Pose3 x R^3 : our SE(3) path with GTSAM_POSE3_EXPMAP: position from
%                   the Pose3 exponential, p = ph + Rh*J_l(th)*rho, velocity
%                   additive, v = vh + Rh*nu
%     SE_2(3)     : X = Xh*Exp(xi), xi = [th; nu; rho] (body frame, as in
%                   GTSAM); v = vh + Rh*J_l(th)*nu, p = ph + Rh*J_l(th)*rho
%   SE_2(3) propagates the covariance with the exact log-linear model
%   (Barrau and Bonnabel). Pose3 x R^3 uses the same covariance, because its
%   coordinates are a fixed linear map of the SE_2(3) coordinates (here
%   Rh = I). SO(3) x R^6 maps the initial covariance to first order and then
%   propagates it with the linearised error-state model.
%
%   Output in out_dir: banana_position.{pdf,png}, banana_velocity.{pdf,png}
%   and a printed NEES table: the Monte Carlo samples expressed in the
%   coordinates of each representation, mean xi'*inv(P)*xi (expected 9) and
%   the fraction inside the 99.7 % region.
if nargin < 1, out_dir = '.'; end
S = pp_style();
rng(7, 'twister');

% ---------------- Scenario ----------------
g    = 9.81;  gn = [0; 0; g];
U    = 20;                          % m/s
dt   = 0.01;  T = 60;  t_snap = [10 30 60];
N    = 3000;                        % Monte Carlo samples
sig_yaw  = deg2rad(20);
sig_tilt = deg2rad(0.1);
sig_v0   = 0.1;                     % m/s, nav frame
sig_p0   = 0.5;                     % m, nav frame
arw = deg2rad(0.15) / 60;           % rad/sqrt(s)  (STIM300 class)
vrw = 0.07 / 60;                    % m/s/sqrt(s)
f_b = [0; 0; -g];

% Estimate: Rh = I, vh = [U 0 0], ph = vh*t (exact for these inputs)
Rh = eye(3);  vh0 = [U; 0; 0];

% Initial error, nav frame (left): X0 = Exp(xi_n) * Xh0
Pn0 = diag([sig_tilt^2 sig_tilt^2 sig_yaw^2, sig_v0^2*[1 1 1], sig_p0^2*[1 1 1]]);

% ---------------- Monte Carlo truth ----------------
xi_n = sqrtm(Pn0) * randn(9, N);
R = zeros(3, 3, N); v = zeros(3, N); p = zeros(3, N);
for i = 1:N
    [R(:,:,i), v(:,i), p(:,i)] = se23_exp(xi_n(:,i));
    v(:,i) = R(:,:,i) * vh0 + v(:,i);         % Exp(xi) * (I, vh0, 0)
end
snaps = struct('t', num2cell(t_snap), 'R', [], 'v', [], 'p', []);
k_snap = round(t_snap / dt);
for k = 1:round(T / dt)
    w = arw / sqrt(dt) * randn(3, N);          % true rate = 0 - noise
    a = vrw / sqrt(dt) * randn(3, N);
    acc = reshape(pagemtimes(R, reshape(f_b - a, 3, 1, N)), 3, N) + gn;
    p = p + v * dt + 0.5 * acc * dt^2;
    v = v + acc * dt;
    R = pagemtimes(R, so3_exp_batch(-w * dt));
    j = find(k == k_snap);
    if ~isempty(j), snaps(j).R = R; snaps(j).v = v; snaps(j).p = p; end
end

% ---------------- Covariance propagation ----------------
% SE_2(3), body error xi_b = Ad(Xh^-1) xi_n; ad-hoc order [th nu rho].
Ad0 = [eye(3) zeros(3,6); -skew(vh0) eye(3) zeros(3); zeros(3,6) eye(3)];
Pb = Ad0 * Pn0 * Ad0';
F_se23 = [zeros(3,9); -skew(f_b) zeros(3,6); zeros(3) eye(3) zeros(3)];
% SO(3) x R^6: [dth (body); dv (nav); dp (nav)], first-order initial map
G0 = [eye(3) zeros(3,6); -skew(vh0) eye(3) zeros(3); zeros(3,6) eye(3)];
Ps = G0 * Pn0 * G0';
F_so3 = [zeros(3,9); -Rh*skew(f_b) zeros(3,6); zeros(3) eye(3) zeros(3)];
Qc = blkdiag(arw^2 * eye(3), vrw^2 * eye(3), zeros(3));
Pb_t = cell(1, numel(t_snap)); Ps_t = Pb_t;
Phi_b = expm(F_se23 * dt); Phi_s = expm(F_so3 * dt);
for k = 1:round(T / dt)
    Pb = Phi_b * Pb * Phi_b' + Qc * dt;
    Ps = Phi_s * Ps * Phi_s' + Qc * dt;
    j = find(k == k_snap);
    if ~isempty(j), Pb_t{j} = Pb; Ps_t{j} = Ps; end
end

% ---------------- Samples of each representation ----------------
reps = {'SO(3)$\times\mathbf{R}^6$', 'Pose3$\times\mathbf{R}^3$', 'SE$_2$(3)'};
cols = [S.palette(6,:); S.palette(2,:); S.palette(3,:)];
c_mc = [0.62 0.62 0.62];
smp = cell(3, numel(t_snap));
fprintf('NEES of the Monte Carlo samples in each representation (expected 9):\n');
fprintf('%6s  %-14s %8s %10s\n', 't [s]', 'representation', 'NEES', 'in 99.7 %');
for j = 1:numel(t_snap)
    ph = vh0 * t_snap(j);
    % SO(3) x R^6
    e = sqrtm(Ps_t{j}) * randn(9, N);
    smp{1,j} = struct('p', ph + e(7:9,:), 'v', vh0 + e(4:6,:));
    % SE_2(3) and Pose3 x R^3 (same coordinates, different velocity map)
    e = real(sqrtm(Pb_t{j})) * randn(9, N);
    P2 = zeros(3, N); V2 = zeros(3, N); V3 = zeros(3, N);
    for i = 1:N
        Jl = so3_jl(e(1:3,i));
        P2(:,i) = ph + Rh * Jl * e(7:9,i);
        V2(:,i) = vh0 + Rh * Jl * e(4:6,i);
        V3(:,i) = vh0 + Rh * e(4:6,i);
    end
    smp{2,j} = struct('p', P2, 'v', V3);
    smp{3,j} = struct('p', P2, 'v', V2);
    % NEES: Monte Carlo samples in the coordinates of each representation
    Rm = snaps(j).R; vm = snaps(j).v; pm = snaps(j).p;
    xs = zeros(9, N); xp = xs; xb = xs;
    for i = 1:N
        th = so3_log(Rh' * Rm(:,:,i));
        Jl = so3_jl(th);
        xs(:,i) = [th; vm(:,i) - vh0; pm(:,i) - ph];
        xb(:,i) = [th; Jl \ (Rh' * (vm(:,i) - vh0)); Jl \ (Rh' * (pm(:,i) - ph))];
        xp(:,i) = [th; Rh' * (vm(:,i) - vh0); xb(7:9,i)];
    end
    q = chi2inv(0.997, 9);
    for r = 1:3
        X = {xs, xp, xb}; P = {Ps_t{j}, Pb_t{j}, Pb_t{j}};
        d2 = sum(X{r} .* (P{r} \ X{r}), 1);
        fprintf('%6g  %-14s %8.2f %9.1f%%\n', t_snap(j), ...
                regexprep(strrep(reps{r}, '\times', ' x '), '[\$\\{}]|mathbf', ''), mean(d2), 100*mean(d2 <= q));
    end
end

% ---------------- Figures ----------------
for blk = {'p', 'v'}
    b = blk{1};
    [fig, tl] = pp_figure(S, 3, numel(t_snap), 1400, 1250);
    hl = gobjects(0); ll = {};
    for r = 1:3
        for j = 1:numel(t_snap)
            ax = nexttile(tl);
            if b == 'p', Y = snaps(j).p; else, Y = snaps(j).v; end
            ylab = ''; if j == 1, ylab = {reps{r}, ['North [' unit(b) ']']}; end
            xlab = ''; if r == 3, xlab = ['East [' unit(b) ']']; end
            pp_axes(ax, S, ylab, xlab);
            h1 = scatter(ax, Y(2,:), Y(1,:), 3, c_mc, 'filled', 'MarkerFaceAlpha', 0.5);
            Z = smp{r,j}.(b);
            h2 = scatter(ax, Z(2,:), Z(1,:), 3, cols(r,:), 'filled', 'MarkerFaceAlpha', 0.35);
            axis(ax, 'equal');
            if r == 1
                title(ax, sprintf('$t = %g$ s', t_snap(j)), 'Interpreter', 'latex', ...
                      'FontSize', S.axis_font_size);
            end
            if j == 1
                if r == 1, hl(end+1) = h1; ll{end+1} = 'Monte Carlo truth'; end %#ok<AGROW>
                hl(end+1) = h2; ll{end+1} = reps{r}; %#ok<AGROW>
            end
        end
    end
    % Same limits in each column (truth and all representations)
    axs = flipud(findobj(fig, 'Type', 'axes'));
    for j = 1:numel(t_snap)
        col = axs(j:numel(t_snap):end);
        xl = cell2mat(get(col, 'XLim')); yl = cell2mat(get(col, 'YLim'));
        set(col, 'XLim', [min(xl(:,1)) max(xl(:,2))], 'YLim', [min(yl(:,1)) max(yl(:,2))]);
    end
    pp_legend(tl, hl, ll, S, numel(hl));
    if b == 'p', name = 'banana_position'; else, name = 'banana_velocity'; end
    pp_export(fig, fullfile(out_dir, name));
end
end

function u = unit(b)
if b == 'p', u = 'm'; else, u = 'm/s'; end
end

function S = skew(x)
S = [0 -x(3) x(2); x(3) 0 -x(1); -x(2) x(1) 0];
end

function R = so3_exp(th)
a = norm(th); K = skew(th);
if a < 1e-12, R = eye(3) + K; return; end
R = eye(3) + sin(a)/a * K + (1 - cos(a))/a^2 * (K*K);
end

function R = so3_exp_batch(th)
% so3_exp for each column of th (3 x N) -> 3 x 3 x N
N = size(th, 2); a = vecnorm(th); a(a < 1e-12) = 1e-12;
K = zeros(3, 3, N);
K(1,2,:) = -th(3,:); K(1,3,:) =  th(2,:); K(2,1,:) =  th(3,:);
K(2,3,:) = -th(1,:); K(3,1,:) = -th(2,:); K(3,2,:) =  th(1,:);
c1 = reshape(sin(a) ./ a, 1, 1, N); c2 = reshape((1 - cos(a)) ./ a.^2, 1, 1, N);
R = repmat(eye(3), 1, 1, N) + c1 .* K + c2 .* pagemtimes(K, K);
end

function th = so3_log(R)
v = 0.5 * [R(3,2)-R(2,3); R(1,3)-R(3,1); R(2,1)-R(1,2)];
s = norm(v); c = 0.5 * (trace(R) - 1); a = atan2(s, c);
if s < 1e-12, th = v; else, th = a / s * v; end
end

function J = so3_jl(th)
a = norm(th); K = skew(th);
if a < 1e-8, J = eye(3) + 0.5*K + K*K/6; return; end
J = eye(3) + (1 - cos(a))/a^2 * K + (a - sin(a))/a^3 * (K*K);
end

function [R, v, p] = se23_exp(xi)
% SE_2(3) exponential, xi = [th; nu; rho]: (Exp(th), J_l(th)*nu, J_l(th)*rho)
R = so3_exp(xi(1:3)); J = so3_jl(xi(1:3));
v = J * xi(4:6); p = J * xi(7:9);
end
