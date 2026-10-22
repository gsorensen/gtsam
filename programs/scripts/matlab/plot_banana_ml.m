function plot_banana_ml(out_dir, scenarios)
%PLOT_BANANA_ML Uncertainty propagation in three state representations
%   against a Monte Carlo truth (cf. Brossard et al., T-RO 2022).
%
%   plot_banana_ml(out_dir)                  both scenarios
%   plot_banana_ml(out_dir, {'brossard'})    one scenario
%
%   Scenarios:
%     'heading'  : level flight north at 20 m/s, f = [0 0 -g], no rotation.
%                  The initial heading is very uncertain (sigma 20 deg), the
%                  speed is known. STIM300-class white noise. 60 s.
%     'brossard' : Fig. 2 of Brossard et al.: constant acceleration 1 m/s^2
%                  along x (north), no rotation, gyro noise about z only
%                  (sigma 0.03 rad/s for each sample), no accelerometer
%                  noise, zero initial uncertainty, dt = 0.05 s, 300 steps.
%
%   Representations, xi = [th; nu; rho], estimate Xh = (Rh, vh, ph):
%     SO(3) x R^6 : R = Rh*Exp(th), v = vh + nu,            p = ph + Rh*rho
%     SE(3) x R^3 : R = Rh*Exp(th), v = vh + nu,            p = ph + Rh*J_l(th)*rho
%                   (the (R, p) part is SE(3); in GTSAM: Pose3 with
%                   GTSAM_POSE3_EXPMAP, plus a Vector3 velocity)
%     SE_2(3)     : R = Rh*Exp(th), v = vh + Rh*J_l(th)*nu, p = ph + Rh*J_l(th)*rho
%   Each representation propagates its own covariance, linearised in its own
%   coordinates: P <- F*P*F' + G*Qd*G', with F and G the numerical Jacobians
%   of the discrete IMU step (the same step as the Monte Carlo truth). The
%   initial covariance is mapped from the nav-frame SE_2(3) definition with
%   the Jacobian of the coordinate change.
%
%   Output in out_dir, for each scenario s:
%     banana_<s>_position.{pdf,png}, banana_<s>_velocity.{pdf,png}
%     banana_<s>_nees.txt : NEES of the Monte Carlo samples in the
%     coordinates of each representation, for the attitude, velocity and
%     position blocks (expected 3) and the full state (expected 9), the
%     fraction of the samples inside the 99.7 % region of the full state,
%     and the RMS position deviation outside the range of a singular
%     covariance ('brossard': the NEES uses pinv and cannot see it).
if nargin < 1, out_dir = '.'; end
if nargin < 2, scenarios = {'heading', 'brossard'}; end
for s = 1:numel(scenarios)
    run_scenario(out_dir, scenarios{s});
end
end

function run_scenario(out_dir, name)
S = pp_style();
rng(7, 'twister');
g = 9.81; gn = [0; 0; g];
N = 3000;                                   % Monte Carlo samples
switch name
    case 'heading'
        dt = 0.01; K = 6000; t_snap = [10 30 60];
        a_nom = [0; 0; 0]; v0 = [20; 0; 0];
        Pn0 = diag([deg2rad(0.1)^2 * [1 1], deg2rad(20)^2, 0.1^2 * [1 1 1], 0.5^2 * [1 1 1]]);
        sig_w = deg2rad(0.15) / 60 / sqrt(dt) * [1; 1; 1];   % per sample [rad/s]
        sig_a = 0.07 / 60 / sqrt(dt) * [1; 1; 1];            % per sample [m/s^2]
    case 'brossard'
        dt = 0.05; K = 300; t_snap = [5 10 15];
        a_nom = [1; 0; 0]; v0 = [0; 0; 0];
        Pn0 = zeros(9);
        sig_w = [0; 0; 0.03];
        sig_a = [0; 0; 0];
    otherwise
        error('plot_banana_ml: unknown scenario %s', name);
end
Qd = diag([sig_w; sig_a].^2);
w_m = [0; 0; 0];                 % measured rate (no nominal rotation)
f_m = a_nom - gn;                % measured specific force (body = nav, Rh = I)
k_snap = round(t_snap / dt);

% ---------------- Estimate (noise-free) ----------------
Xh = struct('R', eye(3), 'v', v0, 'p', [0; 0; 0]);
Xh_t = repmat(Xh, 1, numel(t_snap));

% ---------------- Monte Carlo truth ----------------
xi_n = real(sqrtm(Pn0)) * randn(9, N);
R = zeros(3, 3, N); v = zeros(3, N); p = zeros(3, N);
for i = 1:N   % X0 = Exp(xi_n) * Xh0 (nav-frame error)
    [Ri, vi, pi_] = se23_exp(xi_n(:,i));
    R(:,:,i) = Ri; v(:,i) = Ri * Xh.v + vi; p(:,i) = Ri * Xh.p + pi_;
end
snaps = struct('R', cell(1, numel(t_snap)), 'v', [], 'p', []);

% ---------------- Representations ----------------
reps  = {'SO(3)$\times\mathbf{R}^6$', 'SE(3)$\times\mathbf{R}^3$', 'SE$_2$(3)'};
plain = {'SO(3) x R^6', 'SE(3) x R^3', 'SE_2(3)'};
cols  = [S.palette(6,:); S.palette(2,:); S.palette(3,:)];
P = cell(1, 3); P_t = cell(3, numel(t_snap));
for r = 1:3   % initial covariance: Jacobian of the coordinate change
    H = num_jac(@(xi) boxminus(r, nav_exp(xi, Xh), Xh), zeros(9, 1));
    P{r} = H * Pn0 * H';
end

% ---------------- Propagation ----------------
for k = 1:K
    % truth
    n = [sig_w; sig_a] .* randn(6, N);
    w = w_m - n(1:3,:);  f = f_m - n(4:6,:);
    acc = reshape(pagemtimes(R, reshape(f, 3, 1, N)), 3, N) + gn;
    p = p + v * dt + 0.5 * acc * dt^2;
    v = v + acc * dt;
    R = pagemtimes(R, so3_exp_batch(w * dt));
    % covariance of each representation, about the estimate
    Xn = imu_step(Xh, w_m, f_m, dt, gn);
    for r = 1:3
        F = num_jac(@(xi) boxminus(r, imu_step(boxplus(r, Xh, xi), w_m, f_m, dt, gn), Xn), zeros(9, 1));
        G = num_jac(@(nn) boxminus(r, imu_step(Xh, w_m - nn(1:3), f_m - nn(4:6), dt, gn), Xn), zeros(6, 1));
        P{r} = F * P{r} * F' + G * Qd * G';
    end
    Xh = Xn;
    j = find(k == k_snap);
    if ~isempty(j)
        snaps(j).R = R; snaps(j).v = v; snaps(j).p = p; Xh_t(j) = Xh;
        for r = 1:3, P_t{r,j} = P{r}; end
    end
end

% ---------------- NEES and samples ----------------
fid = fopen(fullfile(out_dir, ['banana_' name '_nees.txt']), 'w');
hdr = sprintf('%6s  %-12s %8s %8s %8s %8s %10s %12s\n', 't [s]', 'repr.', 'att', 'vel', 'pos', 'full', 'in 99.7 %', 'pos out [m]');
out = sprintf('Scenario %s: NEES of the Monte Carlo samples (blocks: expected 3; full: expected 9)\n%s', name, hdr);
smp = cell(3, numel(t_snap));
q = chi2inv(0.997, 9);
for j = 1:numel(t_snap)
    Xh = Xh_t(j);
    for r = 1:3
        Pr = (P_t{r,j} + P_t{r,j}') / 2;
        [V, D] = eig(Pr); L = V * sqrt(max(D, 0));
        e = L * randn(9, N);
        Zp = zeros(3, N); Zv = Zp; xm = zeros(9, N);
        for i = 1:N
            Xs = boxplus(r, Xh, e(:,i)); Zp(:,i) = Xs.p; Zv(:,i) = Xs.v;
            Xm = struct('R', snaps(j).R(:,:,i), 'v', snaps(j).v(:,i), 'p', snaps(j).p(:,i));
            xm(:,i) = boxminus(r, Xm, Xh);
        end
        smp{r,j} = struct('p', Zp, 'v', Zv);
        Pi = pinv(Pr);
        d_full = sum(xm .* (Pi * xm), 1);
        blk = {1:3, 4:6, 7:9}; d_blk = zeros(1, 3);
        for b = 1:3
            ib = blk{b};
            d_blk(b) = mean(sum(xm(ib,:) .* (pinv(Pr(ib,ib)) * xm(ib,:)), 1));
        end
        % Part of the samples outside the range of P (singular P): RMS of
        % the position block of that part. Zero for a full-rank P.
        U = V(:, diag(D) > 1e-12 * max(diag(D)));
        res = xm - U * (U' * xm);
        out_pos = sqrt(mean(sum(res(7:9,:).^2, 1)));
        out = [out sprintf('%6g  %-12s %8.2f %8.2f %8.2f %8.2f %9.1f%% %12.3f\n', t_snap(j), plain{r}, ...
               d_blk, mean(d_full), 100 * mean(d_full <= q), out_pos)]; %#ok<AGROW>
    end
end
fprintf('%s', out); fprintf(fid, '%s', out); fclose(fid);
if strcmp(name, 'brossard')
    fprintf(['Note: the gyro noise is about z only, so the covariance is singular\n' ...
             '(rank 3). The NEES uses pinv; see the column pos out.\n']);
end

% ---------------- Figures ----------------
for blk = {'p', 'v'}
    b = blk{1};
    [fig, tl] = pp_figure(S, 3, numel(t_snap), 1400, 1250);
    hl = gobjects(0); ll = {};
    for r = 1:3
        for j = 1:numel(t_snap)
            ax = nexttile(tl);
            Y = snaps(j).(b);
            ylab = ''; if j == 1, ylab = {reps{r}, ['North [' unit(b) ']']}; end
            xlab = ''; if r == 3, xlab = ['East [' unit(b) ']']; end
            pp_axes(ax, S, ylab, xlab);
            h1 = scatter(ax, Y(2,:), Y(1,:), 3, [0.62 0.62 0.62], 'filled', 'MarkerFaceAlpha', 0.5);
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
    axs = flipud(findobj(fig, 'Type', 'axes'));   % same limits in each column
    for j = 1:numel(t_snap)
        col = axs(j:numel(t_snap):end);
        xl = cell2mat(get(col, 'XLim')); yl = cell2mat(get(col, 'YLim'));
        set(col, 'XLim', [min(xl(:,1)) max(xl(:,2))], 'YLim', [min(yl(:,1)) max(yl(:,2))]);
    end
    pp_legend(tl, hl, ll, S, numel(hl));
    if b == 'p', what = 'position'; else, what = 'velocity'; end
    pp_export(fig, fullfile(out_dir, sprintf('banana_%s_%s', name, what)));
end
end

% ======================= Representations =======================

function X = boxplus(r, Xh, xi)
th = xi(1:3); nu = xi(4:6); rho = xi(7:9);
J = so3_jl(th);
X.R = Xh.R * so3_exp(th);
switch r
    case 1, X.v = Xh.v + nu;           X.p = Xh.p + Xh.R * rho;       % SO(3) x R^6
    case 2, X.v = Xh.v + nu;           X.p = Xh.p + Xh.R * J * rho;   % SE(3) x R^3
    case 3, X.v = Xh.v + Xh.R * J * nu; X.p = Xh.p + Xh.R * J * rho;  % SE_2(3)
end
end

function xi = boxminus(r, X, Xh)
th = so3_log(Xh.R' * X.R);
J = so3_jl(th);
dv = X.v - Xh.v; dp = Xh.R' * (X.p - Xh.p);
switch r
    case 1, xi = [th; dv; dp];
    case 2, xi = [th; dv; J \ dp];
    case 3, xi = [th; J \ (Xh.R' * dv); J \ dp];
end
end

function X = nav_exp(xi, Xh)
% Exp(xi) * Xh with the SE_2(3) exponential (nav-frame error)
[R, v, p] = se23_exp(xi);
X.R = R * Xh.R; X.v = R * Xh.v + v; X.p = R * Xh.p + p;
end

function X = imu_step(X, w, f, dt, gn)
% Discrete IMU step (the same as the Monte Carlo truth)
acc = X.R * f + gn;
X.p = X.p + X.v * dt + 0.5 * acc * dt^2;
X.v = X.v + acc * dt;
X.R = X.R * so3_exp(w * dt);
end

function J = num_jac(fun, x0)
% Central-difference Jacobian
y0 = fun(x0); J = zeros(numel(y0), numel(x0)); h = 1e-6;
for c = 1:numel(x0)
    e = zeros(size(x0)); e(c) = h;
    J(:,c) = (fun(x0 + e) - fun(x0 - e)) / (2 * h);
end
end

% ======================= Lie group helpers =======================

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
