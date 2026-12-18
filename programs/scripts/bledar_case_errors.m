function [T, Ev, Sv, rm, rv] = bledar_case_errors(E, S, tho, l_rear, b_head)
    % Errors of one run (table E of est_*.csv) against the reference of
    % flight S: position at the GNSS antenna against RTK, roll and pitch
    % against DUNE, yaw (heading of R_nb b) against the RTK heading. T, Ev,
    % Sv: cells of time, error and 1-sigma for pN pE pD roll pitch yaw, then
    % vN vE vD (velocity of the estimate against the DUNE velocity, no lever
    % arm). rm: RMSE after the handover tho (N E D hor 3D roll pitch yaw).
    % rv: velocity RMSE after the handover (N E D hor 3D).
    te = E.time; eul = [E.roll E.pitch E.yaw];
    pa = [E.pn E.pe E.pd] + rotate_zyx(eul, l_rear);
    m = S.rtk_t >= te(1) & S.rtk_t <= te(end);
    tp = S.rtk_t(m);
    ep = interp1(te, pa, tp) - S.rtk_p(m, :);
    sp = interp1(te, [E.s_pn E.s_pe E.s_pd], tp);
    dn = S.dune; ma = te >= dn.time(1) & te <= dn.time(end);
    ta = te(ma);
    era = rad2deg(wrapToPi(eul(ma, 1:2) - interp1(dn.time, [dn.roll dn.pitch], ta)));
    sra = rad2deg([E.s_roll(ma) E.s_pitch(ma)]);
    bn = rotate_zyx(eul, b_head);
    he = unwrap(atan2(bn(:,2), bn(:,1)));
    mh = S.head_t >= te(1) & S.head_t <= te(end);
    th = S.head_t(mh);
    ey = rad2deg(wrapToPi(interp1(te, he, th) - S.head(mh)));
    sy = rad2deg(interp1(te, E.s_yaw, th));
    ev = [E.vn(ma) E.ve(ma) E.vd(ma)] - interp1(dn.time, [dn.vn dn.ve dn.vd], ta);
    sv = [E.s_vn(ma) E.s_ve(ma) E.s_vd(ma)];
    T = {tp, tp, tp, ta, ta, th, ta, ta, ta};
    Ev = {ep(:,1), ep(:,2), ep(:,3), era(:,1), era(:,2), ey, ev(:,1), ev(:,2), ev(:,3)};
    Sv = {sp(:,1), sp(:,2), sp(:,3), sra(:,1), sra(:,2), sy, sv(:,1), sv(:,2), sv(:,3)};
    r3 = @(x) sqrt(mean(x.^2, 'omitnan'));
    q = tp >= tho; rm = nan(1, 8);
    rm(1:3) = [r3(ep(q,1)) r3(ep(q,2)) r3(ep(q,3))];
    rm(4) = r3(vecnorm(ep(q,1:2), 2, 2)); rm(5) = r3(vecnorm(ep(q,:), 2, 2));
    q = ta >= tho; rm(6:7) = [r3(era(q,1)) r3(era(q,2))];
    rm(8) = r3(ey(th >= tho));
    q = ta >= tho; rv = [r3(ev(q,1)) r3(ev(q,2)) r3(ev(q,3)) ...
                         r3(vecnorm(ev(q,1:2), 2, 2)) r3(vecnorm(ev(q,:), 2, 2))];
end

function v = rotate_zyx(eul, l)
    % R_nb * l for each row of eul = [roll pitch yaw] (ZYX), l a 1 x 3 vector.
    cr = cos(eul(:,1)); sr = sin(eul(:,1)); cp = cos(eul(:,2)); sp = sin(eul(:,2));
    cy = cos(eul(:,3)); sy = sin(eul(:,3));
    v = [cy.*cp*l(1) + (cy.*sp.*sr - sy.*cr)*l(2) + (cy.*sp.*cr + sy.*sr)*l(3), ...
         sy.*cp*l(1) + (sy.*sp.*sr + cy.*cr)*l(2) + (sy.*sp.*cr - cy.*sr)*l(3), ...
         -sp*l(1) + cp.*sr*l(2) + cp.*cr*l(3)];
end
