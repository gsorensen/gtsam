function G = pp_grid_spec(kind)
%PP_GRID_SPEC Panels of an error grid (row-major, 3 columns).
%   kind: 'all' (5x3: pos, vel, att, acc bias, gyro bias), 'nav' (3x3: pos,
%   vel, att) or 'posatt' (2x3: pos, att). Fields: err, sig (CSV columns),
%   comp (panel title), row (row label with unit), scale (rad -> deg).
d = 180 / pi;
P = {
 'pos_err_n','sig3_pos_n','North','Position [m]',1; 'pos_err_e','sig3_pos_e','East','',1; 'pos_err_d','sig3_pos_d','Down','',1;
 'vel_err_n','sig3_vel_n','North','Velocity [m/s]',1; 'vel_err_e','sig3_vel_e','East','',1; 'vel_err_d','sig3_vel_d','Down','',1;
 'att_err_roll','sig3_roll','Roll','Attitude [deg]',d; 'att_err_pitch','sig3_pitch','Pitch','',d; 'att_err_yaw','sig3_yaw','Yaw','',d;
 'acc_bias_err_x','sig3_ab_x','$x$','Acc. bias [m/s$^2$]',1; 'acc_bias_err_y','sig3_ab_y','$y$','',1; 'acc_bias_err_z','sig3_ab_z','$z$','',1;
 'gyro_bias_err_x','sig3_gb_x','$x$','Gyro bias [deg/s]',d; 'gyro_bias_err_y','sig3_gb_y','$y$','',d; 'gyro_bias_err_z','sig3_gb_z','$z$','',d};
switch kind
    case 'all',    idx = 1:15;
    case 'nav',    idx = 1:9;
    case 'posatt', idx = [1:3 7:9];
    otherwise, error('pp_grid_spec: unknown kind %s', kind);
end
G = cell2struct(P(idx, :), {'err', 'sig', 'comp', 'row', 'scale'}, 2);
end
