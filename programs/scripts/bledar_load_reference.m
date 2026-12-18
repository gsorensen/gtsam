function S = bledar_load_reference(dd)
    % Reference of one exported flight folder dd (export_t9_estimation.m) for
    % bledar_case_errors: RTK position (carrier fixed), RTK heading, DUNE
    % roll and pitch, and the take-off time.
    g = readtable(fullfile(dd, 'gnss.csv')); g = g(g.carr == 2, :);
    S.rtk_t = g.time; S.rtk_p = [g.n g.e g.d];
    h = readtable(fullfile(dd, 'head.csv')); S.head_t = h.time; S.head = deg2rad(h.heading_deg);
    S.dune = readtable(fullfile(dd, 'dune.csv'));
    S.t_takeoff = readmatrix(fullfile(dd, 'meta.csv'));
end
