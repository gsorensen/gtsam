function C = paper_sims_config()
%PAPER_SIMS_CONFIG Settings of make_paper_outputs.m and its table functions:
%   result folders, error columns, units and number formats, the Sim 1
%   phases, filters, heading priors, table columns, left-out runs and figure
%   lines, and the Sim 2 bias models, methods and table rows. Edit here to
%   change the tables and figures.

% ------------------------------ Paths -------------------------------
% Result folders of the paper versions (make_paper_outputs default).
C.root.sim1 = '/Volumes/T9/TAES/sim1_v7';
C.root.sim2 = '/Volumes/T9/TAES/sim2_v4';
% Generator scripts (parnav_ins_simulator), for the clean run of the profile
% and path figures.
C.sim_dir = '/Users/ghms/ws/ntnu/parnav_ins_simulator/ins_mekf';

C.blocks = {'Att', 'Vel', 'Pos', 'AccB', 'GyrB'};
C.err.Att  = {'att_err_roll', 'att_err_pitch', 'att_err_yaw'};
C.err.Vel  = {'vel_err_n', 'vel_err_e', 'vel_err_d'};
C.err.Pos  = {'pos_err_n', 'pos_err_e', 'pos_err_d'};
C.err.AccB = {'acc_bias_err_x', 'acc_bias_err_y', 'acc_bias_err_z'};
C.err.GyrB = {'gyro_bias_err_x', 'gyro_bias_err_y', 'gyro_bias_err_z'};
% Bias 3-sigma columns (the bias NEES is diagonal).
C.sig3.AccB = {'sig3_ab_x', 'sig3_ab_y', 'sig3_ab_z'};
C.sig3.GyrB = {'sig3_gb_x', 'sig3_gb_y', 'sig3_gb_z'};
% RMSE scale to the table units.
C.scale.Att = 180 / pi;  C.scale.Vel = 1.0;  C.scale.Pos = 1.0;
C.scale.AccB = 1000.0 / 9.81;  C.scale.GyrB = (180 / pi) * 3600.0;
C.unit = struct('Att', 'deg', 'Vel', 'm/s', 'Pos', 'm', 'AccB', 'mg', 'GyrB', 'deg/h');
C.name = struct('Att', 'Att.', 'Vel', 'Vel.', 'Pos', 'Pos.', 'AccB', 'Acc.\ bias', ...
                'GyrB', 'Gyro bias');
C.fmt = struct('Att', '%.3f', 'Vel', '%.3f', 'Pos', '%.2f', 'AccB', '%.3f', 'GyrB', '%.3f');

% ------------------------------- Sim 1 -------------------------------
% Phases {name, [t_start t_end]} [s].
C.sim1_phases = {'takeoff', [0 80]; 'flight', [80 600]; 'outage', [600 630]};
C.sim1_phase_tex = struct('takeoff', 'Take-off', 'flight', 'Flight', 'outage', 'Outage');
% Filters {manifest key, label}, in table order.
C.sim1_filters = {'gtsam', 'GTSAM'; 'brossard', 'Brossard'; 'ours', 'Ours'; ...
                  'vanloan', 'Van Loan'; 'eskf', 'ESKF'; 'eskf_g', 'ESKF-G'; ...
                  'liekf', 'LIEKF'};
% Caption text of the filters with no lag (lag '-' in the manifest).
C.sim1_nolag_tex = {'ESKF', 'multiplicative error-state Kalman filter'; ...
                    'ESKF-G', 'the same errors in GTSAM with the full increment'; ...
                    'LIEKF', 'left-invariant EKF with the full increment'};
% Heading priors {manifest init, table text}.
C.sim1_inits = {'2,2,2', 'Known heading ($\sigma_\psi = 2^\circ$)'; ...
                '2,2,90', 'Unknown heading ($\sigma_\psi = 90^\circ$)'};
% Table columns {quantity, phase}, in order.
C.sim1_rmse_cols = {'Att', 'takeoff'; 'Att', 'flight'; 'Vel', 'flight'; ...
                    'Vel', 'outage'; 'Pos', 'outage'};
C.sim1_nees_cols = C.sim1_rmse_cols;
% Runs left out of paper/ for all filters (the ESKF diverges); paper_all100/
% has all runs. [] : all runs in paper/.
C.sim1_exclude_runs = [77 82];
% Filter labels left out of the NEES figures (Van Loan is the same as Ours;
% it stays in the tables).
C.sim1_fig_skip = {'Van Loan'};

% ------------------------------- Sim 2 -------------------------------
C.sim2_biases = {'cb', 'CB'; 'gm', 'GM'};
% Methods (manifest column 4) and their labels; with more than one method
% the tables and series compare the methods for each bias model.
C.sim2_methods = {'Our-full', 'Ours'; 'Brossard-simple', 'Brossard'; 'ESKF', 'ESKF'};
C.sim2_rmse_rows = {'AccB', 'all'; 'GyrB', 'all'; 'Att', 'outage'; 'Vel', 'outage'; ...
                    'Pos', 'outage'};
C.sim2_nees_blocks = {'Att', 'Vel', 'Pos', 'AccB', 'GyrB'};
end
